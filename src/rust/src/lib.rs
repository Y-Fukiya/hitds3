//! Per-outcome engine for hitds3 (Steps 2-3 of HiT-DS3).
//!
//! For every outcome: drop prevalent cases, redo 1:1 PS matching and stabilized
//! IPTW inside that risk set, fit a Cox model with one binary covariate (Efron
//! ties), and return the sandwich variance (clustered on pairs after matching).
//!
//! Speed comes from doing shared work once. Patients are renumbered by propensity
//! score, so matching walks memory in order; follow-up ranks are fixed up front, so a
//! Cox fit is two passes over flat arrays; and all matching seeds of an outcome reuse
//! its risk set. No general-purpose sort or model fit runs inside the loop.

use std::sync::atomic::{AtomicUsize, Ordering};

/// Output columns per outcome; keep in step with `SCREEN_COLS` in R/screen.R.
pub const NCOL: usize = 35;

/// Patients in propensity score order, unless said otherwise.
pub struct Data<'a> {
    pub treat: &'a [i32],
    pub ps: &'a [f64],
    pub lps: &'a [f64],
    /// Covariates, one patient after another (n x p, row-major).
    pub x: &'a [f64],
    pub p: usize,
    /// 0/1 columns packed as bits, for balance counts; None for other columns.
    pub bits: Vec<Option<Vec<u64>>>,
    pub fu: &'a [f64],
    /// Follow-up in ascending order, the arm of each entry, and each patient's place there.
    pub fu_sorted: Vec<f64>,
    pub fu_treat: Vec<u8>,
    pub fu_rank: Vec<u32>,
    pub seeds: Vec<Seed>,
    /// Some controls share a score, so their slots depend on the seed
    pub tied: bool,
    pub order: i32,
    /// Column means of `x`, and the shared model's coefficients on centred columns
    /// (intercept first): the starting point when the PS model is refitted.
    pub mean: Vec<f64>,
    pub coef: Vec<f64>,
}

/// One random ranking of the patients and the orders that follow from it.
pub struct Seed {
    /// Random rank per patient; settles matching order and equal distances.
    key: Vec<i32>,
    /// By score, then treated before controls, then key.
    by_lps: Vec<u32>,
    /// Treated patients in the order they choose.
    treated: Vec<u32>,
}

impl Seed {
    /// order: 0 = random (by key), 1 = largest PS first, 2 = smallest first.
    fn new(key: Vec<i32>, lps: &[f64], treat: &[i32], order: i32) -> Self {
        let mut by_lps: Vec<u32> = (0..lps.len() as u32).collect();
        by_lps.sort_unstable_by(|&a, &b| {
            let (a, b) = (a as usize, b as usize);
            lps[a].total_cmp(&lps[b]).then(treat[b].cmp(&treat[a])).then(key[a].cmp(&key[b]))
        });
        let mut treated: Vec<u32> = (0..lps.len() as u32).filter(|&i| treat[i as usize] == 1).collect();
        treated.sort_unstable_by(|&a, &b| {
            let (a, b) = (a as usize, b as usize);
            let by_score = match order {
                1 => lps[b].total_cmp(&lps[a]),
                2 => lps[a].total_cmp(&lps[b]),
                _ => std::cmp::Ordering::Equal,
            };
            by_score.then(key[a].cmp(&key[b]))
        });
        Seed { key, by_lps, treated }
    }
}

fn argsort(v: &[f64]) -> Vec<usize> {
    let mut o: Vec<usize> = (0..v.len()).collect();
    o.sort_by(|&a, &b| v[a].total_cmp(&v[b]).then(a.cmp(&b)));
    o
}

/// Reusable per-thread buffers.
struct Work {
    // Scores in use: the shared ones, or this outcome's own after a refit
    ps: Vec<f64>,
    lps: Vec<f64>,
    own: Option<Seed>, // orders after a refit
    keep: Vec<bool>,
    ev: Vec<f64>, // event time, NaN when no event
    w: Vec<f64>,
    pairs: Vec<(u32, u32)>, // matched (treated, control)
    ctl: Vec<u32>,
    pos: Vec<u32>, // treated patient's insertion point among the controls
    start: Vec<u32>, // first slot of each run of controls with equal scores
    score: Vec<f64>, // score of each slot
    free: Free,
    // By follow-up rank: weight of those without the event (0 = not in this fit), pair
    fw: Vec<f64>,
    fpair: Vec<u32>,
    resid: Vec<f64>,
    tmp: Vec<f64>,
}

impl Work {
    fn new(d: &Data) -> Self {
        let n = d.lps.len();
        Work {
            ps: d.ps.to_vec(),
            lps: d.lps.to_vec(),
            own: None,
            keep: vec![true; n],
            ev: vec![f64::NAN; n],
            w: vec![1.0; n],
            pairs: Vec::with_capacity(n / 2),
            ctl: Vec::with_capacity(n),
            pos: vec![0; n],
            start: Vec::new(),
            score: Vec::new(),
            free: Free::default(),
            fw: vec![0.0; n],
            fpair: vec![0; n],
            resid: vec![0.0; n],
            tmp: Vec::with_capacity(n),
        }
    }
}

/// Set of free slots: one bit each, and one bit per word that still has any. Finding the
/// nearest free slot takes a few instructions however many are gone.
#[derive(Default)]
struct Free {
    bits: Vec<u64>,
    words: Vec<u64>,
}

impl Free {
    fn fill(&mut self, n: usize) {
        fn ones(v: &mut Vec<u64>, n: usize) {
            v.clear();
            v.resize(n / 64 + 1, !0);
            *v.last_mut().unwrap() = (1u64 << (n % 64)) - 1;
        }
        ones(&mut self.bits, n);
        ones(&mut self.words, self.bits.len());
        let k = self.bits.len() - 1;
        if self.bits[k] == 0 {
            self.words[k / 64] &= !(1 << (k % 64));
        }
    }

    fn take(&mut self, i: usize) {
        let k = i / 64;
        self.bits[k] &= !(1 << (i % 64));
        if self.bits[k] == 0 {
            self.words[k / 64] &= !(1 << (k % 64));
        }
    }

    /// First free slot at or after i.
    fn next(&self, i: usize) -> Option<usize> {
        let k = i / 64;
        let w = self.bits.get(k)? & (!0 << (i % 64));
        if w != 0 {
            return Some(k * 64 + w.trailing_zeros() as usize);
        }
        let mut g = (k + 1) / 64;
        let mut s = self.words.get(g)? & (!0 << ((k + 1) % 64));
        while s == 0 {
            g += 1;
            s = *self.words.get(g)?;
        }
        let k = g * 64 + s.trailing_zeros() as usize;
        Some(k * 64 + self.bits[k].trailing_zeros() as usize)
    }

    /// Last free slot before i.
    fn prev(&self, i: usize) -> Option<usize> {
        let top = |w: u64| 63 - w.leading_zeros() as usize;
        let k = i / 64;
        let w = self.bits[k] & ((1u64 << (i % 64)) - 1);
        if w != 0 {
            return Some(k * 64 + top(w));
        }
        let mut g = k / 64;
        let mut s = self.words[g] & ((1u64 << (k % 64)) - 1);
        while s == 0 {
            g = g.checked_sub(1)?;
            s = self.words[g];
        }
        let k = g * 64 + top(s);
        Some(k * 64 + top(self.bits[k]))
    }
}

/// SD of the logit PS pooled over arms: sqrt((s1^2 + s0^2) / 2) (Austin 2011).
fn pooled_sd(d: &Data, lps: &[f64], keep: &[bool]) -> f64 {
    let (mut n, mut s, mut q) = ([0.0; 2], [0.0; 2], [0.0; 2]);
    for i in 0..lps.len() {
        if keep[i] {
            let a = d.treat[i] as usize;
            n[a] += 1.0;
            s[a] += lps[i];
        }
    }
    let m = [s[0] / n[0], s[1] / n[1]];
    for i in 0..lps.len() {
        if keep[i] {
            let a = d.treat[i] as usize;
            q[a] += (lps[i] - m[a]).powi(2);
        }
    }
    ((q[0] / (n[0] - 1.0) + q[1] / (n[1] - 1.0)) / 2.0).sqrt()
}

/// Logistic regression of treatment on the covariates among `wk.keep`, by Newton's
/// method from the shared coefficients. Columns that became constant or collinear in
/// this risk set are left out. False if it does not converge.
fn refit_ps(d: &Data, wk: &mut Work) -> bool {
    let (p, q) = (d.p, d.p + 1);
    let mut b = d.coef.clone();
    let mut z = vec![0.0; q];
    z[0] = 1.0;
    let mut old = f64::INFINITY;
    let mut done = false;
    for _ in 0..60 {
        let mut g = vec![0.0; q];
        let mut h = vec![0.0; q * q]; // lower triangle
        let mut dev = 0.0;
        for i in 0..d.treat.len() {
            if !wk.keep[i] {
                continue;
            }
            let x = &d.x[i * p..(i + 1) * p];
            for j in 0..p {
                z[j + 1] = x[j] - d.mean[j];
            }
            let eta: f64 = z.iter().zip(&b).map(|(u, v)| u * v).sum();
            let s = if d.treat[i] == 1 { eta } else { -eta };
            dev += if s > 0.0 { (-s).exp().ln_1p() } else { s.exp().ln_1p() - s };
            let mu = 1.0 / (1.0 + (-eta).exp());
            let r = d.treat[i] as f64 - mu;
            let w = mu * (1.0 - mu);
            for j in 0..q {
                g[j] += r * z[j];
                let c = w * z[j];
                if c != 0.0 {
                    for (hv, zv) in h[j * q..j * q + j + 1].iter_mut().zip(&z) {
                        *hv += c * zv;
                    }
                }
            }
        }
        if !dev.is_finite() {
            return false;
        }
        if (old - dev).abs() <= 1e-11 * (dev.abs() + 0.1) {
            done = true;
            break;
        }
        old = dev;
        // Cholesky, skipping columns with no information of their own
        let mut on = vec![true; q];
        for j in 0..q {
            let diag = h[j * q + j];
            let mut v = diag;
            for k in 0..j {
                v -= h[j * q + k] * h[j * q + k];
            }
            if !(v > 1e-9 * diag) || diag <= 0.0 {
                on[j] = false;
                for i in j..q {
                    h[i * q + j] = 0.0;
                }
                continue;
            }
            let l = v.sqrt();
            h[j * q + j] = l;
            for i in j + 1..q {
                let mut v = h[i * q + j];
                for k in 0..j {
                    v -= h[i * q + k] * h[j * q + k];
                }
                h[i * q + j] = v / l;
            }
        }
        for j in 0..q {
            if !on[j] {
                g[j] = 0.0;
                continue;
            }
            for k in 0..j {
                g[j] -= h[j * q + k] * g[k];
            }
            g[j] /= h[j * q + j];
        }
        for j in (0..q).rev() {
            if !on[j] {
                continue;
            }
            for i in j + 1..q {
                g[j] -= h[i * q + j] * g[i];
            }
            g[j] /= h[j * q + j];
        }
        for j in 0..q {
            b[j] += g[j];
        }
    }
    if !done {
        return false;
    }
    for i in 0..d.treat.len() {
        if wk.keep[i] {
            let x = &d.x[i * p..(i + 1) * p];
            let eta = b[0] + (0..p).map(|j| (x[j] - d.mean[j]) * b[j + 1]).sum::<f64>();
            wk.lps[i] = (eta * 1e9).round() / 1e9 + 0.0; // + 0.0 turns -0 into 0
            wk.ps[i] = 1.0 / (1.0 + (-wk.lps[i]).exp());
        }
    }
    true
}

/// Kaplan-Meier risk in the risk set, read where 10% of it is still at risk. Reads
/// `wk.fw` as left by the crude fit.
fn km_risk(d: &Data, wk: &Work, events: &[usize], n: usize) -> f64 {
    let mut t: Vec<f64> = events.iter().map(|&i| wk.ev[i]).collect();
    t.sort_by(|a, b| a.total_cmp(b));
    let (mut s, mut gone, mut c, mut e) = (1.0, 0, 0, 0);
    while e < t.len() {
        while c < d.fu_sorted.len() && d.fu_sorted[c] < t[e] {
            gone += (wk.fw[c] > 0.0) as usize;
            c += 1;
        }
        let at = n - gone - e;
        if (at as f64) < 0.1 * n as f64 {
            break;
        }
        let k = t[e..].iter().take_while(|&&v| v == t[e]).count();
        s *= 1.0 - k as f64 / at as f64;
        e += k;
    }
    1.0 - s
}

/// Lay the controls of the risk set out on a line of slots, by score, and note where
/// each treated patient falls. The same for every seed, except who holds which slot
/// among controls with equal scores.
fn lay_out(d: &Data, wk: &mut Work) {
    let own = wk.own.take();
    let sd = own.as_ref().unwrap_or(&d.seeds[0]);
    wk.ctl.clear();
    wk.start.clear();
    wk.score.clear();
    for &i in &sd.by_lps {
        let u = i as usize;
        if !wk.keep[u] {
            continue;
        }
        let slot = wk.ctl.len();
        if d.treat[u] == 1 {
            wk.pos[u] = slot as u32;
        } else {
            let v = wk.lps[u];
            wk.start.push(if slot > 0 && wk.score[slot - 1] == v { wk.start[slot - 1] } else { slot as u32 });
            wk.score.push(v);
            wk.ctl.push(i);
        }
    }
    wk.own = own;
}

/// Greedy 1:1 nearest-neighbour matching without replacement; fills `wk.pairs`. Needs
/// `lay_out()`. `width` is on the logit scale. Among equally near controls the lowest key
/// wins, so the result does not depend on row order.
fn match_pairs(d: &Data, wk: &mut Work, s: usize, width: f64) {
    let own = wk.own.take();
    let sd = own.as_ref().unwrap_or(&d.seeds[s]);
    if d.tied {
        wk.ctl.clear();
        wk.ctl.extend(sd.by_lps.iter().copied().filter(|&i| wk.keep[i as usize] && d.treat[i as usize] == 0));
    }
    wk.pairs.clear();
    wk.free.fill(wk.ctl.len());
    for &i in &sd.treated {
        let u = i as usize;
        if !wk.keep[u] {
            continue;
        }
        let pos = wk.pos[u] as usize;
        let mut l = wk.free.prev(pos);
        if let Some(k) = l {
            let first = wk.start[k] as usize;
            if first < k {
                l = wk.free.next(first); // lowest key in that run
            }
        }
        let r = wk.free.next(pos);
        let v = wk.lps[u];
        let dl = l.map_or(f64::INFINITY, |k| v - wk.score[k]);
        let dr = r.map_or(f64::INFINITY, |k| wk.score[k] - v);
        let (k, dist) = match (l, r) {
            (None, None) => break, // no controls left
            (Some(a), Some(b)) if dl == dr => {
                let lower = sd.key[wk.ctl[a] as usize] < sd.key[wk.ctl[b] as usize];
                (if lower { a } else { b }, dl)
            }
            (Some(a), _) if dl < dr => (a, dl),
            (_, Some(b)) => (b, dr),
            (Some(a), None) => (a, dl),
        };
        if dist <= width {
            wk.pairs.push((i, wk.ctl[k]));
            wk.free.take(k);
        }
    }
    wk.own = own;
}

/// R's default (type 7) quantile; reorders `v`.
fn quantile7(v: &mut [f64], q: f64) -> f64 {
    let h = (v.len() - 1) as f64 * q;
    let lo = h.floor() as usize;
    let (_, &mut a, rest) = v.select_nth_unstable_by(lo, |x, y| x.total_cmp(y));
    if h == lo as f64 {
        return a;
    }
    let b = rest.iter().copied().fold(f64::INFINITY, f64::min);
    a + (h - lo as f64) * (b - a)
}

/// Stabilized weights inside the risk set.
/// trim_mode: 0 = none, 1 = truncate at the percentiles, 2 = drop outside them
/// (dropped patients get weight 0).
fn iptw(d: &Data, wk: &mut Work, trim_mode: i32, lo: f64, hi: f64) {
    let (mut n, mut n1) = (0.0, 0.0);
    for i in 0..wk.ps.len() {
        if wk.keep[i] {
            n += 1.0;
            n1 += d.treat[i] as f64;
        }
    }
    let pt = n1 / n;
    wk.tmp.clear();
    for i in 0..wk.ps.len() {
        wk.w[i] = 0.0;
        if wk.keep[i] {
            wk.w[i] = if d.treat[i] == 1 { pt / wk.ps[i] } else { (1.0 - pt) / (1.0 - wk.ps[i]) };
            wk.tmp.push(wk.w[i]);
        }
    }
    if trim_mode == 0 {
        return;
    }
    let a = quantile7(&mut wk.tmp, lo);
    let b = quantile7(&mut wk.tmp, hi);
    for i in 0..wk.ps.len() {
        if wk.keep[i] {
            if trim_mode == 1 {
                wk.w[i] = wk.w[i].clamp(a, b);
            } else if wk.w[i] < a || wk.w[i] > b {
                wk.w[i] = 0.0;
            }
        }
    }
}

#[derive(Clone, Copy)]
struct Tie {
    t: f64,
    risk: [f64; 2], // weight at risk by arm
    dead: [f64; 2], // weight of events by arm
    d: usize,       // number of events
}

pub struct Fit {
    beta: f64,
    se_naive: f64,
    se_robust: f64,
}

/// Score and information at beta for one binary covariate, Efron ties.
fn score_info(ties: &[Tie], beta: f64) -> (f64, f64) {
    let r = beta.exp();
    let (mut u, mut info) = (0.0, 0.0);
    for t in ties {
        let mw = (t.dead[0] + t.dead[1]) / t.d as f64;
        u += t.dead[1];
        for k in 0..t.d {
            let f = k as f64 / t.d as f64;
            let a1 = r * (t.risk[1] - f * t.dead[1]);
            let p = a1 / (a1 + t.risk[0] - f * t.dead[0]);
            u -= mw * p;
            info += mw * p * (1.0 - p);
        }
    }
    (u, info)
}

/// Events and weight at risk by arm at each event time, earliest first. Sorts `evs`
/// latest first.
fn risk_sets(d: &Data, wk: &Work, evs: &mut [(usize, f64, usize)]) -> Vec<Tie> {
    let n = d.fu_sorted.len();
    evs.sort_by(|a, b| wk.ev[b.0].total_cmp(&wk.ev[a.0]));
    // Latest event time first; add everyone still under observation at t.
    let mut ties: Vec<Tie> = Vec::new();
    let mut risk = [0.0; 2];
    let mut c = n;
    let mut e = 0;
    while e < evs.len() {
        let t = wk.ev[evs[e].0];
        while c > 0 && d.fu_sorted[c - 1] >= t {
            c -= 1;
            risk[d.fu_treat[c] as usize] += wk.fw[c];
        }
        let (mut dead, mut nd) = ([0.0; 2], 0);
        while e < evs.len() && wk.ev[evs[e].0] == t {
            dead[d.treat[evs[e].0] as usize] += evs[e].1;
            nd += 1;
            e += 1;
        }
        risk[0] += dead[0];
        risk[1] += dead[1];
        ties.push(Tie { t, risk, dead, d: nd });
    }
    ties.reverse();
    ties
}

/// Weighted Cox model with treatment as the only covariate. `wk.fw` holds the weights
/// of those without the event by follow-up rank; `evs` the events with their weight and
/// pair. If `npair` is given, the sandwich sums residuals over pairs.
fn cox(d: &Data, wk: &mut Work, evs: &mut [(usize, f64, usize)], npair: Option<usize>) -> Option<Fit> {
    let n = d.fu_sorted.len();
    let ties = risk_sets(d, wk, evs);
    // The likelihood is monotone (no finite estimate) if the score never
    // changes sign, e.g. all events in one arm.
    if ties.is_empty() || score_info(&ties, -30.0).0 <= 1e-9 || score_info(&ties, 30.0).0 >= -1e-9 {
        return None;
    }
    // Safeguarded Newton on a monotone score.
    let (mut lo, mut hi, mut b) = (-30.0f64, 30.0f64, 0.0f64);
    let mut ok = false;
    for _ in 0..100 {
        let (u, i) = score_info(&ties, b);
        if u > 0.0 { lo = b } else { hi = b }
        let mut nb = b + u / i;
        if !(nb > lo && nb < hi) {
            nb = 0.5 * (lo + hi);
        }
        let step = (nb - b).abs();
        b = nb;
        if step < 1e-11 * (1.0 + b.abs()) {
            ok = true;
            break;
        }
    }
    let info = score_info(&ties, b).1;
    if !ok || !(info > 0.0) || b.abs() > 20.0 {
        return None;
    }
    // Score residuals (survival::coxph, Efron), then the sandwich.
    let r = b.exp();
    let rr = [1.0, r];
    if let Some(k) = npair {
        wk.resid[..k].fill(0.0);
    }
    let (mut h, mut xh) = (0.0, 0.0);
    let mut ss = 0.0;
    let (fw, fpair, resid) = (&wk.fw, &wk.fpair, &mut wk.resid);
    let mut add = |s: f64, pair: usize| {
        if npair.is_some() {
            resid[pair] += s;
        } else {
            ss += s * s;
        }
    };
    let mut c = 0;
    let mut e = evs.len(); // evs is latest-first
    let censor = |a: usize, h: f64, xh: f64| -rr[a] * (a as f64 * h - xh);
    for k in 0..=ties.len() {
        let until = ties.get(k).map_or(f64::INFINITY, |t| t.t);
        let per = [censor(0, h, xh), censor(1, h, xh)];
        // No branch on membership: weight 0 adds nothing
        while c < n && d.fu_sorted[c] < until {
            add(fw[c] * per[d.fu_treat[c] as usize], fpair[c] as usize);
            c += 1;
        }
        let Some(t) = ties.get(k) else { break };
        let dd = t.d as f64;
        let mw = (t.dead[0] + t.dead[1]) / dd;
        let mut own = [0.0; 2];
        for k in 0..t.d {
            let f = k as f64 / dd;
            let a1 = r * (t.risk[1] - f * t.dead[1]);
            let den = a1 + t.risk[0] - f * t.dead[0];
            let (p, hz) = (a1 / den, mw / den);
            h += hz;
            xh += p * hz;
            for a in 0..2 {
                let dev = a as f64 - p;
                own[a] += dev / dd - dev * rr[a] * hz * (1.0 - f);
            }
        }
        for _ in 0..t.d {
            e -= 1;
            let (i, w, pair) = evs[e];
            let a = d.treat[i] as usize;
            add(w * (per[a] + own[a]), pair);
        }
    }
    if let Some(k) = npair {
        ss = wk.resid[..k].iter().map(|v| v * v).sum();
    }
    Some(Fit { beta: b, se_naive: info.sqrt().recip(), se_robust: ss.sqrt() / info })
}

/// Pairs in which one member had the event while the other was still under observation
/// without it: [treated first, control first]. Pairs with both events on one day say
/// nothing about order and are left out.
fn first_in_pair(d: &Data, wk: &Work) -> [f64; 2] {
    let mut k = [0.0; 2];
    for &(a, b) in &wk.pairs {
        let time = |i: u32| {
            let e = wk.ev[i as usize];
            if e.is_nan() { (d.fu[i as usize], false) } else { (e, true) }
        };
        let ((ta, ea), (tb, eb)) = (time(a), time(b));
        if ea && (ta < tb || (ta == tb && !eb)) {
            k[0] += 1.0;
        } else if eb && (tb < ta || (tb == ta && !ea)) {
            k[1] += 1.0;
        }
    }
    k
}

/// Cox fit on the matched pairs.
fn cox_matched(d: &Data, wk: &mut Work, evs: &mut Vec<(usize, f64, usize)>) -> Option<Fit> {
    wk.fw.fill(0.0);
    evs.clear();
    for (k, &(a, b)) in wk.pairs.iter().enumerate() {
        for i in [a as usize, b as usize] {
            if wk.ev[i].is_nan() {
                let r = d.fu_rank[i] as usize;
                wk.fw[r] = 1.0;
                wk.fpair[r] = k as u32;
            } else {
                evs.push((i, 1.0, k));
            }
        }
    }
    let np = wk.pairs.len();
    cox(d, wk, evs, Some(np))
}

/// Cox fit with the weights in `wk.w` (0 = left out).
fn cox_weighted(d: &Data, wk: &mut Work, events: &[usize], evs: &mut Vec<(usize, f64, usize)>) -> Option<Fit> {
    for i in 0..wk.w.len() {
        wk.fw[d.fu_rank[i] as usize] = if wk.ev[i].is_nan() { wk.w[i] } else { 0.0 };
    }
    evs.clear();
    evs.extend(events.iter().filter(|&&i| wk.w[i] > 0.0).map(|&i| (i, wk.w[i], 0)));
    cox(d, wk, evs, None)
}

/// Largest |SMD| over covariates, using the weights in `wk.w`. With `unit`, weights are
/// all 0 or 1 and 0/1 columns are counted 64 patients at a time.
fn max_smd(d: &Data, w: &[f64], unit: bool) -> f64 {
    let p = d.p;
    let mut n = [0.0; 2];
    let mut s = vec![0.0; 2 * p];
    let mut mask = [vec![0u64; w.len() / 64 + 1], vec![0u64; w.len() / 64 + 1]];
    let other: Vec<usize> = (0..p).filter(|&j| d.bits[j].is_none()).collect();
    for i in 0..w.len() {
        if w[i] > 0.0 {
            let a = d.treat[i] as usize;
            n[a] += w[i];
            let x = &d.x[i * p..(i + 1) * p];
            if unit {
                mask[a][i / 64] |= 1 << (i % 64);
                for &j in &other {
                    s[a * p + j] += x[j];
                }
            } else {
                for (sum, v) in s[a * p..(a + 1) * p].iter_mut().zip(x) {
                    *sum += w[i] * v;
                }
            }
        }
    }
    if unit {
        for (j, col) in d.bits.iter().enumerate() {
            if let Some(col) = col {
                for a in 0..2 {
                    s[a * p + j] = mask[a].iter().zip(col).map(|(u, v)| (u & v).count_ones()).sum::<u32>() as f64;
                }
            }
        }
    }
    let mean: Vec<f64> = s.iter().enumerate().map(|(k, v)| v / n[k / p]).collect();
    // 0/1 columns: m(1 - m). Others: a second pass around this group's own mean, so that
    // neither the origin nor patients outside the group matter. `c` corrects the mean.
    let mut var: Vec<f64> = mean.iter().map(|m| m * (1.0 - m)).collect();
    if !other.is_empty() {
        let mut c = vec![0.0; 2 * p];
        other.iter().for_each(|&j| (var[j], var[p + j]) = (0.0, 0.0));
        for i in 0..w.len() {
            if w[i] > 0.0 {
                let a = d.treat[i] as usize * p;
                for &j in &other {
                    let e = d.x[i * p + j] - mean[a + j];
                    c[a + j] += w[i] * e;
                    var[a + j] += w[i] * e * e;
                }
            }
        }
        for &j in &other {
            for a in 0..2 {
                let k = a * p + j;
                var[k] = var[k] / n[a] - (c[k] / n[a]).powi(2);
            }
        }
    }
    let mut mx = 0.0f64;
    for j in 0..p {
        let (m0, m1) = (mean[j], mean[p + j]);
        let v = (var[j] + var[p + j]) / 2.0;
        // Differences this small are rounding of the values themselves
        let noise = 1e-12 * m0.abs().max(m1.abs());
        let gap = (m1 - m0).abs();
        if v > noise * noise {
            mx = mx.max(gap / v.sqrt());
        } else if gap > noise {
            mx = f64::INFINITY; // constant in each arm, but at different values
        }
    }
    mx
}

struct Opts {
    refit: bool,
    caliper: f64,
    trim_mode: i32,
    lo: f64,
    hi: f64,
}

/// Events and person-time by arm: [ev1, ev0, pt1, pt0] (unweighted), then
/// weighted [ev1, ev0, pt1, pt0].
fn tally(d: &Data, wk: &Work) -> ([f64; 4], [f64; 4]) {
    let (mut a, mut b) = ([0.0; 4], [0.0; 4]);
    for i in 0..d.fu.len() {
        let w = wk.w[i];
        if w > 0.0 {
            let k = 1 - d.treat[i] as usize;
            let e = !wk.ev[i].is_nan();
            let t = if e { wk.ev[i] } else { d.fu[i] };
            if e {
                a[k] += 1.0;
                b[k] += w;
            }
            a[2 + k] += t;
            b[2 + k] += w * t;
        }
    }
    (a, b)
}

fn one(d: &Data, wk: &mut Work, ev_id: &[i32], ev_t: &[f64], pv: &[i32], o: &Opts, out: &mut [f64], extra: &mut [f64]) {
    out.fill(f64::NAN);
    extra.fill(f64::NAN);
    for &i in pv {
        wk.keep[i as usize] = false;
    }
    let mut events = Vec::with_capacity(ev_id.len());
    for (&i, &t) in ev_id.iter().zip(ev_t) {
        let i = i as usize;
        if wk.keep[i] {
            wk.ev[i] = t;
            events.push(i);
        }
    }
    let mut n = [0usize; 2];
    for i in 0..d.fu.len() {
        if wk.keep[i] {
            n[d.treat[i] as usize] += 1;
        }
    }
    out[0] = n[1] as f64;
    out[1] = n[0] as f64;
    out[27] = events.len() as f64;
    if n[0] > 1 && n[1] > 1 {
        if o.refit && !refit_ps(d, wk) {
            restore(wk, pv, &events);
            return;
        }
        let width = if o.caliper.is_finite() { o.caliper * pooled_sd(d, &wk.lps, &wk.keep) } else { f64::INFINITY };
        let mut evs = Vec::with_capacity(events.len());
        // Further matching seeds first, the main one last: it leaves `wk.pairs` for below
        for s in (0..d.seeds.len()).rev() {
            if o.refit {
                wk.own = Some(Seed::new(d.seeds[s].key.clone(), &wk.lps, d.treat, d.order));
            }
            if o.refit || s + 1 == d.seeds.len() {
                lay_out(d, wk);
            }
            match_pairs(d, wk, s, width);
            if wk.pairs.is_empty() {
                continue;
            }
            if s == 0 {
                out[33..35].copy_from_slice(&first_in_pair(d, wk));
            }
            if let Some(f) = cox_matched(d, wk, &mut evs) {
                if s == 0 {
                    out[7] = f.beta;
                    out[8] = f.se_naive;
                    out[9] = f.se_robust;
                } else {
                    extra[2 * (s - 1)] = f.beta;
                    extra[2 * (s - 1) + 1] = f.se_robust;
                }
            }
        }
        wk.w.fill(0.0);
        for &(a, b) in &wk.pairs {
            wk.w[a as usize] = 1.0;
            wk.w[b as usize] = 1.0;
        }
        out[2] = wk.pairs.len() as f64;
        let (a, _) = tally(d, wk);
        out[3..7].copy_from_slice(&a);
        if !wk.pairs.is_empty() && d.p > 0 {
            out[10] = max_smd(d, &wk.w, true);
        }
        // Weighting arm
        iptw(d, wk, o.trim_mode, o.lo, o.hi);
        let (a, b) = tally(d, wk);
        out[11..15].copy_from_slice(&a);
        out[15..19].copy_from_slice(&b);
        if let Some(f) = cox_weighted(d, wk, &events, &mut evs) {
            out[19] = f.beta;
            out[20] = f.se_naive;
            out[21] = f.se_robust;
        }
        if d.p > 0 {
            out[22] = max_smd(d, &wk.w, false);
        }
        // Crude (risk set, unadjusted)
        for i in 0..d.fu.len() {
            wk.w[i] = if wk.keep[i] { 1.0 } else { 0.0 };
        }
        let (a, _) = tally(d, wk);
        out[29..33].copy_from_slice(&a);
        if let Some(f) = cox_weighted(d, wk, &events, &mut evs) {
            out[23] = f.beta;
            out[24] = f.se_naive;
            out[25] = f.se_robust;
        }
        if d.p > 0 {
            out[26] = max_smd(d, &wk.w, true);
        }
        out[28] = km_risk(d, wk, &events, n[0] + n[1]);
    }
    restore(wk, pv, &events);
}

fn restore(wk: &mut Work, pv: &[i32], events: &[usize]) {
    for &i in pv {
        wk.keep[i as usize] = true;
    }
    for &i in events {
        wk.ev[i] = f64::NAN;
    }
}

unsafe fn sl<'a, T>(p: *const T, n: usize) -> &'a [T] {
    if n == 0 { &[] } else { std::slice::from_raw_parts(p, n) }
}

#[no_mangle]
pub extern "C" fn hitds3_ncol() -> i32 {
    NCOL as i32
}

/// `key` holds `nseed` rankings of the n patients: the main seed, then further ones whose
/// PSM log HR and robust SE go to `extra` (2 x (nseed - 1) per outcome).
/// # Safety
/// Pointers must hold the lengths implied by n, p, m, nseed and the *_ptr arrays.
/// screen_outcomes() checks contents and shim.c checks lengths.
#[no_mangle]
pub unsafe extern "C" fn hitds3_screen(
    n: i32, p: i32, m: i32, nseed: i32, treat: *const i32, ps: *const f64, lps: *const f64,
    key: *const i32, fu: *const f64, xt: *const f64, ev_ptr: *const i32, ev_id: *const i32,
    ev_time: *const f64, pv_ptr: *const i32, pv_id: *const i32, caliper: f64,
    order: i32, trim_mode: i32, lo: f64, hi: f64, threads: i32,
    coef: *const f64, refit: i32, out: *mut f64, extra: *mut f64,
) -> i32 {
    let run = std::panic::AssertUnwindSafe(|| {
        let (n, p, m, ns) = (n as usize, p as usize, m as usize, nseed as usize);
        let (treat, lps, ps, fu) = (sl(treat, n), sl(lps, n), sl(ps, n), sl(fu, n));
        let (key, x) = (sl(key, n * ns), sl(xt, n * p));
        // Renumber patients by score: `perm[new] = old`, `new_id[old] = new`
        let perm = argsort(lps);
        let mut new_id = vec![0usize; n];
        for (i, &j) in perm.iter().enumerate() {
            new_id[j] = i;
        }
        let pick = |v: &[f64]| perm.iter().map(|&j| v[j]).collect::<Vec<f64>>();
        let (lps, ps, fu) = (pick(lps), pick(ps), pick(fu));
        let treat: Vec<i32> = perm.iter().map(|&j| treat[j]).collect();
        let x: Vec<f64> = perm.iter().flat_map(|&j| x[j * p..(j + 1) * p].iter().copied()).collect();
        let by_fu = argsort(&fu);
        let mut fu_rank = vec![0u32; n];
        for (r, &i) in by_fu.iter().enumerate() {
            fu_rank[i] = r as u32;
        }
        let mean: Vec<f64> = (0..p).map(|j| (0..n).map(|i| x[i * p + j]).sum::<f64>() / n as f64).collect();
        let mut coef = sl(coef, p + 1).to_vec();
        coef[0] += (0..p).map(|j| coef[j + 1] * mean[j]).sum::<f64>();
        let tied = refit != 0 || lps.windows(2).any(|w| w[0] == w[1]);
        let bits = (0..p).map(|j| {
            let mut b = vec![0u64; n / 64 + 1];
            for i in 0..n {
                match x[i * p + j] {
                    1.0 => b[i / 64] |= 1 << (i % 64),
                    0.0 => {}
                    _ => return None,
                }
            }
            Some(b)
        }).collect();
        let seeds = (0..ns).map(|s| {
            let k = &key[s * n..(s + 1) * n];
            Seed::new(perm.iter().map(|&j| k[j]).collect(), &lps, &treat, order)
        }).collect();
        let d = Data {
            treat: &treat, ps: &ps, lps: &lps, x: &x, p, bits, fu: &fu,
            fu_sorted: by_fu.iter().map(|&i| fu[i]).collect(),
            fu_treat: by_fu.iter().map(|&i| treat[i] as u8).collect(),
            fu_rank, seeds, tied, order, mean, coef,
        };
        let (ep, pp) = (sl(ev_ptr, m + 1), sl(pv_ptr, m + 1));
        let renum = |v: &[i32]| v.iter().map(|&i| new_id[i as usize] as i32).collect::<Vec<i32>>();
        let (ei, pi) = (renum(sl(ev_id, ep[m] as usize)), renum(sl(pv_id, pp[m] as usize)));
        let et = sl(ev_time, ep[m] as usize);
        let o = Opts { refit: refit != 0, caliper, trim_mode, lo, hi };
        let next = AtomicUsize::new(0);
        let nth = (threads.max(1) as usize).min(m.max(1));
        let nx = 2 * (ns - 1);
        let parts: Vec<Vec<(usize, [f64; NCOL], Vec<f64>)>> = std::thread::scope(|s| {
            let hs: Vec<_> = (0..nth).map(|_| s.spawn(|| {
                let mut wk = Work::new(&d);
                let mut res = Vec::new();
                loop {
                    let j = next.fetch_add(1, Ordering::Relaxed);
                    if j >= m {
                        return res;
                    }
                    let (a, b) = (ep[j] as usize, ep[j + 1] as usize);
                    let (mut row, mut ex) = ([f64::NAN; NCOL], vec![f64::NAN; nx]);
                    one(&d, &mut wk, &ei[a..b], &et[a..b], &pi[pp[j] as usize..pp[j + 1] as usize], &o, &mut row, &mut ex);
                    res.push((j, row, ex));
                }
            })).collect();
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        });
        if m > 0 {
            let out = std::slice::from_raw_parts_mut(out, m * NCOL);
            let extra: &mut [f64] = if nx > 0 { std::slice::from_raw_parts_mut(extra, m * nx) } else { &mut [] };
            for (j, row, ex) in parts.into_iter().flatten() {
                out[j * NCOL..(j + 1) * NCOL].copy_from_slice(&row);
                extra[j * nx..(j + 1) * nx].copy_from_slice(&ex);
            }
        }
    });
    if std::panic::catch_unwind(run).is_ok() { 0 } else { 1 }
}

/// Matching alone, for checks: `out` gets a 1-based pair id, 0 if unmatched.
/// Here `width` is in raw logit units.
/// # Safety
/// All arrays must have length n.
#[no_mangle]
pub unsafe extern "C" fn hitds3_match(
    n: i32, treat: *const i32, lps: *const f64, key: *const i32, width: f64, order: i32, out: *mut i32,
) -> i32 {
    let run = std::panic::AssertUnwindSafe(|| {
        let n = n as usize;
        let (treat, lps, key) = (sl(treat, n), sl(lps, n), sl(key, n));
        let d = Data {
            treat, ps: lps, lps, x: &[], p: 0, bits: vec![], fu: lps, fu_sorted: vec![], fu_treat: vec![], fu_rank: vec![],
            seeds: vec![Seed::new(key.to_vec(), lps, treat, order)], tied: false, order, mean: vec![], coef: vec![],
        };
        let mut wk = Work::new(&d);
        lay_out(&d, &mut wk);
        match_pairs(&d, &mut wk, 0, width);
        let out = std::slice::from_raw_parts_mut(out, n);
        out.fill(0);
        for (k, &(a, b)) in wk.pairs.iter().enumerate() {
            out[a as usize] = k as i32 + 1;
            out[b as usize] = k as i32 + 1;
        }
    });
    if std::panic::catch_unwind(run).is_ok() { 0 } else { 1 }
}
