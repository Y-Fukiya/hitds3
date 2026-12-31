#' Steps 2-6 on a prepared cohort
#'
#' `prioritized` is the paper's rule. It does not control the false discovery rate and
#' is a ranking aid only. The paper shrinks before it calibrates. If the negative controls are
#' less precise than an outcome, shrinkage hides their systematic error, omega comes out too
#' small, and precise outcomes with no effect are prioritized too often. Compare
#' `null$omega` with `null_raw$omega`, which is estimated before shrinkage; a warning is given
#' when the first is less than half the second. The warning is a hint, not a test: with
#' imprecise controls it also comes up by chance (3 to 4 in 10 simulated runs with standard errors of
#' 0.3 to 0.5 and no systematic error), and it stayed silent in 2 to 5 in 10 runs that did have
#' the problem. Its absence is no reassurance: also look at `calraw_*`.
#'
#' Columns of `estimates` that the paper does not have:
#' * `both_calibrations`: prioritized, and the lower limit `calraw_lcl` is above 1 as well. `calraw_*`
#'   does not shrink first and, unlike the paper's calibration, allows for the uncertainty of the
#'   null. With imprecise negative controls that uncertainty matters more than the shrinkage. The
#'   flag prevents many false signals there, at the price of missing more weak effects. With few negative
#'   controls it is conservative. It is still a ranking aid: hidden confounding that the negative
#'   controls do not share stays, and so do chance findings among many outcomes. Without systematic error the
#'   two calibrations nearly coincide and the flag adds nothing.
#' * `calraw_*`: calibration of the unshrunken PSM estimates, with the uncertainty of the
#'   null included (see [calibrate()]). `calraw_q` is the Benjamini-Hochberg q value of `calraw_p`
#'   over all outcomes but the negative controls. Both are two-sided:
#'   look at `calraw_hr` for the direction. They are only as
#'   good as the negative controls: other outcomes must share their error distribution.
#' * `psm_hr_mean`, `psm_seed_sd`, `psm_hr_min`, `psm_hr_max`: the raw PSM hazard ratio over
#'   the main seed and `n_seeds` more: geometric mean, SD on the log scale, range. This is
#'   Monte Carlo noise from the matching order, not an interval.
#' * `stability`: share of the further seeds in which the PSM part of the rule holds (prior
#'   mean and null kept from the main run). It measures reproducibility of the matching, not
#'   the chance that a signal is true: false signals often score near 1.
#' * `balanced`: largest SMD below 0.10 in both analyses.
#' * `harm_p`, `harm_q`: one-sided sign test over matched pairs, and its q value over all
#'   outcomes but the negative controls. Counted are pairs in which one member had the event
#'   while the other was still under observation (`pairs_treated_first`,
#'   `pairs_comparator_first`). It is exact if both members of a pair have the same hazard at
#'   every time and follow-up ends for reasons unrelated to the outcome. Then the hazard's
#'   shape, arms followed for different lengths, and likeness within pairs do not matter.
#'   Follow-up that ends at the last encounter breaks the second condition, because the event
#'   itself is an encounter: an arm with rarer visits then seems to have more events. Use a
#'   known end of observation (`end_date`) there. Power is low, since events after the
#'   partner's follow-up are lost, so a large P is no reassurance. Systematic error is not
#'   calibrated. Meant for outcomes with no hazard ratio.
#'
#' @param cohort,outcomes From [build_cohort()] and [build_outcomes()].
#' @param covariates Column names for [fit_ps()].
#' @param nco Codes of negative control outcomes, chosen before seeing estimates.
#' @param tau2,target See [shrink_semibayes()].
#' @param seed Seed of the main run, the one the paper's rule is applied to.
#' @param n_seeds Further matching seeds for every outcome. 0 turns this off.
#' @param ... Passed to [screen_outcomes()].
#' @return `hitds3` object: `estimates` (one row per outcome), `signals`,
#'   `not_estimable` (outcomes with matched events in one arm only, most suggestive of harm
#'   first), `stages`, `null`, `null_raw`, `mu` and `ps`.
#' @export
hitds3 <- function(cohort, outcomes, covariates, nco, tau2 = 0.25, target = "global",
                   seed = 1L, n_seeds = 20L, ...) {
  nco <- unique(norm_codes(nco, outcomes$code_system))
  if (length(m <- setdiff(nco, outcomes$code)))
    warning(length(m), " of ", length(nco), " negative controls are not among the outcomes: ",
            paste(utils::head(m, 5), collapse = ", "), call. = FALSE)
  ps <- fit_ps(cohort, covariates)
  e <- screen_outcomes(cohort, outcomes, ps, seed = seed, extra_seeds = seed + seq_len(n_seeds), ...)
  runs <- attr(e, "seed_runs"); setattr(e, "seed_runs", NULL)
  z <- qnorm(0.975)
  mu <- c()
  for (m in c("psm", "iptw")) {
    b <- e[[paste0(m, "_beta")]]; s <- e[[paste0(m, "_se")]]
    e[, (paste0(m, "_raw_sig")) := !is.na(b) & b - z * s > 0]
    sh <- shrink_semibayes(b, s, tau2, target)
    mu[m] <- attr(sh, "mu")
    e[, (paste0(m, c("_sb_beta", "_sb_se"))) := .(sh$beta, sh$se)]
    e[, (paste0(m, "_sig")) := !is.na(sh$beta) & sh$beta - z * sh$se > 0]
  }
  e[, is_nco := code %in% nco]
  e[, candidate := psm_sig & iptw_sig & !is_nco]

  # As in the paper: null fitted to shrunken NCO estimates, applied to shrunken targets
  null <- fit_null(e[is_nco == TRUE, psm_sb_beta], e[is_nco == TRUE, psm_sb_se])
  cal <- calibrate(e$psm_sb_beta, e$psm_sb_se, null)
  e[, paste0("cal_", names(cal)) := cal]
  e[, prioritized := candidate & cal_lcl > 1]

  null_raw <- suppressWarnings(fit_null(e[is_nco == TRUE, psm_beta], e[is_nco == TRUE, psm_se]))
  if (omega_lost(null$omega, null_raw$omega))
    warning(sprintf("Shrinkage may hide systematic error in the negative controls (omega %.3f after, %.3f before; %s): %s",
                    null$omega, null_raw$omega, "imprecise controls can also differ by chance", "compare cal_* with calraw_*"), call. = FALSE)
  cr <- calibrate(e$psm_beta, e$psm_se, null_raw, propagate = TRUE)
  e[, c("calraw_hr", "calraw_lcl", "calraw_ucl", "calraw_p") := .(cr$hr, cr$lcl, cr$ucl, cr$p)]
  e[, both_calibrations := prioritized & !is.na(calraw_lcl) & calraw_lcl > 1]
  e[, calraw_q := NA_real_]
  e[is_nco == FALSE, calraw_q := stats::p.adjust(calraw_p, "BH")]

  # How much does the random matching order matter?
  e[, c("stability", "psm_hr_mean", "psm_seed_sd", "psm_hr_min", "psm_hr_max") := NA_real_]
  if (n_seeds > 0) {
    hit <- vapply(seq_len(n_seeds), function(i) {
      sh <- shrink_semibayes(runs$beta[, i], runs$se[, i], tau2, mu[["psm"]])
      !is.na(sh$beta) & sh$beta - z * sh$se > 0 & calibrate(sh$beta, sh$se, null)$lcl > 1
    }, logical(nrow(e)))
    b <- cbind(e$psm_beta, runs$beta)
    over <- function(f) apply(b, 1L, function(v) if (sum(!is.na(v)) < 2L) NA_real_ else f(v[!is.na(v)]))
    e[, stability := rowMeans(matrix(hit, nrow(e)))]
    e[, `:=`(psm_hr_mean = exp(over(mean)), psm_seed_sd = over(sd), psm_hr_min = exp(over(min)), psm_hr_max = exp(over(max)))]
  }

  e[, balanced := !is.na(psm_smd) & !is.na(iptw_smd) & psm_smd < 0.1 & iptw_smd < 0.1]
  common <- !is.na(e$km_risk) & e$km_risk > 0.15
  e[, e_value := e_value(cal_hr, common = common)]
  e[, e_value_ci := e_value(cal_hr, ifelse(cal_hr >= 1, cal_lcl, cal_ucl), common)]
  # Paper: calibrated HR applied to the comparator rate. Rates are in the matched set.
  py <- 365.25 * 1000
  e[, comparator_per_1000py := psm_ev0 / psm_pt0 * py]
  e[, excess_per_1000py := comparator_per_1000py * (cal_hr - 1)]
  e[, matched_rate_diff_per_1000py := (psm_ev1 / psm_pt1 - psm_ev0 / psm_pt0) * py]

  n2 <- e$pairs_treated_first + e$pairs_comparator_first
  e[, harm_p := ifelse(n2 > 0, stats::pbinom(pairs_treated_first - 1, n2, 0.5, lower.tail = FALSE), NA_real_)]
  e[, harm_q := NA_real_]
  e[is_nco == FALSE, harm_q := stats::p.adjust(harm_p, "BH")]
  ne <- e[is.na(psm_beta) & xor(psm_ev1 > 0, psm_ev0 > 0),
          .(code, is_nco, events_only_in = ifelse(psm_ev1 > 0, "treated", "comparator"), psm_ev1, psm_ev0,
            crude_ev1, crude_ev0, iptw_hr = exp(iptw_beta), harm_p, harm_q)]
  setorder(ne, harm_p)

  stages <- c(screened = outcomes$n_screened, enough_events = nrow(e),
    psm_estimable = sum(!is.na(e$psm_beta)), iptw_estimable = sum(!is.na(e$iptw_beta)),
    psm_raw = sum(e$psm_raw_sig), iptw_raw = sum(e$iptw_raw_sig),
    psm_shrunk = sum(e$psm_sig), iptw_shrunk = sum(e$iptw_sig),
    both = sum(e$candidate), prioritized = sum(e$prioritized), both_calibrations = sum(e$both_calibrations))
  structure(list(estimates = e[], signals = e[prioritized == TRUE][order(cal_p)], not_estimable = ne,
                 stages = stages, mu = mu, null = null, null_raw = null_raw, ps = ps), class = "hitds3")
}

#' @export
print.hitds3 <- function(x, ...) {
  cat("HiT-DS3 screen\n"); print(x$stages)
  cat(sprintf("Empirical null (%d NCOs): HR %.3f, omega %.3f after shrinkage; HR %.3f, omega %.3f before\n",
              x$null$n, exp(x$null$delta), x$null$omega, exp(x$null_raw$delta), x$null_raw$omega))
  r <- stats::median(x$estimates$psm_seed_sd / x$estimates$psm_se, na.rm = TRUE)
  if (is.finite(r)) cat(sprintf("Matching noise: seed SD is %.0f%% of the standard error (median outcome)\n", 100 * r))
  if (n <- sum(x$not_estimable$harm_q < 0.1, na.rm = TRUE))
    cat(n, "outcome(s) have matched events in the treated arm only, harm_q < 0.1: see $not_estimable\n")
  if (nrow(x$signals)) {
    cat("Prioritized by the paper's rule. This is a ranking, not proof: false discoveries are not controlled.\n",
        "both_cal: the calibration without shrinkage agrees (calraw_lcl > 1). It does not guard against chance.\n",
        "calraw_q comes from a separate calibration, so it need not follow cal_p. It relies on the negative controls sharing the other outcomes' systematic error.\n", sep = "")
    print(x$signals[, .(code, HR = round(cal_hr, 2), LCL = round(cal_lcl, 2), UCL = round(cal_ucl, 2),
      cal_p = signif(cal_p, 2), both_cal = both_calibrations, calraw_q = signif(calraw_q, 2), 
      stability = round(stability, 2), balanced, E = round(e_value, 2), excess_1000PY = round(excess_per_1000py, 2))], topn = 15)
  }
  invisible(x)
}

# Has shrinkage taken away more than half of a spread worth mentioning?
omega_lost <- function(after, before) before > 0.05 && after < before / 2
