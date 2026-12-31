#' Simulated EHR tables with known effects
#'
#' New users of an SGLT2i or a comparator. Baseline conditions confound, and one
#' unmeasured factor adds systematic error. This is a favourable setting: negative
#' controls and other outcomes share the same error distribution, the PS model is nearly
#' right and hazards are proportional. Do not read false discovery rates off it as
#' general properties.
#' @param n,n_codes,n_signals,n_nco Numbers of patients, codes, true signals and
#'   negative controls.
#' @param confounding Effect of the unmeasured factor on treatment (log odds).
#' @param seed Random seed.
#' @return List: patients, rx, dx, encounters, truth (code, log HR, nco flag),
#'   covariate_dx, covariate_rx.
#' @export
simulate_ehr <- function(n = 5000, n_codes = 500, n_signals = 20, n_nco = 40,
                         confounding = 0.4, seed = 1) {
  set.seed(seed)
  cdx <- c(cvd = "I25.1", hf = "I50.9", af = "I48.9", cevd = "I63.9", htn = "I10", lipid = "E78.5",
           ckd = "N18.3", obesity = "E66.9", neuropathy = "G62.9", depression = "F32.9",
           anxiety = "F41.9", anemia = "D64.9", asthma = "J45.9", oa = "M19.9", thyroid = "E03.9",
           sleep = "G47.3", cancer = "C80.1")
  crx <- c(metformin = "Metformin", insulin = "Insulin", statin = "Statin", acei = "ACEI", arb = "ARB",
           bb = "BetaBlocker", ccb = "CCB", diuretic = "Diuretic", opioid = "Opioid", ppi = "PPI")
  id <- seq_len(n)
  age <- pmin(pmax(rnorm(n, 62, 11), 19), 95); female <- rbinom(n, 1, .47)
  U <- rnorm(n)
  C <- vapply(seq_len(length(cdx) + length(crx)), function(k)
    rbinom(n, 1, plogis(rnorm(1, -1.5, .7) + .3 * (age - 62) / 11)), numeric(n))
  colnames(C) <- c(names(cdx), names(crx))
  lp <- C %*% rnorm(ncol(C), 0, .35) - .25 * (age - 62) / 11 + confounding * U
  A <- rbinom(n, 1, plogis(lp - mean(lp) - .7))
  s0 <- days("2016-01-01"); s1 <- days("2023-06-30"); span <- s1 - s0
  idx <- s0 + floor(span * ifelse(A == 1, stats::rbeta(n, 2.6, 1.2), stats::rbeta(n, 1.1, 1.6)))
  idx <- pmin(idx, s1 - 5)
  loss <- idx + ceiling(rexp(n, 1 / (9 * 365)))
  death <- idx + ceiling(rexp(n, .02 / 365 * exp(.6 * (age - 62) / 11)))
  end <- pmin(loss, death, s1); fu <- end - idx

  known <- c("B37.3", "N76.0", "D75.1", "N89.8")
  pool <- setdiff(paste0(rep(LETTERS[1:18], each = 1000), sprintf("%02d.", rep(0:99, each = 10)), 0:9),
                  c(known, cdx))
  pool <- pool[!grepl("^(E1[01]|O24|N18)", pool)]
  codes <- c(known, sample(pool, n_codes - length(known)))
  rate <- pmin(rlnorm(n_codes, log(4e-4), 1.6), .03); rate[1:4] <- c(.008, .006, .003, .004)
  common <- which(rate > 1e-3 & seq_len(n_codes) > 4)
  if (length(n_signals) != 1L || is.na(n_signals) || n_signals < 4) stop("n_signals must be 4 or more", call. = FALSE)
  if (length(common) < n_signals + n_nco) stop("n_codes too small for n_signals + n_nco")
  pick <- sample(common, n_signals - 4 + n_nco)
  sig <- c(1:4, pick[seq_len(n_signals - 4)]); nco <- setdiff(pick, sig)
  theta <- numeric(n_codes); theta[sig] <- log(runif(n_signals, 1.4, 2.2))

  x <- cbind((age - 62) / 11, female, C)
  rec <- lapply(seq_len(n_codes), function(j) {
    b <- numeric(ncol(x)); b[1:2] <- rnorm(2, .1, .2); b[sample(3:ncol(x), 4)] <- rnorm(4, .25, .25)
    h0 <- rate[j] / 365 * exp(drop(x %*% b) + rnorm(1, .15, .15) * U)
    if (j %in% c(1, 2, 4)) h0 <- h0 * female
    h <- h0 * exp(theta[j] * A)
    t <- ceiling(rexp(n) / h); i <- which(t <= fu)
    p <- which(runif(n) < 1 - exp(-h0 * 1095))
    data.table(id = c(id[i], p), day = c(idx[i] + t[i], idx[p] - floor(runif(length(p), 0, 1095))), code = rep(codes[j], length(i) + length(p)))
  })
  back <- function(k) idx[k] - floor(runif(length(k), 1, 364))
  base <- rbindlist(lapply(names(cdx), function(v) { k <- which(C[, v] == 1)
    data.table(id = k, day = back(k), code = cdx[[v]]) }))
  dx <- rbindlist(c(rec, list(base, data.table(id = id, day = back(id), code = "E11.9"))))
  cls <- ifelse(A == 1, "SGLT2i", sample(c("DPP4i", "GLP1RA", "SU", "TZD"), n, TRUE, c(.3, .25, .35, .1)))
  rx <- rbindlist(c(list(data.table(id = id, day = idx, class = cls)), lapply(names(crx), function(v) {
    k <- which(C[, v] == 1); data.table(id = k, day = back(k), class = crx[[v]]) })))
  dt <- function(d) d[, .SD][, `:=`(date = as.Date(day, origin = "1970-01-01"), day = NULL)][]
  list(patients = data.table(id = id, birth_date = as.Date(idx - round(age * 365.25), origin = "1970-01-01"),
         sex = ifelse(female == 1, "F", "M"),
         death_date = as.Date(ifelse(death <= pmin(loss, s1), death, NA), origin = "1970-01-01")),
       rx = dt(rx), dx = dt(dx),
       encounters = dt(data.table(id = rep(id, 2), day = c(idx - 1100, pmin(loss, s1)))),
       truth = data.table(code = codes, log_hr = theta, nco = seq_len(n_codes) %in% nco),
       covariate_dx = vapply(cdx, function(z) paste0("^", gsub(".", "\\.", z, fixed = TRUE)), ""),
       covariate_rx = crx)
}
