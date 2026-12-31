SCREEN_COLS <- c("n1", "n0", "psm_pairs", "psm_ev1", "psm_ev0", "psm_pt1", "psm_pt0",
  "psm_beta", "psm_se_naive", "psm_se", "psm_smd", "iptw_ev1", "iptw_ev0", "iptw_pt1",
  "iptw_pt0", "iptw_wev1", "iptw_wev0", "iptw_wpt1", "iptw_wpt0", "iptw_beta",
  "iptw_se_naive", "iptw_se", "iptw_smd", "crude_beta", "crude_se_naive", "crude_se",
  "crude_smd", "n_events", "km_risk", "crude_ev1", "crude_ev0", "crude_pt1",
  "crude_pt0", "pairs_treated_first", "pairs_comparator_first")
ORDERS <- c(random = 0L, largest = 1L, smallest = 2L)
TRIMS <- c(none = 0L, truncate = 1L, drop = 2L)

#' Step 2a: one propensity score model for the whole cohort
#'
#' Scores are rounded to 9 decimals on the logit scale, so that patients with the same
#' covariates are exact ties rather than ordered by rounding noise.
#' @param cohort Table with id, treat (0/1) and the covariates.
#' @param covariates Column names. Missing values of text or factor columns become the level
#'   "unknown", as in the paper; missing numbers stop the run.
#' @return List: id, ps, lps (logit PS), X (design matrix without intercept), coefficients.
#' @export
fit_ps <- function(cohort, covariates) {
  id <- norm_id(cohort$id); treat <- cohort$treat
  if (length(m <- setdiff(covariates, names(cohort))))
    stop("cohort lacks: ", paste(m, collapse = ", "), call. = FALSE)
  if (is.null(id) || anyDuplicated(id)) stop("cohort needs a unique id column", call. = FALSE)
  if (!is.numeric(treat) || !all(treat %in% 0:1) || length(unique(treat)) < 2L)
    stop("cohort$treat must be numeric 0/1 with both arms present", call. = FALSE)
  d <- as.data.frame(cohort)[covariates]
  for (v in names(d)) if ((is.character(d[[v]]) || is.factor(d[[v]])) && anyNA(d[[v]])) {
    message(v, ": ", sum(is.na(d[[v]])), " missing value(s) form the level \"unknown\"")
    z <- as.character(d[[v]]); z[is.na(z)] <- "unknown"; d[[v]] <- z
  }
  if (anyNA(d)) stop("Missing covariate values: impute before fit_ps()", call. = FALSE)
  same <- vapply(d, function(v) length(unique(v)) < 2L, NA)
  if (any(same)) warning("Constant covariate(s) left out of the PS model: ",
                         paste(covariates[same], collapse = ", "), call. = FALSE)
  if (all(same)) stop("No covariate varies", call. = FALSE)
  X <- model.matrix(as.formula(paste("~", paste0("`", covariates[!same], "`", collapse = "+"))), d)
  f <- suppressWarnings(glm.fit(X, treat, family = binomial()))
  if (!f$converged) stop("Propensity score model did not converge", call. = FALSE)
  if (any(f$fitted.values < 1e-6 | f$fitted.values > 1 - 1e-6))
    warning("Propensity scores very close to 0 or 1: check overlap", call. = FALSE)
  lps <- round(as.vector(f$linear.predictors), 9) + 0             # + 0 turns -0 into 0
  list(id = id, ps = plogis(lps), lps = lps, X = X[, -1L, drop = FALSE], coefficients = f$coefficients)
}

# Random ranks tied to the patient id, one column per seed, so results do not depend on
# row order or on whether ids are text or numbers.
random_keys <- function(id, seeds) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, globalenv()))
  o <- order(text(id), method = "radix")
  vapply(seeds, function(s) {
    set.seed(s, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    key <- integer(length(o)); key[o] <- sample.int(length(o))
    key
  }, integer(length(id)))
}

#' Steps 2b-3: re-match, re-weight and fit Cox models for every outcome
#'
#' Matching is greedy, 1:1, without replacement. Equal distances are settled by a random
#' rank drawn from `seed` and tied to the patient id. Estimates are NA when all events
#' fall in one arm; see `not_estimable` in [hitds3()].
#'
#' @param cohort,outcomes From [build_cohort()] and [build_outcomes()].
#' @param ps From [fit_ps()]. All three must have the same patients in the same order.
#' @param caliper In SDs of the logit PS inside each risk set (pooled over arms).
#' @param match_order Which treated patients choose first; the paper does not say.
#'   "largest" (highest PS first) leaves poor balance when treated outnumber comparators.
#' @param seed Seed for matching order and ties.
#' @param ps_model "shared" uses one model for all outcomes, as in the paper. That model
#'   stops fitting once prevalent cases are removed, if a history of the outcome predicts
#'   treatment beyond the covariates; IPTW is then biased, and PSM can be, to a lesser degree. "refit" fits the same covariates
#'   again in each risk set.
#' @param trim "truncate" pulls extreme weights in to the percentiles; "drop"
#'   removes those patients. The paper says "trimmed". With strong
#'   confounding both leave some of it in, "drop" more so.
#' @param trim_q The two percentiles.
#' @param threads Rust threads.
#' @param extra_seeds Further matching seeds. Their PSM log hazard ratios and robust standard
#'   errors are returned in attribute `seed_runs`: a list of matrices `beta` and `se`, outcomes
#'   by seeds. Cheaper than separate calls, since each risk set is prepared once.
#' @param engine "rust", or "r" for the slow reference version (survival::coxph).
#' @return data.table, one row per outcome.
#' @export
screen_outcomes <- function(cohort, outcomes, ps, caliper = 0.2,
                            match_order = c("random", "largest", "smallest"), seed = 1L,
                            ps_model = c("shared", "refit"),
                            trim = c("truncate", "drop", "none"), trim_q = c(0.005, 0.995),
                            threads = max(1L, parallel::detectCores() - 1L, na.rm = TRUE),
                            extra_seeds = integer(), engine = c("rust", "r")) {
  ps_model <- match.arg(ps_model)
  match_order <- match.arg(match_order); trim <- match.arg(trim); engine <- match.arg(engine)
  id <- norm_id(cohort$id); n <- length(id); m <- length(outcomes$code)
  if (!inherits(outcomes, "hitds3_outcomes")) stop("outcomes must come from build_outcomes()", call. = FALSE)
  if (!identical(id, outcomes$id) || !identical(id, ps$id))
    stop("cohort, outcomes and ps list different patients or a different order. ",
         "Rebuild outcomes and ps after changing the cohort.", call. = FALSE)
  o <- outcomes
  stopifnot(n > 0L, all(cohort$treat %in% 0:1), length(ps$ps) == n, length(ps$lps) == n, nrow(ps$X) == n,
            !anyNA(ps$lps), !anyNA(ps$X), all(ps$ps > 0 & ps$ps < 1), all(is.finite(cohort$fu)), all(cohort$fu > 0),
            length(caliper) == 1L, !is.na(caliper), caliper > 0,
            length(trim_q) == 2L, trim_q[1] >= 0, trim_q[2] <= 1, trim_q[1] < trim_q[2],
            length(o$ev_ptr) == m + 1L, length(o$pv_ptr) == m + 1L, o$ev_ptr[1] == 0L, o$pv_ptr[1] == 0L,
            !is.unsorted(o$ev_ptr), !is.unsorted(o$pv_ptr), o$ev_ptr[m + 1L] == length(o$ev_id),
            o$pv_ptr[m + 1L] == length(o$pv_id), length(o$ev_time) == length(o$ev_id),
            all(is.finite(o$ev_time)), all(o$ev_time > 0), all(o$ev_id == floor(o$ev_id)), all(o$pv_id == floor(o$pv_id)), all(o$ev_id >= 0L & o$ev_id < n), all(o$pv_id >= 0L & o$pv_id < n),
            !anyDuplicated(paste(rep(seq_len(m), diff(o$ev_ptr)), o$ev_id)))
  if (any(o$ev_time > cohort$fu[o$ev_id + 1L])) stop("Events after the end of follow-up", call. = FALSE)
  threads <- as.integer(threads)
  if (length(threads) != 1L || is.na(threads) || threads < 1L) stop("threads must be 1 or more", call. = FALSE)
  key <- matrix(random_keys(id, c(seed, extra_seeds)), n)
  if (engine == "rust") {
    z <- .Call(C_screen, as.integer(cohort$treat), as.double(ps$ps), as.double(ps$lps) + 0, key,
      as.double(cohort$fu), t(ps$X) + 0, ncol(ps$X), o$ev_ptr, as.integer(o$ev_id),
      as.double(o$ev_time), o$pv_ptr, as.integer(o$pv_id), as.double(caliper),
      ORDERS[[match_order]], TRIMS[[trim]], as.double(trim_q), threads,
      ifelse(is.na(ps$coefficients), 0, ps$coefficients) + 0, as.integer(ps_model == "refit"))
    out <- z[[1L]]
    k <- seq_along(extra_seeds)
    b <- t(z[[2L]][2L * k - 1L, , drop = FALSE]); se <- t(z[[2L]][2L * k, , drop = FALSE])
  } else {
    one <- function(s) vapply(seq_len(m), function(j)
      screen_one_r(j, cohort, o, ps, key[, s], caliper, match_order, trim, trim_q, ps_model), numeric(length(SCREEN_COLS)))
    out <- one(1L)
    more <- lapply(seq_along(extra_seeds) + 1L, one)
    get <- function(v) matrix(as.double(unlist(lapply(more, function(q) q[match(v, SCREEN_COLS), ]))), m, length(more))
    b <- get("psm_beta"); se <- get("psm_se")
  }
  out[is.nan(out)] <- NA_real_
  res <- as.data.table(t(out)); setnames(res, SCREEN_COLS)
  res[, code := o$code]; setcolorder(res, "code")
  b[is.nan(b)] <- NA_real_; se[is.nan(se)] <- NA_real_
  if (length(extra_seeds)) setattr(res, "seed_runs", list(beta = b, se = se))
  if (ps_model == "refit" && (k <- sum(is.na(res$psm_pairs) & res$n1 > 1 & res$n0 > 1)))
    warning("PS model did not converge in ", k, " risk set(s): no estimates there", call. = FALSE)
  n1 <- res$n1 > res$n0
  if (any(n1)) warning(sum(n1), " outcome(s) have more treated than comparator patients: ",
    "1:1 matching then cannot keep all treated, so the PSM estimate is not the effect in the treated", call. = FALSE)
  for (k in c("psm", "iptw")) if (b <- sum(res[[paste0(k, "_smd")]] >= 0.1, na.rm = TRUE)) {
    # Variance of an SMD by chance alone. Weights count through their effective sizes in the whole cohort.
    f <- if (k == "iptw") { a <- as.integer(cohort$treat); w <- iptw_weights(a, ps$ps, trim, trim_q); vapply(1:0, function(v) sum(w[a == v])^2 / sum(w[a == v]^2) / sum(a == v), 0) }
    size <- if (k == "psm") 2 / res$psm_pairs else 1 / (f[1L] * res$n1) + 1 / (f[2L] * res$n0)
    big <- sum(res[[paste0(k, "_smd")]] >= pmax(0.1, qnorm(1 - 0.025 / ncol(ps$X)) * sqrt(size)), na.rm = TRUE)
    warning(toupper(k), ": largest SMD 0.10 or more in ", b, " of ", m, " outcome(s), ", big,
            " of them more than small risk sets explain by chance (among many outcomes a few such are expected)", call. = FALSE)
  }
  res[]
}

# Stabilized weights of the whole cohort
iptw_weights <- function(a, p, trim, trim_q) {
  w <- ifelse(a == 1, mean(a) / p, mean(1 - a) / (1 - p))
  q <- quantile(w, trim_q, names = FALSE)
  if (trim == "truncate") w <- pmin(pmax(w, q[1]), q[2])
  if (trim == "drop") w[w < q[1] | w > q[2]] <- 0
  w
}

#' Balance of each covariate in the whole cohort
#'
#' Standardized mean differences (treated minus comparator) before adjustment, after matching
#' and after weighting, with the settings of a screen. Risk sets of single outcomes leave out
#' prevalent cases. Where many patients have a history of the outcome, balance there can be much
#' worse; the largest SMD of each outcome is in [screen_outcomes()]. A mean difference near 0 does not
#' show that a curved effect of a number (such as calendar year) is balanced.
#' @param cohort,ps,caliper,match_order,seed,trim,trim_q As in [screen_outcomes()].
#' @return data.table: covariate, crude, psm, iptw. Attribute `n` holds the numbers of treated,
#'   comparators and matched pairs.
#' @export
covariate_balance <- function(cohort, ps, caliper = 0.2, match_order = c("random", "largest", "smallest"), seed = 1L,
                              trim = c("truncate", "drop", "none"), trim_q = c(0.005, 0.995)) {
  match_order <- match.arg(match_order); trim <- match.arg(trim)
  if (!identical(norm_id(cohort$id), ps$id)) stop("cohort and ps list different patients or a different order", call. = FALSE)
  a <- as.integer(cohort$treat); l <- ps$lps
  width <- if (is.finite(caliper)) caliper * sqrt((var(l[a == 1]) + var(l[a == 0])) / 2) else Inf
  pair <- .Call(C_match, a, as.double(l) + 0, random_keys(ps$id, seed)[, 1L], as.double(width), ORDERS[[match_order]])
  w <- iptw_weights(a, ps$ps, trim, trim_q)
  smd <- function(u) apply(ps$X, 2L, function(x) {
    m <- vapply(0:1, function(k) sum((u * x)[a == k]) / sum(u[a == k]), 0)
    v <- vapply(0:1, function(k) sum((u * (x - m[k + 1L])^2)[a == k]) / sum(u[a == k]), 0)
    if (mean(v) > 0) (m[2L] - m[1L]) / sqrt(mean(v)) else if (m[1L] == m[2L]) 0 else sign(m[2L] - m[1L]) * Inf
  })
  out <- data.table(covariate = colnames(ps$X), crude = smd(rep(1, length(a))), psm = smd(as.numeric(pair > 0)), iptw = smd(w))
  setattr(out, "n", c(treated = sum(a), comparator = sum(1 - a), pairs = max(pair)))
  out[]
}
