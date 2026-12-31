# One standard error for all, or one each
same_length <- function(beta, se) {
  if (!is.numeric(beta) || !is.numeric(se)) stop("beta and se must be numeric", call. = FALSE)
  if (length(se) == 1L) return(rep(se, length(beta)))
  if (length(se) != length(beta)) stop("beta and se differ in length", call. = FALSE)
  se
}

#' Step 4: semi-Bayesian shrinkage, beta_j ~ N(mu, tau2)
#' @param beta,se Log hazard ratios and standard errors.
#' @param tau2 Prior variance.
#' @param target "global" (inverse-variance weighted mean, as in the paper), "zero",
#'   or a number.
#' @return data.table with beta and se; the target used is in attribute `mu`.
#' @export
shrink_semibayes <- function(beta, se, tau2 = 0.25, target = "global") {
  se <- same_length(beta, se)
  ok <- is.finite(beta) & is.finite(se) & se > 0
  mu <- if (is.numeric(target)) target else switch(target, zero = 0,
    global = sum((beta / se^2)[ok]) / sum((1 / se^2)[ok]), stop("unknown target"))
  b <- tau2 / (tau2 + se^2)
  out <- data.table(beta = b * beta + (1 - b) * mu, se = sqrt(b) * se)
  out[!ok, `:=`(beta = NA_real_, se = NA_real_)]
  setattr(out, "mu", mu)
  out[]
}

#' Step 5a: empirical null N(delta, omega^2) from negative controls, by ML
#'
#' With few negative controls the null is poorly known; see `propagate` in [calibrate()].
#' @param beta,se Log hazard ratios and standard errors of the negative controls.
#' @return List: delta, omega, n, and the estimates used (beta, se).
#' @export
fit_null <- function(beta, se) {
  se <- same_length(beta, se)
  ok <- is.finite(beta) & is.finite(se) & se > 0
  beta <- beta[ok]; se <- se[ok]
  if (length(beta) < 5L) stop("Need at least 5 estimable negative controls, have ", length(beta), call. = FALSE)
  if (length(beta) < 30L) warning("Only ", length(beta), " negative controls: P values calibrated by the paper's method will be too small", call. = FALSE)
  d <- function(o) { w <- 1 / (se^2 + o^2); sum(w * beta) / sum(w) }
  nll <- function(o) { v <- se^2 + o^2; 0.5 * sum(log(v) + (beta - d(o))^2 / v) }
  # With unequal standard errors the likelihood can have several peaks: scan, then refine
  # around every local minimum and keep the best.
  top <- 5 * sd(beta) + max(se)
  g <- c(0, exp(seq(log(min(se, top) / 1000), log(top), length.out = 400L)))
  y <- vapply(g, nll, 0)
  k <- which(y <= c(Inf, y[-length(y)]) & y <= c(y[-1L], Inf))
  best <- lapply(k, function(i) optimize(nll, g[c(max(1L, i - 1L), min(length(g), i + 1L))], tol = 1e-10))
  v <- vapply(best, `[[`, 0, "objective"); i <- which.min(v)
  o <- if (y[1L] <= v[i]) 0 else best[[i]]$minimum
  list(delta = d(o), omega = o, n = length(beta), beta = beta, se = se)
}

#' Step 5b: calibrated estimate, 95% CI and two-sided P
#' @param beta,se Log hazard ratios and standard errors.
#' @param null Result of [fit_null()].
#' @param propagate FALSE treats the fitted null as known, as in the paper. TRUE averages
#'   over the uncertainty in delta and omega (flat priors) and gives a predictive interval and
#'   tail probability. That avoids the too small P values of the plug-in with few negative
#'   controls, at the price of being conservative there. It assumes that the negative controls
#'   are independent: if they are correlated, P values are still too small.
#' @return data.table: beta, se (NA if `propagate`), hr, lcl, ucl, p. All NA where `beta` or `se` is
#'   not finite or `se` is not above 0.
#' @export
calibrate <- function(beta, se, null, propagate = FALSE) {
  z <- qnorm(0.975); se <- same_length(beta, se)
  bad <- !(is.finite(beta) & is.finite(se) & se > 0)
  beta[bad] <- NA_real_; se[bad] <- NA_real_
  if (!propagate) {
    b <- beta - null$delta; s <- sqrt(se^2 + null$omega^2)
    return(data.table(beta = b, se = s, hr = exp(b), lcl = exp(b - z * s), ucl = exp(b + z * s),
                      p = 2 * pnorm(-abs(b / s))))
  }
  mx <- null_mix(null)
  ok <- which(!bad)
  cdf <- function(x) {                                # P(true log HR <= x)
    r <- numeric(length(ok))
    for (i in seq_along(mx$w)) r <- r + mx$w[i] * pnorm((x - beta[ok] + mx$d[i]) / sqrt(se[ok]^2 + mx$v[i]))
    r
  }
  quant <- function(p) {
    # The mixture lies between the outermost tails of its parts
    s <- vapply(mx$v, function(v) sqrt(se[ok]^2 + v), numeric(length(ok))); s <- matrix(s, length(ok))
    at <- outer(beta[ok], mx$d, `-`)
    lo <- apply(at - 10 * s, 1L, min); hi <- apply(at + 10 * s, 1L, max)
    for (i in 1:45) { m <- (lo + hi) / 2; up <- cdf(m) < p; lo <- ifelse(up, m, lo); hi <- ifelse(up, hi, m) }
    (lo + hi) / 2
  }
  out <- data.table(beta = rep(NA_real_, length(beta)), se = NA_real_, hr = NA_real_, lcl = NA_real_, ucl = NA_real_, p = NA_real_)
  if (length(ok)) {
    f0 <- cdf(0); b <- beta[ok] - sum(mx$w * mx$d)
    up <- numeric(length(ok))                         # upper tail, summed directly to keep small P values
    for (i in seq_along(mx$w)) up <- up + mx$w[i] * pnorm((beta[ok] - mx$d[i]) / sqrt(se[ok]^2 + mx$v[i]))
    set(out, ok, "beta", b); set(out, ok, "hr", exp(b)); set(out, ok, "p", pmin(1, 2 * pmin(f0, up)))
    set(out, ok, "lcl", exp(quant(0.025))); set(out, ok, "ucl", exp(quant(0.975)))
  }
  out[]
}

# Uncertainty of the null as a normal mixture: weights w, means d, variances v.
# Given omega, delta is normal. Omega runs over (0, Inf) on a log grid: with a flat prior its
# upper tail falls only as a power, and with few negative controls that tail matters.
# With many controls log omega has a posterior SD of about 1 / sqrt(2 n), so the step shrinks with n.
null_mix <- function(null) {
  om <- exp(seq(log(min(null$se)) - 12, log(max(null$se, sd(null$beta))) + 14, by = min(0.05, 0.2 / sqrt(length(null$beta)))))
  g <- vapply(om, function(o) {
    v <- null$se^2 + o^2; w <- sum(1 / v); d <- sum(null$beta / v) / w
    c(d, 1 / w, -0.5 * sum(log(v) + (null$beta - d)^2 / v) - 0.5 * log(w))
  }, numeric(3))
  w <- exp(g[3, ] - max(g[3, ])) * om                 # om: Jacobian of the log scale
  k <- which(w > 1e-9 * sum(w))
  list(w = w[k] / sum(w[k]), d = g[1, k], v = om[k]^2 + g[2, k])
}

#' Step 6: E-value for a hazard ratio
#' @param ratio Hazard ratio.
#' @param bound CI limit nearer to 1; when given, its E-value is returned instead.
#' @param common TRUE where the outcome is common (over 15% by the end of follow-up):
#'   the hazard ratio is first converted to an approximate risk ratio (VanderWeele 2017).
#' @return Numeric vector.
#' @export
e_value <- function(ratio, bound = NULL, common = FALSE) {
  f <- function(r) {
    common <- rep_len(common, length(r))
    r <- ifelse(r < 1, 1 / r, r)
    r <- ifelse(common, (1 - 0.5^sqrt(r)) / (1 - 0.5^sqrt(1 / r)), r)
    r + sqrt(r * (r - 1))
  }
  if (is.null(bound)) return(f(ratio))
  ifelse((ratio - 1) * (bound - 1) <= 0, 1, f(bound))
}
