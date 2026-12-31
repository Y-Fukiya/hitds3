# Which part of the paper's calibration causes false signals: shrinking first, or ignoring the uncertainty of the null?
# "flagged" here is the lower calibrated limit above 1, without the rest of the paper's rule.
suppressMessages({library(data.table); library(hitds3)}); z <- as.data.table(read.csv(gzfile("results/estimates.csv.gz"))); z[, k := code - 900000L]
f <- function(x, r) { m <- tapply(x, r, mean, na.rm = TRUE); round(100 * c(mean(m), sd(m) / sqrt(length(m))), 1) }
out <- rbindlist(lapply(c("hidden", "rare"), function(s) rbindlist(lapply(c("known", "all"), function(v) {
  d <- z[set == s]; b <- d[[paste0(v, "_psm_beta")]]; d[, `:=`(b = b, s = d[[paste0(v, "_psm_se")]])]
  r <- d[, { h <- shrink_semibayes(b, s); n <- k %in% 11:50 & is.finite(b)
    g <- function(b, s, p) calibrate(b, s, suppressWarnings(fit_null(b[n], s[n])), propagate = p)$lcl > 1
    .(k = k, `shrunk, null taken as known (paper)` = g(h$beta, h$se, FALSE), `not shrunk, null taken as known` = g(b, s, FALSE),
      `shrunk, null uncertain` = g(h$beta, h$se, TRUE), `not shrunk, null uncertain (calraw)` = g(b, s, TRUE)) }, by = rep]
  rbindlist(lapply(names(r)[-(1:2)], function(w) { a <- f(r[k %in% 51:150][[w]], r[k %in% 51:150]$rep); e <- f(r[k %in% 151:155][[w]], r[k %in% 151:155]$rep)
    data.table(set = s, covariates = v, calibration = w, false_pct = a[1], mc_se = a[2], found_pct = e[1], found_mc_se = e[2]) })) }))))
fwrite(out, "results/decomposition.csv"); print(out)
