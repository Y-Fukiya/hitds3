# runs/*.csv -> results/estimates.csv.gz: one row per dataset and condition
suppressMessages(library(data.table)); f <- list.files("runs", "[.]known[.]csv$"); dir.create("results", showWarnings = FALSE)
z <- rbindlist(lapply(f, function(k) {
  b <- sub("[.]known[.]csv$", "", k); g <- function(s) if (file.exists(p <- file.path("runs", paste0(b, ".", s, ".csv")))) fread(p)
  h <- function(s) { e <- g(s); out <- e[, .(code, psm_beta, psm_se, iptw_beta, iptw_se, cal_hr, cal_lcl, cal_ucl, prioritized, calraw_hr, calraw_lcl, calraw_ucl, calraw_p, calraw_q, omega_raw = omraw, sec)]
    setnames(out, names(out)[-1], paste0(s, "_", names(out)[-1])); out }
  o <- merge(h("known"), h("all"), by = "code", all = TRUE); cm <- g("cm")
  if (!is.null(cm)) o <- merge(o, cm[, .(code = outcomeId, cm_beta = logRr, cm_se = seLogRr, cm_lcl = ci95Lb, cm_ucl = ci95Ub, cm_cal_hr = calibratedRr, cm_cal_lcl = calibratedCi95Lb, cm_cal_ucl = calibratedCi95Ub, cm_cal_p = calibratedP, cm_sec = sec)], by = "code", all = TRUE)
  p <- strsplit(b, ".", fixed = TRUE)[[1]]; cbind(set = p[1], rep = as.integer(p[2]), o) }), fill = TRUE)
for (v in c("cm_beta", "cm_se", "cm_lcl", "cm_ucl", "cm_cal_hr", "cm_cal_lcl", "cm_cal_ucl", "cm_cal_p", "cm_sec")) if (!v %in% names(z)) z[, (v) := NA_real_]
n <- names(z)[vapply(z, is.double, NA)]; z[, (n) := lapply(.SD, signif, 6), .SDcols = n]; setorder(z, set, rep, code); fwrite(z, "results/estimates.csv.gz")
