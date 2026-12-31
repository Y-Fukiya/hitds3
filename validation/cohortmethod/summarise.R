# Score both tools against the simulated truth. Reads results/estimates.csv.gz, writes results/summary.csv
suppressMessages(library(data.table)); z <- as.data.table(read.csv(gzfile("results/estimates.csv.gz"))); z[, k := code - 900000L]
hr <- c(1.5, 2, 2, 3, 3, .5); z[, truth := ifelse(k %in% 151:156, hr[pmax(1, k - 150)], 1)]
z <- z[k > 10 & !k %in% 11:50]                                   # risk factors and negative controls are not scored
z[, cm_q := p.adjust(cm_cal_p, "BH"), by = .(set, rep)]
rules <- list("paper rule, 10 true risk factors" = quote(known_prioritized), "paper rule, all conditions" = quote(all_prioritized),
  "both calibrations, 10 true risk factors" = quote(known_prioritized & known_calraw_lcl > 1), "both calibrations, all conditions" = quote(all_prioritized & all_calraw_lcl > 1),
  "calraw_q < 0.1, all conditions" = quote(all_calraw_q < .1 & all_calraw_hr > 1),
  "CohortMethod, calibrated CI" = quote(cm_cal_lcl > 1), "CohortMethod, calibrated q < 0.1" = quote(cm_q < .1 & cm_cal_hr > 1), "CohortMethod, uncalibrated CI" = quote(cm_lcl > 1))
out <- rbindlist(lapply(unique(z$set), function(s) rbindlist(lapply(names(rules), function(r) {
  d <- z[set == s]; if (grepl("Cohort", r)) d <- d[!is.na(cm_sec)]; if (!nrow(d)) return(NULL)
  d[, hit := as.logical(eval(rules[[r]]))]; a <- d[truth == 1, .(f = mean(hit, na.rm = TRUE), n = sum(hit, na.rm = TRUE)), by = rep]; b <- d[truth > 1, .(s = mean(hit %in% TRUE)), by = rep]
  data.table(set = s, rule = r, datasets = nrow(a), false_pct = 100 * mean(a$f), mc_se = 100 * sd(a$f) / sqrt(nrow(a)), false_per_dataset = mean(a$n), found_pct = 100 * mean(b$s), found_mc_se = 100 * sd(b$s) / sqrt(nrow(b))) }))))
num <- names(out)[vapply(out, is.double, NA)]; out[, (num) := lapply(.SD, round, 1), .SDcols = num]; fwrite(out, "results/summary.csv"); print(out)
if (any(!is.na(z$cm_beta))) {
cat("\nMean difference in log HR, hitds3 (all conditions) - CohortMethod:\n"); print(z[!is.na(cm_beta), .(diff = round(mean(all_psm_beta - cm_beta, na.rm = TRUE), 4), correlation = round(cor(all_psm_beta, cm_beta, use = "c"), 3), sec_hitds3 = median(all_sec), sec_cohortmethod = median(cm_sec)), by = set]) }
