suppressMessages(library(data.table)); e <- rbindlist(lapply(list.files("reps", "csv$", full.names = TRUE), fread), fill = TRUE); e[, k := code - 900000]
tru <- c(1.5, 2, 2, 3, 3, .5); e[, hr := ifelse(k %in% 151:156, tru[pmax(1, k - 150)], 1)]
cat("reps", uniqueN(e$rep), " treated", range(e$n1), " omega median", median(e[, om[1], by = rep]$V1), "\n")
cl <- function(x, r) { m <- tapply(x, r, mean, na.rm = TRUE); sprintf("%.4f (%.4f)", mean(m), sd(m) / sqrt(length(m))) }
n <- e[k <= 150]; for (m in c("psm", "iptw")) { b <- n[[paste0(m, "_beta")]]; s <- n[[paste0(m, "_se")]]
  cat(m, "null: mean logHR", cl(b, n$rep), " coverage", cl(abs(b) < 1.96 * s, n$rep), "\n") }
z <- n[is_nco == FALSE]                                          # the controls fitted the null, so they cannot test it
cat("calraw coverage", cl(z$calraw_lcl <= 1 & z$calraw_ucl >= 1, z$rep), "\n"); cat("prioritized null", cl(z$prioritized, z$rep), " per run", mean(z[, sum(prioritized), by = rep]$V1), range(z[, sum(prioritized), by = rep]$V1), "of", nrow(z)/uniqueN(z$rep), "\n")
cat("calraw_q<.1 & HR>1 null per run", mean(z[, sum(calraw_q < .1 & calraw_hr > 1, na.rm = TRUE), by = rep]$V1), "\n")
print(e[k %in% 151:156, .(true = hr[1], ev = median(psm_ev1 + psm_ev0), psm = round(exp(mean(psm_beta)), 2), iptw = round(exp(mean(iptw_beta)), 2), cal = round(exp(mean(log(cal_hr))), 2), cov_psm = mean(abs(psm_beta - log(hr)) < 1.96 * psm_se), cov_iptw = mean(abs(iptw_beta - log(hr)) < 1.96 * iptw_se), found = sum(prioritized), qfound = sum(calraw_q < .1 & calraw_hr > 1)), by = k][order(k)])
w <- e[k == 157]; cat("one-arm: n", nrow(w), " harm_q<.1:", sum(w$harm_q < .1, na.rm = TRUE), " prioritized", sum(w$prioritized), "\n")
cat("null harm_p<.05", cl(z$harm_p < .05, z$rep), " harm_q<.1 null", sum(z$harm_q < .1, na.rm = TRUE), "\n")
