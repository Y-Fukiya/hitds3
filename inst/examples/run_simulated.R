# 小規模な模擬データでStep 1〜6を通す。数秒で終わる。
library(hitds3)
s <- simulate_ehr(n = 8000, n_codes = 800, n_signals = 20, n_nco = 50, seed = 1)
cohort <- build_cohort(s$patients, s$rx, s$dx, s$encounters,
                       covariate_dx = s$covariate_dx, covariate_rx = s$covariate_rx)
print(attr(cohort, "attrition"))
nco <- s$truth[nco == TRUE, code]
outcomes <- build_outcomes(s$dx, cohort, min_events = 10, always = nco)
covariates <- c("age", "sex", names(s$covariate_dx), names(s$covariate_rx))
fit <- hitds3(cohort, outcomes, covariates, nco = nco)
print(fit)
data.table::fwrite(fit$estimates, "hitds3_estimates.csv")
