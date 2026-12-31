#' hitds3: high-throughput target trial emulation
#' @useDynLib hitds3, .registration = TRUE
#' @import data.table
#' @importFrom stats as.formula binomial glm.fit model.matrix optimize pnorm qnorm
#'   quantile rbinom rexp rlnorm rnorm runif sd plogis var
#' @importFrom survival coxph Surv coxph.control
#' @keywords internal
"_PACKAGE"

utils::globalVariables(c(".", "norm", "pairs_treated_first", "pairs_comparator_first", "end", "end_date", "crude_ev1", "crude_ev0", "k", "n", "bad", "vocabulary", "N", "age", "code", "id", "index", "day", "date", "class", "trt", "both", "prev",
  "fu", "pid", "time", "j", "is_nco", "candidate", "psm_sig", "iptw_sig", "psm_sb_beta", "psm_sb_se", "psm_beta",
  "psm_se", "calraw_q", "calraw_p", "prioritized", "both_calibrations", "cal_hr", "cal_lcl", "cal_ucl", "cal_p", "e_value_ci",
  "comparator_per_1000py", "excess_per_1000py", "matched_rate_diff_per_1000py", "psm_ev0", "psm_ev1", "psm_pt0",
  "psm_pt1", "exact_p", "sex", "death_date", "stability", "balanced", "psm_smd", "iptw_smd", "harm_p", "harm_q", "iptw_ev1", "iptw_ev0", "iptw_beta",
  "psm_hr_mean", "cl", "calraw_lcl"))
