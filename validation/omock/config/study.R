study <- list(
  cohort = list(treated = "DrugA", comparator = c("DrugB", "DrugC"), study_start = "1970-01-01", study_end = "2020-01-01", washout = 365, min_age = 18,
    covariate_days = Inf, code_system = "none", include_dx = NULL, exclude_dx = NULL, exclude_dx_rx = NULL),
  omop = list(schema = NULL, descendants = TRUE, follow_up = "observation_period", code = "concept"),
  min_events = 10, exclude = character(), baseline = c("age", "sex", "race"), lag = 0, max_followup = Inf, drop_nco_group = character(), seed = 1, n_seeds = 20)
designs <- list(base = list(), year = list(baseline = c("age", "sex", "race", "index_year_group")), lag_30d = list(lag = 30), vs_B = list(cohort = list(comparator = "DrugB")))
