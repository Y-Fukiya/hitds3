# 研究の設計。項目名を間違えるとエラーで止まる。
study <- list(
  cohort = list(                         # hitds3::build_cohort() に渡す
    treated = "Celecoxib", comparator = "Diclofenac",
    study_start = "1900-01-01", study_end = "2019-12-31",
    washout = 365, min_age = 18, covariate_days = Inf,
    code_system = "none",
    include_dx = NULL, exclude_dx = NULL, exclude_dx_rx = NULL
  ),
  omop = list(schema = NULL, descendants = FALSE, follow_up = "observation_period", code = "concept"),
  min_events = 10,
  exclude = character(),                 # 調べない診断コードの正規表現。論文と同じにするなら "^[STV-Z]"（ICD-10-CM）
  baseline = c("age", "sex", "race"),    # 開始年の index_year_cat、index_year_group、index_year も使える（README）
  lag = 0, max_followup = Inf,           # hitds3::limit_followup() に渡す（日）
  drop_nco_group = character(),          # nco.csv の group で、使わない陰性対照
  seed = 1, n_seeds = 20
)

# 感度分析で変える点だけを書く。scenarios.csv の design 列から名前で選ぶ。
# 比較薬を変える例: other_comparator = list(cohort = list(comparator = "Naproxen"))
designs <- list(
  base = list(),
  index_year = list(baseline = c("age", "sex", "race", "index_year_group")),
  lag_30d = list(lag = 30),
  first_year = list(max_followup = 365),
  nco_no_fracture = list(drop_nco_group = "fracture")
)
