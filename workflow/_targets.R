library(targets)
if (!isTRUE(l10n_info()[["UTF-8"]])) stop("A UTF-8 locale is required. Set for example LC_ALL=C.UTF-8 (LANG=ja_JP.UTF-8)")
tar_option_set(packages = "data.table")
tar_source("R")

file_target <- function(name, file) tar_target_raw(name, file, format = "file")
always <- tar_cue("always")

list(
  # 入力。cdm.duckdb と config/ が変わると、関係する部分だけを計算し直す
  file_target("cdm_file", "data/cdm.duckdb"),
  file_target("study_file", "config/study.R"), file_target("classes_file", "config/drug_classes.csv"),
  file_target("cov_file", "config/covariates.csv"), file_target("nco_file", "config/nco.csv"), file_target("scenario_file", "config/scenarios.csv"),
  # hitds3の中身はtargetsから見えないので、版の番号に依存させる
  tar_target(version, as.character(packageVersion("hitds3")), cue = always),

  tar_target(classes, read_classes(classes_file)),
  tar_target(designs, check_design_classes(read_designs(study_file), classes)),
  tar_target(covariates, read_covariates(cov_file, classes)),
  tar_target(nco, read_nco(nco_file, designs[[1]]$cohort$code_system)),
  tar_target(scenarios, read_scenarios(scenario_file, designs)),

  # 使う設計ごとにデータを作り、シナリオごとに解析する
  tar_target(specs, designs[unique(scenarios$design)], iteration = "list"),
  tar_target(data_sets, { version; make_data(cdm_file, classes, specs, covariates, nco) }, pattern = map(specs), iteration = "list"),
  tar_target(scenario_data, data_sets[[match(scenarios$design, vapply(data_sets, `[[`, "", "design"))]], pattern = map(scenarios), iteration = "list"),
  tar_target(fits, { version; run_scenario(scenarios, scenario_data) }, pattern = map(scenarios, scenario_data), iteration = "list"),

  tar_target(main_index, which(scenarios$main)),
  tar_target(main_fit, fits[[main_index]]),
  tar_target(main_data, scenario_data[[main_index]]),
  tar_target(names_, code_names(cdm_file, sort(unique(unlist(lapply(fits, function(f) f$fit$estimates$code)))), designs[[1]]$omop)),
  tar_target(estimates, stack_estimates(fits, names_)),
  tar_target(stages, stack_stages(fits)),
  tar_target(signals, compare_signals(estimates)),
  tar_target(not_estimable, stack_not_estimable(fits, names_)),
  tar_target(balance, { version; main_balance(main_fit, main_data) }),
  tar_target(arms, describe_cohort(main_data$cohort)),
  tar_target(balance_plot, plot_balance(balance)),
  tar_target(overlap_plot, plot_overlap(main_fit, main_data)),
  tar_target(messages, unique(rbindlist(lapply(fits, function(f) data.table(scenario = rep(f$scenario, length(f$warnings)), message = ja(f$warnings), warning = f$warnings))))),

  tar_target(cdm_md5, as.list(tools::md5sum(cdm_file))),
  tar_target(prov, provenance(cdm_md5, c(study_file, classes_file, cov_file, nco_file, scenario_file), version), cue = always),
  tar_target(outputs, write_outputs(list(estimates = estimates, stages = stages, signals = signals, not_estimable = not_estimable,
    balance = balance, arms = arms, warnings = messages, scenarios = scenarios), prov), format = "file"),
  file_target("report_qmd", "report.qmd"), file_target("report_css", "report.css"),
  tar_target(report, render_report(report_qmd, report_css, main_fit, main_data, estimates, stages, signals, not_estimable, balance, arms, balance_plot,
    overlap_plot, messages, prov, designs, scenarios, nco), format = "file")
)
