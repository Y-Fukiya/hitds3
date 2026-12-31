# 警告を捨てずに、値と一緒に返す。エラーなら、場所とそれまでの警告を付けて止める
with_warnings <- function(expr, where) {
  w <- character()
  v <- tryCatch(withCallingHandlers(expr, warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") }),
    error = function(e) stop(where, ": ", conditionMessage(e), if (length(w)) paste0("\nその前の警告: ", paste(unique(w), collapse = "\n")), call. = FALSE))
  list(value = v, warnings = unique(w))
}

# 接続は保存できないので、使うたびに読み取り専用で開いて閉じる
with_con <- function(file, f) {
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), file, read_only = TRUE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  f(con)
}

# 1つのdesignのコホートとアウトカム
make_data <- function(file, classes, spec, covariates, nco) {
  named <- function(k) { d <- covariates[covariates$kind == k, ]; stats::setNames(d$value, d$name) }
  if (length(m <- setdiff(spec$drop_nco_group, nco$group)))
    stop("designs$", spec$design, "$drop_nco_group が nco.csv の group にありません: ", paste(m, collapse = ", "), call. = FALSE)
  out <- nco$group %in% spec$drop_nco_group
  codes <- nco$code[!out]
  # 外した陰性対照は、転帰としても調べない。残した陰性対照は、excludeに当たっても残る（alwaysが優先）
  escape <- function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)
  skip <- c(spec$exclude, if (any(out)) paste0("^", escape(nco$code[out]), "$"))
  skip <- if (length(skip)) paste(skip, collapse = "|") else character()
  r <- with_warnings(with_con(file, function(con) {
    db <- do.call(hitds3::omop_db, c(list(con, split(classes$concept_id, classes$class)), spec$omop))
    co <- do.call(hitds3::build_cohort, c(list(db), spec$cohort, list(covariate_dx = named("dx"), covariate_rx = named("rx"))))
    if (length(unique(co$treat)) < 2L) stop("治療群か対照群に1人も残りませんでした。残った人数: ",
      paste(names(attr(co, "attrition")), attr(co, "attrition"), sep = " = ", collapse = "、"), call. = FALSE)
    y <- as.integer(format(as.Date(co$index, origin = "1970-01-01"), "%Y"))
    data.table::set(co, j = "index_year", value = y); data.table::set(co, j = "index_year_group", value = year_groups(y))
    data.table::set(co, j = "index_year_cat", value = as.character(y))
    co <- hitds3::limit_followup(co, spec$lag, spec$max_followup)
    list(cohort = co, outcomes = hitds3::build_outcomes(db, co, min_events = spec$min_events, always = codes, exclude = skip))
  }), paste("設計", spec$design))
  c(list(design = spec$design), r$value, list(nco = codes, covariates = c(spec$baseline, covariates$name),
    seed = spec$seed, n_seeds = spec$n_seeds, warnings = r$warnings))
}

# 開始年を、人数がなるべく等しい、最大5つの期間に分ける
year_groups <- function(y) {
  b <- unique(stats::quantile(y, 1:4 / 5, type = 1, names = FALSE)); b <- b[b < max(y)]
  if (!length(b)) b <- max(y[y < max(y)], -Inf)                   # 8割以上が最後の年に始めたときも、それより前と分ける
  g <- findInterval(y, b, left.open = TRUE)
  r <- vapply(split(y, g), function(v) paste(unique(range(v)), collapse = "-"), "")
  unname(r[as.character(g)])
}

# hitds3の警告を、報告書のために日本語にする。知らない警告は原文のまま
ja <- function(x) {
  rule <- c(
    "^Shrinkage may hide systematic error in the negative controls \\(omega ([0-9.]+) after, ([0-9.]+) before.*" = "縮約が陰性対照の系統誤差を隠している可能性があります（ωは縮約後\\1、縮約前\\2）。陰性対照の推定が粗いための偶然でも起こります。「縮約なし較正HR」と見比べてください",
    "^(PSM|IPTW): largest SMD 0.10 or more in ([0-9]+) of ([0-9]+) outcome\\(s\\), ([0-9]+) of them.*" = "\\1: \\3転帰のうち\\2件で、最大の標準化差が0.10以上です。そのうち\\4件は、人数の少なさによる偶然では説明しにくい大きさです（多くの転帰を調べれば、偶然でも少数は出ます）",
    "^([0-9]+) outcome\\(s\\) have more treated than comparator patients.*" = "\\1転帰で治療群が対照群より多く、1:1マッチングでは治療群の全員を残せません。PSMの結果は治療群全体での効果ではありません",
    "^Only ([0-9]+) negative controls.*" = "陰性対照が\\1件しかなく、論文の方法で較正したP値は小さめに出ます",
    "^([0-9]+) of ([0-9]+) negative controls are not among the outcomes: (.*)$" = "陰性対照\\2件のうち\\1件は、発症がなく使えませんでした: \\3",
    "^([0-9]+) code\\(s\\) in `always` have no events: (.*)$" = "発症のない陰性対照が\\1件あります: \\2",
    "^No DEATH table.*" = "DEATH表がないため、死亡で追跡を打ち切っていません",
    "^No drug exposure matches class (.*)$" = "処方が1件もない薬効群があります: \\1",
    "^Covariate '(.*)' \\((.*)\\) matches nobody$" = "共変量\\1（\\2）に当てはまる人がいません",
    "^exclude_dx_rx '(.*)': no cohort patient has a prescription of class (.*) up to index.*" = "除外規則\\1は誰も除外していません。\\2の処方がある人がいないためです",
    "^Propensity scores very close to 0 or 1.*" = "傾向スコアが0か1にごく近い人がいます。重なりを確認してください",
    "^Constant covariate\\(s\\) left out of the PS model: (.*)$" = "全員が同じ値の共変量を、傾向スコアのモデルから外しました: \\1",
    "^dx: dropped ([0-9]+) row\\(s\\) whose vocabulary is not ICD10CM$" = "ICD-10-CM以外の診断を\\1行除きました",
    "^No prescription has class (.*)$" = "処方が1件もない薬効群があります: \\1",
    "^([0-9]+) drug concept\\(s\\) belong to more than one class$" = "複数の薬効群に入っている薬が\\1件あります",
    "^([0-9]+) patient\\(s\\) older than 120 at index.*" = "開始時に120歳を超える人が\\1人います。生年月日を確認してください",
    "^(.*): dropped ([0-9]+) row\\(s\\) with a missing id or date$" = "\\1の表で、IDか日付のない\\2行を除きました",
    "^dx: dropped ([0-9]+) row\\(s\\) with a blank or non-(.*) code$" = "コードが空欄か、\\2の形でない診断を\\1行除きました",
    "^dx seems to contain ICD-9 codes.*" = "診断にICD-9のコードが混ざっているようです。Eで始まるICD-9コードはICD-10と区別できません",
    "^PS model did not converge in ([0-9]+).*" = "\\1件の転帰で、傾向スコアのモデルが収束せず、推定できませんでした")
  for (k in seq_along(rule)) x <- sub(names(rule)[k], rule[[k]], x)
  x
}

# スレッド数は結果を変えないので、設定ではなく環境変数で渡す（変えても再計算されない）
threads <- function() {
  n <- suppressWarnings(as.integer(Sys.getenv("HITDS3_THREADS", "2")))
  if (is.na(n) || n < 1L) stop("環境変数 HITDS3_THREADS は1以上の整数にしてください", call. = FALSE)
  n
}

run_scenario <- function(s, d) {
  r <- with_warnings(hitds3::hitds3(d$cohort, d$outcomes, d$covariates, d$nco, tau2 = s$tau2, seed = d$seed, n_seeds = d$n_seeds,
                                    ps_model = s$ps_model, trim = s$trim, caliper = s$caliper, threads = threads()),
                     paste("シナリオ", s$scenario))
  list(scenario = s$scenario, main = s$main, settings = s, seed = d$seed, fit = r$value, warnings = unique(c(d$warnings, r$warnings)))
}

# コードの名称。1コード1行にする
code_names <- function(file, codes, omop) with_con(file, function(con) {
  tab <- paste0(if (!is.null(omop$schema)) paste0(omop$schema, "."), "concept")
  source <- identical(omop$code, "source")
  has <- !inherits(try(DBI::dbGetQuery(con, paste("SELECT 1 FROM", tab, "LIMIT 0")), silent = TRUE), "try-error")
  if (!has) return(data.table::data.table(code = codes, concept_name = ""))
  k <- data.table::as.data.table(DBI::dbGetQuery(con, paste(
    "SELECT", if (source) "CAST(concept_code AS VARCHAR)" else "CAST(CAST(concept_id AS BIGINT) AS VARCHAR)", "AS code, min(concept_name) AS concept_name FROM", tab,
    if (source) "WHERE vocabulary_id = 'ICD10CM'", "GROUP BY 1")))
  k <- k[match(codes, k$code), "concept_name"]
  data.table::data.table(code = codes, concept_name = ifelse(is.na(k$concept_name), "", k$concept_name))
})

stack_estimates <- function(fits, names) {
  d <- data.table::rbindlist(lapply(fits, function(f) cbind(scenario = f$scenario, main = f$main, f$fit$estimates)))
  data.table::set(d, j = "concept_name", value = names$concept_name[match(d$code, names$code)])
  data.table::setcolorder(d, c("scenario", "main", "code", "concept_name", "is_nco"))
  d[]
}

stack_stages <- function(fits) data.table::rbindlist(lapply(fits, function(f)
  data.table::data.table(scenario = f$scenario, stage = names(f$fit$stages), n = as.integer(f$fit$stages))))

stack_not_estimable <- function(fits, names) {
  d <- data.table::rbindlist(lapply(fits, function(f) if (nrow(f$fit$not_estimable)) cbind(scenario = f$scenario, main = f$main, f$fit$not_estimable) else
    cbind(data.table::data.table(scenario = character(), main = logical()), f$fit$not_estimable)))
  data.table::set(d, j = "concept_name", value = names$concept_name[match(d$code, names$code)])
  d[]
}

# どれかのシナリオで優先された転帰。主解析で優先されたかどうかを in_main で分ける
compare_signals <- function(est) {
  hit <- unique(est$code[est$prioritized])
  d <- est[est$code %in% hit, ]
  lo <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
  hi <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  first <- function(x) if (length(x)) x[1L] else NA_real_
  one <- function(k) { r <- d[d$code == k, ]; m <- r[r$main, ]
    data.table::data.table(code = k, concept_name = r$concept_name[1], in_main = isTRUE(m$prioritized[1]),
      n_scenarios = nrow(r), n_prioritized = sum(r$prioritized), n_balanced = sum(r$prioritized & r$balanced), main_both_cal = isTRUE(m$both_calibrations[1]), n_both_cal = sum(r$both_calibrations), main_hr = first(m$cal_hr), main_lcl = first(m$cal_lcl), main_ucl = first(m$cal_ucl),
      hr_min = lo(r$cal_hr), hr_max = hi(r$cal_hr)) }
  empty <- data.table::data.table(code = character(), concept_name = character(), in_main = logical(), n_scenarios = integer(), n_prioritized = integer(), n_balanced = integer(), main_both_cal = logical(), n_both_cal = integer(),
    main_hr = numeric(), main_lcl = numeric(), main_ucl = numeric(), hr_min = numeric(), hr_max = numeric())
  out <- data.table::rbindlist(c(list(empty), lapply(hit, one)))
  out[order(-out$main_both_cal, -out$in_main, -out$n_both_cal, -out$n_prioritized, out$code), ]
}

main_balance <- function(m, d) hitds3::covariate_balance(d$cohort, m$fit$ps, caliper = m$settings$caliper, seed = m$seed, trim = m$settings$trim)

plot_balance <- function(b) {
  d <- data.table::melt(b, id.vars = "covariate", variable.name = "set", value.name = "smd")
  d$set <- factor(d$set, c("crude", "psm", "iptw"), c("Before", "Matched (PSM)", "Weighted (IPTW)"))
  lv <- b$covariate[order(abs(b$crude))]
  ggplot2::ggplot(d, ggplot2::aes(smd, factor(covariate, lv), shape = set, colour = set)) +
    ggplot2::geom_vline(xintercept = c(-0.1, 0.1), linetype = 2, colour = "grey60") + ggplot2::geom_point(size = 2) +
    ggplot2::scale_colour_manual(values = c("grey50", "#0072B2", "#D55E00")) +
    ggplot2::labs(x = "Standardized mean difference", y = NULL, shape = NULL, colour = NULL) + ggplot2::theme_minimal()
}

plot_overlap <- function(m, d) {
  x <- data.frame(ps = m$fit$ps$ps, arm = factor(d$cohort$treat, 1:0, c("Treated", "Comparator")))
  ggplot2::ggplot(x, ggplot2::aes(ps, ggplot2::after_stat(density), fill = arm)) +
    ggplot2::geom_histogram(position = "identity", alpha = 0.5, bins = 40) + ggplot2::scale_fill_manual(values = c("#D55E00", "#0072B2")) +
    ggplot2::labs(x = "Propensity score", y = "Density", fill = NULL) + ggplot2::theme_minimal()
}

# 群ごとの人数、追跡期間、年齢など
describe_cohort <- function(co) data.table::rbindlist(lapply(1:0, function(k) {
  d <- co[co$treat == k, ]
  data.table::data.table(arm = c("comparator", "treated")[k + 1L], n = nrow(d), age_mean = mean(d$age), female_pct = 100 * mean(d$sex == "F"),
    year_median = stats::median(d$index_year), year_q1 = stats::quantile(d$index_year, .25, names = FALSE), year_q3 = stats::quantile(d$index_year, .75, names = FALSE), fu_median_days = stats::median(d$fu), fu_q1 = stats::quantile(d$fu, .25, names = FALSE), fu_q3 = stats::quantile(d$fu, .75, names = FALSE), person_years = sum(d$fu) / 365.25)
}))

# 設定がコミット済みかどうか。無視指定（.gitignore）されたファイルも「未コミット」に数える
git_state <- function(files) {
  git <- function(...) { o <- suppressWarnings(tryCatch(system2("git", c(...), stdout = TRUE, stderr = FALSE), error = function(e) structure("", status = 1L)))
    if (is.null(attr(o, "status"))) o else NULL }
  commit <- git("rev-parse", "HEAD")
  if (is.null(commit)) return(list(commit = NA_character_, uncommitted = files))
  ok <- vapply(files, function(f) length(git("ls-files", "--", shQuote(f))) > 0 && length(git("diff", "--name-only", "HEAD", "--", shQuote(f))) == 0, NA)
  list(commit = commit[1], uncommitted = unname(files[!ok]))
}

provenance <- function(cdm_md5, files, version) {
  pk <- c("data.table", "survival", "duckdb", "targets")
  c(list(hitds3 = version, r = R.version.string, platform = R.version$platform,
         packages = as.list(stats::setNames(vapply(pk, function(p) as.character(utils::packageVersion(p)), ""), pk)),
         md5 = c(cdm_md5, as.list(tools::md5sum(files)))), git_state(files))
}

# 前回のファイルを残さず、結果が空でも見出しは書く
write_outputs <- function(tables, prov) {
  dir.create("output", showWarnings = FALSE)
  f <- file.path("output", paste0(names(tables), ".csv"))
  unlink(f)
  for (i in seq_along(tables)) utils::write.csv(tables[[i]], f[i], row.names = FALSE, na = "", fileEncoding = "UTF-8")
  j <- file.path("output", "provenance.json")
  jsonlite::write_json(prov, j, auto_unbox = TRUE, pretty = TRUE, digits = NA)
  c(f, j)
}

render_report <- function(qmd, ...) {
  quarto::quarto_render(qmd, quiet = TRUE)
  sub("\\.qmd$", ".html", qmd)
}
