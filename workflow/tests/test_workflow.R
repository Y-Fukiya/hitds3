# ワークフローの自動テスト。プロジェクトの直下で実行する: Rscript tests/test_workflow.R
# 模擬データでOMOPのDuckDBを一時フォルダに作り、結果をhitds3の直接の呼び出しと比べる。数分かかる。
suppressMessages({library(data.table); library(targets)})
root <- normalizePath("."); stopifnot(file.exists("_targets.R"))
work <- file.path(tempfile("wf_"), "案件 A"); dir.create(work, recursive = TRUE)     # 空白と日本語を含むパス
for (d in c("config", "R", "data")) dir.create(file.path(work, d))
for (f in c("_targets.R", "report.qmd", "report.css", file.path("R", list.files("R")), file.path("config", list.files("config")))) file.copy(file.path(root, f), file.path(work, f))
setwd(work)
for (f in list.files("R", full.names = TRUE)) source(f)
n_ok <- 0L
ok <- function(what, x) { if (!isTRUE(x)) stop("失敗: ", what, if (!is.logical(x)) paste0("\n", paste(x, collapse = "\n")), call. = FALSE); n_ok <<- n_ok + 1L; cat("ok  ", what, "\n") }
fails <- function(what, expr, pattern) { m <- tryCatch({ expr; "エラーにならない" }, error = conditionMessage); ok(what, if (grepl(pattern, m)) TRUE else m) }
make <- function() { suppressWarnings(suppressMessages(tar_make(reporter = "silent"))); p <- tar_progress(); p$name[p$progress == "completed"] }
edit <- function(f, from, to) { t <- readLines(f, encoding = "UTF-8"); n <- sub(from, to, t, fixed = TRUE); stopifnot(!identical(t, n)); writeLines(n, f, useBytes = TRUE); invisible(t) }
restore <- function(f, t) writeLines(t, f, useBytes = TRUE)

# ---- 模擬データ: 2^31を超えるID、ICD-10-CMのソースコード、別スキーマ、治療群だけで起きる転帰
s <- hitds3::simulate_ehr(5000, 350, n_signals = 14, n_nco = 40, seed = 1)
P <- 3e9; for (k in c("patients", "rx", "dx", "encounters")) s[[k]] <- copy(s[[k]])[, id := id + P]
tr <- s$rx[class == "SGLT2i"][order(id)][1:60]
z <- s$rx[class %in% c("SGLT2i", "DPP4i", "GLP1RA", "SU", "TZD") & date >= as.Date("2016-01-01"), .(date = min(date) + 60L, new = class[which.min(date)] == "SGLT2i"), by = id]
s$dx <- rbind(s$dx, z[new == TRUE][seq(1, .N, 6), .(id, code = "T78.2", date)], z[new == FALSE][seq(1, .N, 60), .(id, code = "T78.2", date)], tr[, .(id, code = "R57.9", date = date + 5L)], use.names = TRUE)
cls <- sort(unique(s$rx$class)); cid <- 2147483648 + 10 * seq_along(cls); cd <- sort(unique(s$dx$code))
con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), "data/cdm.duckdb"); invisible(DBI::dbExecute(con, "CREATE SCHEMA omop"))
w <- function(n, d) { DBI::dbWriteTable(con, "tmp", as.data.frame(d)); DBI::dbExecute(con, sprintf("CREATE TABLE omop.%s AS SELECT * FROM tmp", n)); DBI::dbExecute(con, "DROP TABLE tmp") }
pb <- as.POSIXlt(s$patients$birth_date)
w("person", s$patients[, .(person_id = id, gender_concept_id = ifelse(sex == "F", 8532, 8507), year_of_birth = pb$year + 1900L, month_of_birth = pb$mon + 1L, day_of_birth = pb$mday, race_concept_id = 8527 + id %% 3)])
w("drug_exposure", s$rx[, .(person_id = id, drug_concept_id = cid[match(class, cls)], drug_exposure_start_date = date)])
w("condition_occurrence", s$dx[, .(person_id = id, condition_concept_id = 0, condition_source_concept_id = 45000000 + match(code, cd), condition_start_date = date)])
w("concept", rbind(data.table(concept_id = 45000000 + seq_along(cd), concept_name = paste("名称", cd), concept_code = cd, vocabulary_id = "ICD10CM"),
  data.table(concept_id = c(1, 2), concept_name = c("別の語彙", "重複"), concept_code = cd[1:2], vocabulary_id = c("ICD9CM", "ICD10CM"))))
en <- s$encounters[, .(date = min(date), end_date = max(date)), by = id]
w("observation_period", en[, .(person_id = id, observation_period_start_date = date, observation_period_end_date = end_date)])
w("death", s$patients[!is.na(death_date), .(person_id = id, death_date)])
DBI::dbDisconnect(con, shutdown = TRUE)

comp <- c("DPP4i", "GLP1RA", "SU", "TZD")
writeLines(c('study <- list(cohort = list(treated = "SGLT2i", comparator = c("DPP4i", "GLP1RA", "SU", "TZD"), study_start = "2016-01-01", study_end = "2023-06-30", code_system = "icd10cm"),',
  '  omop = list(schema = "omop", descendants = FALSE, code = "source"), min_events = 15, exclude = "^[STV-Z]", baseline = c("age", "sex", "race"), lag = 0, max_followup = Inf, drop_nco_group = character(), seed = 3, n_seeds = 2)',
  'designs <- list(base = list(), lag = list(lag = 30, max_followup = 900, baseline = c("age", "sex", "race", "index_year")), su = list(baseline = c("age", "sex", "race", "index_year_group"), cohort = list(comparator = "SU", exclude_dx = NULL)), nco = list(drop_nco_group = "g1", exclude = NULL))'), "config/study.R")
fwrite(data.table(class = c(cls, "Unused"), concept_id = c(sprintf("%.0f", cid), "99")), "config/drug_classes.csv")
cov <- rbind(data.table(kind = "dx", name = names(s$covariate_dx), value = s$covariate_dx), data.table(kind = "rx", name = names(s$covariate_rx), value = s$covariate_rx)); fwrite(cov, "config/covariates.csv")
nco <- s$truth[nco == TRUE, .(code, name = "x", group = rep(c("g1", "g2"), length.out = .N), reason = "simulated")]; fwrite(copy(nco)[, code := gsub(".", "", code, fixed = TRUE)], "config/nco.csv")   # 小数点なしで書く
writeLines(c("scenario,main,design,ps_model,trim,caliper,tau2", "主解析,TRUE,base,shared,truncate,0.1,0.25", "lag,FALSE,lag,shared,none,0.1,1", "su,FALSE,su,refit,truncate,0.2,0.25", "nco,FALSE,nco,shared,drop,0.2,0.25"), "config/scenarios.csv")

# ---- 直接の呼び出しと一致
invisible(make())
pt <- copy(s$patients)[, race := as.character(8527 + id %% 3)]
direct <- function(comparator = comp, lag = 0, max = Inf, year = FALSE, nc = nco$code, drop = NULL, group = FALSE, coh = list(), exclude = "^[STV-Z]", ...) {
  co <- suppressWarnings(do.call(hitds3::build_cohort, c(list(pt, s$rx, s$dx, en, comparator = comparator, covariate_dx = s$covariate_dx, covariate_rx = s$covariate_rx), coh)))
  co[, index_year := data.table::year(as.Date(index, origin = "1970-01-01"))]; b <- sort(co$index_year)[ceiling(1:4 / 5 * nrow(co))]; co[, index_year_group := letters[1L + findInterval(index_year, unique(b), left.open = TRUE)]]
  co <- hitds3::limit_followup(co, lag, max); dx <- s$dx[!code %in% drop]
  suppressWarnings(hitds3::hitds3(co, hitds3::build_outcomes(dx, co, 15, exclude = exclude, always = nc), c("age", "sex", "race", if (year) "index_year", if (group) "index_year_group", cov$name), nc, seed = 3, n_seeds = 2, threads = 2, ...))
}
D <- list(主解析 = direct(caliper = .1), lag = direct(lag = 30, max = 900, year = TRUE, trim = "none", caliper = .1, tau2 = 1), su = direct("SU", coh = list(exclude_dx = NULL), group = TRUE, ps_model = "refit"), nco = direct(nc = nco[group == "g2", code], drop = nco[group == "g1", code], exclude = character(), trim = "drop"))
E <- fread("output/estimates.csv", encoding = "UTF-8")
for (k in names(D)) {
  x <- as.data.frame(D[[k]]$estimates); y <- as.data.frame(E[scenario == k])[names(x)]; y <- y[match(x$code, y$code), ]
  ok(paste("推定値が直接の計算と一致:", k), all.equal(y, x, tolerance = 1e-8, check.attributes = FALSE))
}
ok("行の欠落も重複もない", nrow(E) == sum(vapply(D, function(d) nrow(d$estimates), 0L)) && !anyDuplicated(E[, .(scenario, code)]))
ok("名称がすべて付く", all(grepl("^(名称|別|重複)", E$concept_name)) && !any(E$concept_name == "別の語彙"))
S <- fread("output/signals.csv", encoding = "UTF-8")
want <- lapply(D, function(d) d$estimates[prioritized == TRUE & !code %in% nco$code, code])
ok("シグナル一覧", setequal(S$code, unlist(want)) && setequal(S[in_main == TRUE, code], want[[1]]) && length(want[[1]]) > 0 && identical(S[order(code), main_both_cal], D[[1]]$estimates[match(sort(S$code), code)][, both_calibrations %in% TRUE]) && all(S$n_prioritized == vapply(S$code, function(k) sum(vapply(want, function(v) k %in% v, NA)), 0L)))
h <- paste(readLines("report.html", encoding = "UTF-8", warn = FALSE), collapse = "\n"); body <- sub(".*<main", "<main", h)
ok("片群だけの転帰が報告書に出る", grepl("R57.9", body, fixed = TRUE) && D[[1]]$not_estimable[code == "R57.9", harm_q] < .1)
ok("主解析のシグナルが報告書に出る", all(vapply(want[[1]], function(k) grepl(k, body, fixed = TRUE), NA)))
m <- D[[1]]$estimates[match(S$code, code)]
ok("シグナル一覧の主解析のHR", isTRUE(all.equal(S[, .(main_hr, main_lcl, main_ucl)], m[, .(cal_hr, cal_lcl, cal_ucl)], check.attributes = FALSE, tolerance = 1e-8)))
co <- suppressWarnings(hitds3::build_cohort(pt, s$rx, s$dx, en, comparator = comp, covariate_dx = s$covariate_dx, covariate_rx = s$covariate_rx))
B <- fread("output/balance.csv"); b <- hitds3::covariate_balance(co, D[[1]]$ps, caliper = .1, seed = 3)
ok("バランスの表", isTRUE(all.equal(B, b, check.attributes = FALSE, tolerance = 1e-8)))
g <- plot_balance(b)$data; ok("バランスの図のラベル", identical(g$smd[g$set == "Matched (PSM)"], b$psm) && identical(g$smd[g$set == "Weighted (IPTW)"], b$iptw) && identical(g$smd[g$set == "Before"], b$crude))
A <- fread("output/arms.csv"); ok("群ごとの人数と人年", all(vapply(1:0, function(k) { z <- A[arm == c("comparator", "treated")[k + 1]]; z$n == sum(co$treat == k) && abs(z$person_years - sum(co$fu[co$treat == k]) / 365.25) < 1e-6 }, NA)))
g <- plot_overlap(list(fit = D[[1]]), list(cohort = co))$data; ok("重なりの図のラベル", all((g$arm == "Treated") == (co$treat == 1)))
ok("コホート作成時の警告も残る", any(grepl("Unused", fread("output/warnings.csv", encoding = "UTF-8")$warning)) && grepl("Unused", body))
cells <- function(first) { x <- regmatches(body, gregexpr("(?s)<tr[^>]*>.*?</tr>", body, perl = TRUE))[[1]]; x <- lapply(x, function(z) trimws(gsub("<[^>]+>|\n", "", regmatches(z, gregexpr("(?s)<td[^>]*>.*?</td>", z, perl = TRUE))[[1]]))); x[vapply(x, function(z) length(z) > 1 && z[1] == first, NA)] }
k <- want[[1]][1]; q <- D[[1]]$estimates[code == k]; f3 <- function(b, s) sprintf("%.2f\u00a0(%.2f\u2013%.2f)", exp(b), exp(b - 1.96 * s), exp(b + 1.96 * s)); v <- Filter(function(z) length(z) > 12, cells(k))[[1]]
v <- gsub("&nbsp;", "\u00a0", v)
ok("報告書のシグナルの行", if (identical(v[c(3, 4, 5, 7, 8, 9, 10)], c(if (q$both_calibrations) "一致" else "優先", as.character(q$psm_pairs), sprintf("%d / %.0f", as.integer(q$psm_ev1), q$psm_pt1 / 365.25), f3(q$psm_beta, q$psm_se), f3(q$iptw_beta, q$iptw_se),
  sprintf("%.2f\u00a0(%.2f\u2013%.2f)", q$cal_hr, q$cal_lcl, q$cal_ucl), sprintf("%.2f\u00a0(%.2f\u2013%.2f)", q$calraw_hr, q$calraw_lcl, q$calraw_ucl)))) TRUE else v)
for (k in names(D)) { v <- cells(k); v <- v[lengths(v) == 13][[1]]; d <- D[[k]]; ok(paste("報告書のシナリオの行:", k), if (identical(as.integer(v[7:13]), as.integer(c(d$stages[c("enough_events", "psm_estimable", "both", "prioritized", "both_calibrations")], sum(d$estimates$psm_smd >= .1, na.rm = TRUE), sum(d$estimates$iptw_smd >= .1, na.rm = TRUE))))) TRUE else v) }
z <- tar_network(targets_only = TRUE)$edges; ok("hitds3の版に依存する", all(c("data_sets", "fits", "balance") %in% z$to[z$from == "version"]))
ok("外した陰性対照は、その設計の転帰に出ない", !any(nco[group == "g1", code] %in% E[scenario == "nco", code]) && !any(E[code %in% nco$code, !is_nco]))
ok("陰性対照の理由が報告書に付く", lengths(regmatches(body, gregexpr("simulated", body))) >= 39 && !grepl("動作確認用", body))
ok("Git管理外の警告が出る", grepl("Gitで管理されていません", body))
ok("2回目は計算し直さない", !any(grepl("^(fits|data_sets|cohort|report)", make())))

# ---- 変えた部分だけが更新される
t <- edit("config/scenarios.csv", "lag,FALSE,lag,shared,none,0.1,1", "lag,FALSE,lag,shared,none,0.1,2"); r <- make(); restore("config/scenarios.csv", t)
ok("1シナリオの変更で、データは作り直さず1つだけ解析", !any(grepl("^data_sets_", r)) && sum(grepl("^fits_", r)) == 1)
invisible(make()); t <- edit("config/study.R", 'comparator = "SU"', 'comparator = "TZD"'); r <- make(); restore("config/study.R", t)
ok("1設計の変更で、その設計だけ更新", sum(grepl("^data_sets_", r)) == 1 && sum(grepl("^fits_", r)) == 1)
invisible(make()); Sys.setenv(HITDS3_THREADS = "1"); ok("スレッド数では再計算しない", !any(grepl("^fits", make())))

invisible(make()); con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), "data/cdm.duckdb")
DBI::dbExecute(con, sprintf("DELETE FROM omop.person WHERE person_id = %.0f", co$id[1])); DBI::dbDisconnect(con, shutdown = TRUE)
invisible(make()); ok("データベースの変更で計算し直す", fread("output/arms.csv")[, sum(n)] == nrow(co) - 1)

# ---- シグナルがなくなれば、古い表は残らない
t <- edit("config/scenarios.csv", "主解析,TRUE,base,shared,truncate,0.1,0.25", "主解析,TRUE,base,shared,truncate,0.1,0.00001"); u <- readLines("config/scenarios.csv", encoding = "UTF-8"); restore("config/scenarios.csv", u[1:2]); invisible(make())
z <- fread("output/signals.csv"); ok("空のシグナル表は見出しだけ", nrow(z) == 0 && "main_hr" %in% names(z)); restore("config/scenarios.csv", t)

# ---- 設定の間違いは止まる
bad_study <- function(from, to, pattern) { t <- edit("config/study.R", from, to); fails(paste("study.R:", to), read_designs("config/study.R"), pattern); restore("config/study.R", t) }
bad_study("min_events =", "min_event =", "知らない項目"); bad_study("baseline = c(\"age\", \"sex\", \"race\"), lag = 0", "basline = c(\"age\"), lag = 0", "知らない項目")
bad_study("treated =", "treat =", "知らない項目"); bad_study("list(lag = 30", "list(lagg = 30", "知らない項目"); bad_study("n_seeds = 2", "n_seeds = -1", "n_seeds"); bad_study("lag = 0,", "", "項目がありません")
bad_study("designs <-", "design <-", "designs")
csv <- function(what, lines, read, pattern) { f <- tempfile(fileext = ".csv"); writeLines(lines, f, useBytes = TRUE); fails(what, read(f), pattern) }
K <- read_classes("config/drug_classes.csv"); G <- read_designs("config/study.R"); H <- "scenario,main,design,ps_model,trim,caliper,tau2"
csv("scenarios: 使われない列", c(paste0(H, ",seed"), "a,TRUE,base,shared,none,1,1,5"), function(f) read_scenarios(f, G), "使われない列")
csv("scenarios: trimの誤字", c(H, "a,TRUE,base,shared,trunc,1,1"), function(f) read_scenarios(f, G), "trim"); csv("scenarios: 知らないdesign", c(H, "a,TRUE,bas,shared,none,1,1"), function(f) read_scenarios(f, G), "design")
csv("scenarios: mainが2つ", c(H, "a,TRUE,base,shared,none,1,1", "b,TRUE,base,shared,none,1,1"), function(f) read_scenarios(f, G), "main"); csv("scenarios: 空欄", c(H, "a,TRUE,base,shared,none,1,"), function(f) read_scenarios(f, G), "空欄")
csv("covariates: kindの誤字", c("kind,name,value", "DX,a,^I1"), function(f) read_covariates(f, K), "kind"); csv("covariates: 知らない薬効群", c("kind,name,value", "rx,a,Foo"), function(f) read_covariates(f, K), "薬効群")
csv("classes: 指数表記", c("class,concept_id", "A,1e5"), read_classes, "数字"); csv("nco: 重複", c("code,name,reason", "I10,a,b", "I10,a,b"), function(f) read_nco(f, "none"), "重複")
f <- tempfile(); writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)), charToRaw(enc2utf8("code,name,reason\r\nI10,あ,x\r\n\r\n,,\r\nE03.9,\"い,う\",y\r\n"))), f)
ok("BOM、空行、CRLF、引用符のあるCSVを最後まで読む", identical(read_nco(f, "none")$code, c("I10", "E03.9")) && read_nco(f, "none")$name[2] == "い,う")

csv("nco: 4桁にそろえると重複", c("code,name,reason", "I10.12,a,b", "I1019,a,b"), function(f) read_nco(f, "icd10cm"), "重複")
csv("covariates: 予約名", c("kind,name,value", "dx,index_year,^I1"), function(f) read_covariates(f, K), "使えません")
f <- tempfile(fileext = ".csv"); writeBin(c(charToRaw("code,name,reason\nI10,"), as.raw(c(0x8d, 0x82)), charToRaw(",x\nI11,a,b\n")), f); fails("Shift_JISは止まる", read_nco(f, "none"), "UTF-8")
v <- function(d, k = K) check_design_classes(d, k); g1 <- G["base"]
g1$base$cohort$comparator <- "DPP4"; fails("対照群の誤字", v(g1), "薬効群です: DPP4"); g1 <- G["base"]
g1$base$cohort$exclude_dx_rx <- list(t1d = c(dx = "^E10", rx = "Insuline")); fails("除外規則の薬効群の誤字", v(g1), "Insuline")
fails("除外規則の既定の薬効群がない", v(G["base"], K[K$class != "Insulin", ]), "Insulin")
fails("両群に入っているconcept", v(G["base"], rbind(K, data.frame(class = "SU", concept_id = K$concept_id[K$class == "SGLT2i"]))), "両方に")
bad_study('exclude = NULL', 'exclude = ""', "正規表現"); bad_study('exclude = NULL', 'exclude = "[A"', "正規表現"); bad_study('exclude = NULL', 'exclude = "^E11|"', "正規表現")
bad_study('drop_nco_group = "g1", exclude = NULL', 'cohort = list(code_system = "none")', "code_system")
fails("エラーに場所と警告が付く", with_warnings({ warning("w1"); stop("e1") }, "シナリオ x"), "シナリオ x: e1\nその前の警告: w1")
ok("開始年の区分", identical(year_groups(c(2016, 2016, 2016, 2016, 2016)), rep("2016", 5)) && identical(year_groups(rep(2016:2018, each = 4)), rep(c("2016", "2017", "2018"), each = 4)) && identical(year_groups(rep(2016:2020, 3)), as.character(rep(2016:2020, 3))) && identical(year_groups(2011:2020), rep(c("2011-2012", "2013-2014", "2015-2016", "2017-2018", "2019-2020"), each = 2)))

csv("閉じていない引用符", c("code,name,reason", 'I10,"a,b', "I11,a,b"), function(f) read_nco(f, "none"), "正しく読めません")

ok("NULLの指定は「なし」として残る", "exclude_dx" %in% names(G$su$cohort) && is.null(G$su$cohort$exclude_dx) && identical(G$base$cohort$exclude_dx, c(gdm = "^O24", esrd = "^N18\\.6")) && G$base$cohort$covariate_days == 365)
z <- data.table(scenario = c("m", "a", "b"), main = c(TRUE, FALSE, FALSE), code = "X", concept_name = "x", prioritized = c(TRUE, TRUE, FALSE), balanced = c(TRUE, FALSE, TRUE), both_calibrations = c(FALSE, TRUE, FALSE), cal_hr = 2:4, cal_lcl = 1, cal_ucl = 9)
z <- compare_signals(z); ok("優先された数と、うちバランスがとれた数", z$n_prioritized == 2 && z$n_balanced == 1 && z$n_both_cal == 1 && !z$main_both_cal && z$n_scenarios == 3 && z$main_hr == 2 && z$hr_max == 4)

f <- tempfile(fileext = ".csv"); cat("class,concept_id\nA,1\nB,2", file = f); ok("最後の改行がないCSV", nrow(read_classes(f)) == 2)
f <- tempfile(fileext = ".R"); writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)), charToRaw(gsub("\n", "\r\n", paste(readLines("config/study.R"), collapse = "\n")))), f); ok("BOMとCRLFのあるstudy.R", identical(read_designs(f), G))
csv("見出しだけのnco.csv", "code,name,reason", function(f) if (nrow(read_nco(f, "none")) == 0) stop("0行"), "0行")
bad_study('code = "source"', 'code = "concept"', "source")
ok("設計のexclude = NULLが効き、報告書にも出る", "T78.2" %in% D$nco$estimates$code && !"T78.2" %in% D[[1]]$estimates$code && any(vapply(cells("nco"), function(v) length(v) == 2 && grepl("exclude = なし", v[2]) && grepl("drop_nco_group = g1", v[2]), NA)))
ok("主解析で調べていない転帰は、推定不能と書かない", "T78.2" %in% S$code && any(vapply(cells("T78.2"), function(v) "主解析では調べていない" %in% v, NA)))
ok("正規表現の記号が消えない", !grepl("class=\"footnote-ref\"", body, fixed = TRUE) && sum(lengths(regmatches(body, gregexpr("exclude_dx = なし", body, fixed = TRUE)))) == 1); ok("開始年が未調整であることを書く", grepl("開始年は、主解析の傾向スコアに入れていません", body))
ok("年の8割以上が最後の年でも分ける", identical(year_groups(c(2015, rep(2016, 9))), c("2015", rep("2016", 9))))
ok("除外するコードと設計の違いが報告書に出る", grepl("アナフィラキシー", body) && grepl("^[STV-Z]", body, fixed = TRUE) && grepl("exclude_dx = なし", body))
z <- c("PSM: largest SMD 0.10 or more in 3 of 9 outcome(s), 1 of them more than small risk sets explain by chance", "unknown"); ok("警告の日本語", identical(ja(z), c("PSM: 9転帰のうち3件で、最大の標準化差が0.10以上です。そのうち1件は、人数の少なさによる偶然では説明しにくい大きさです（多くの転帰を調べれば、偶然でも少数は出ます）", "unknown")))
z <- unique(fread("output/warnings.csv", encoding = "UTF-8")$warning); ok("実際に出た警告はすべて日本語になる", if (length(m <- z[ja(z) == z])) m else TRUE)

# ---- Gitの状態
if (nzchar(Sys.which("git"))) {
  g <- function(...) system2("git", c("-c", "user.name=t", "-c", "user.email=t@example.com", ...), stdout = FALSE, stderr = FALSE)
  fs <- c("config/study.R", "config/nco.csv"); g("init", "-q", "."); writeLines("config/nco.csv", ".gitignore"); g("add", ".gitignore", "config/study.R"); g("commit", "-q", "-m", "a")
  ok("無視指定された設定は未コミット扱い", identical(git_state(fs)$uncommitted, "config/nco.csv")); g("add", "-f", "config/nco.csv"); ok("ステージだけでは未コミット", identical(git_state(fs)$uncommitted, "config/nco.csv"))
  g("commit", "-q", "-m", "b"); ok("コミット済み", length(git_state(fs)$uncommitted) == 0 && nchar(git_state(fs)$commit) == 40)
  t <- edit("config/study.R", "seed = 3", "seed = 4"); ok("変更後は未コミット", identical(git_state(fs)$uncommitted, "config/study.R"))
}
cat("\nすべて成功:", n_ok, "件\n")
