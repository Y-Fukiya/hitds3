# 設定の読み込みと検査。黙って読み飛ばさず、おかしければ止める。

# UTF-8以外で保存されたファイルは、途中で切れて読まれることがあるので止める。BOMと改行の違いは吸収する
read_utf8 <- function(file) {
  x <- readBin(file, "raw", file.size(file))
  if (any(x == as.raw(0)) || !validUTF8(rawToChar(x))) stop(basename(file), ": 文字コードがUTF-8ではありません。UTF-8で保存し直してください", call. = FALSE)
  if (length(x) >= 3L && identical(x[1:3], as.raw(c(0xef, 0xbb, 0xbf)))) x <- x[-(1:3)]
  x <- gsub("\r\n?", "\n", rawToChar(x), useBytes = TRUE)
  x <- paste0(sub("\n+$", "", x, useBytes = TRUE), "\n"); Encoding(x) <- "UTF-8"
  if (x == "\n") stop(basename(file), ": 中身がありません", call. = FALSE)
  x
}

read_table <- function(file, required, optional = character()) {
  txt <- read_utf8(file)
  fail <- function(e) stop(basename(file), ": 正しく読めません: ", conditionMessage(e), call. = FALSE)
  d <- tryCatch(utils::read.csv(text = txt, encoding = "UTF-8", colClasses = "character", strip.white = TRUE, na.strings = character(),
    check.names = FALSE, blank.lines.skip = TRUE, fill = FALSE, comment.char = ""), warning = fail, error = fail)
  bad <- function(...) stop(basename(file), ": ", ..., call. = FALSE)
  if (length(m <- setdiff(required, names(d)))) bad("列がありません: ", paste(m, collapse = ", "))
  if (length(m <- setdiff(names(d), c(required, optional)))) bad("使われない列があります: ", paste(m, collapse = ", "))
  d <- d[rowSums(d != "") > 0, , drop = FALSE]                    # 表計算ソフトが残す空行（,,,）
  empty <- vapply(d[required], function(x) any(x == ""), NA)
  if (any(empty)) bad("空欄があります: ", paste(required[empty], collapse = ", "))
  rownames(d) <- NULL
  d
}

only <- function(x, allowed, what) {
  if (!is.list(x) || (length(x) && (is.null(names(x)) || any(names(x) == "") || anyDuplicated(names(x)))))
    stop(what, " は、重複のない名前付きのlistにしてください", call. = FALSE)
  if (length(m <- setdiff(names(x), allowed)))
    stop(what, " に知らない項目があります: ", paste(m, collapse = ", "), "\n使える項目: ", paste(allowed, collapse = ", "), call. = FALSE)
}

study_fields <- c("cohort", "omop", "min_events", "exclude", "baseline", "lag", "max_followup", "drop_nco_group", "seed", "n_seeds")
cohort_fields <- function() setdiff(names(formals(hitds3::build_cohort)),
                                    c("patients", "rx", "dx", "encounters", "covariate_dx", "covariate_rx"))
omop_fields <- function() setdiff(names(formals(hitds3::omop_db)), c("con", "drug_classes"))

check_values <- function(s, what) {
  one <- function(v, ok, msg) if (length(s[[v]]) != 1L || !is.numeric(s[[v]]) || is.na(s[[v]]) || !ok(s[[v]])) stop(what, "$", v, " は", msg, "にしてください", call. = FALSE)
  whole <- function(x) x == round(x)
  one("min_events", function(x) x >= 1 && whole(x), "1以上の整数")
  one("lag", function(x) x >= 0 && whole(x), "0以上の整数")
  one("max_followup", function(x) x >= 1, "1以上の数")
  one("seed", whole, "整数"); one("n_seeds", function(x) x >= 0 && whole(x), "0以上の整数")
  if (!is.character(s$baseline) || !length(s$baseline) || anyNA(s$baseline)) stop(what, "$baseline は列名の文字列にしてください", call. = FALSE)
  if (!is.null(s$exclude) && (!is.character(s$exclude) || length(s$exclude) > 1L || anyNA(s$exclude))) stop(what, "$exclude は1つの正規表現か character() にしてください", call. = FALSE)
  if (length(s$exclude) && !isFALSE(try(suppressWarnings(grepl(s$exclude, "")), silent = TRUE)))
    stop(what, "$exclude は、正しくない正規表現か、すべてのコードに当たる正規表現です。除外しないときは character() にしてください", call. = FALSE)
  if (!is.character(s$drop_nco_group)) stop(what, "$drop_nco_group は文字列にしてください", call. = FALSE)
}

# 基本の設計に、各designの変更を重ねる。戻り値はdesignごとのlist
read_designs <- function(file) {
  e <- new.env(parent = globalenv()); eval(parse(text = read_utf8(file), encoding = "UTF-8", keep.source = FALSE), e)
  extra <- setdiff(ls(e), c("study", "designs"))
  if (!all(c("study", "designs") %in% ls(e))) stop("study.R には study と designs が必要です", call. = FALSE)
  if (length(extra)) stop("study.R に知らない変数があります: ", paste(extra, collapse = ", "), call. = FALSE)
  s <- e$study
  only(s, study_fields, "study")
  if (length(m <- setdiff(study_fields, names(s)))) stop("study に項目がありません: ", paste(m, collapse = ", "), call. = FALSE)
  only(s$cohort, cohort_fields(), "study$cohort"); only(s$omop, omop_fields(), "study$omop")
  for (v in c("treated", "comparator", "study_start", "study_end", "code_system"))
    if (is.null(s$cohort[[v]])) stop("study$cohort$", v, " を指定してください", call. = FALSE)
  only(e$designs, names(e$designs), "designs")
  out <- lapply(names(e$designs), function(k) {
    d <- e$designs[[k]]; what <- paste0("designs$", k)
    only(d, setdiff(study_fields, "omop"), what)
    if (!is.null(d$cohort)) only(d$cohort, cohort_fields(), paste0(what, "$cohort"))
    r <- s
    for (v in setdiff(names(d), "cohort")) r[v] <- d[v]                # NULLでも項目を消さない
    for (v in c("exclude", "drop_nco_group")) if (is.null(r[[v]])) r[[v]] <- character()
    for (v in names(d$cohort)) r$cohort[v] <- d$cohort[v]          # NULLも「なし」として残す
    # 省略した項目は、hitds3の既定値を書き込んでおく（報告書で、設計どうしの違いとして正しく示すため）
    f <- formals(hitds3::build_cohort)
    for (v in c("washout", setdiff(cohort_fields(), "washout"))) if (!v %in% names(r$cohort)) r$cohort[v] <- list(eval(f[[v]], r$cohort, asNamespace("hitds3")))
    r$design <- k
    check_values(r, what)
    r
  })
  names(out) <- names(e$designs)
  if (identical(s$cohort$code_system, "icd10cm") && !identical(s$omop$code, "source"))
    stop("code_system = \"icd10cm\" のときは、omop の code を \"source\" にしてください（concept_id はICD-10-CMではありません）", call. = FALSE)
  if (length(unique(lapply(out, function(d) d$cohort$code_system))) > 1L) stop("designs で code_system は変えられません（nco.csv のコードと合わなくなります）", call. = FALSE)
  out
}

read_classes <- function(file) {
  d <- read_table(file, c("class", "concept_id"), "note")
  if (any(!grepl("^[0-9]+$", d$concept_id))) stop("drug_classes.csv: concept_id は数字だけにしてください", call. = FALSE)
  d$concept_id <- sub("^0+(?=.)", "", d$concept_id, perl = TRUE)
  unique(d[c("class", "concept_id")])
}

read_covariates <- function(file, classes) {
  d <- read_table(file, c("kind", "name", "value"), "note")
  if (length(m <- setdiff(d$kind, c("dx", "rx")))) stop("covariates.csv: kind は dx か rx です: ", paste(m, collapse = ", "), call. = FALSE)
  if (anyDuplicated(d$name)) stop("covariates.csv: name が重複しています", call. = FALSE)
  if (length(m <- intersect(d$name, c("index_year", "index_year_group", "index_year_cat", "race")))) stop("covariates.csv: この name は使えません: ", paste(m, collapse = ", "), call. = FALSE)
  if (length(m <- setdiff(d$value[d$kind == "rx"], classes$class)))
    stop("covariates.csv: drug_classes.csv にない薬効群です: ", paste(m, collapse = ", "), call. = FALSE)
  d[c("kind", "name", "value")]
}

# コードは、hitds3が転帰に使う形（ICD-10-CMなら小数点つき4桁まで）にそろえる
read_nco <- function(file, code_system) {
  d <- read_table(file, c("code", "name", "reason"), "group")
  if (code_system == "icd10cm") d$code <- hitds3::normalize_icd10(d$code)
  if (anyDuplicated(d$code)) stop("nco.csv: code が重複しています（ICD-10-CMは4桁にそろえて比べます）", call. = FALSE)
  if (is.null(d$group)) d$group <- rep("", nrow(d))
  d
}

read_scenarios <- function(file, designs) {
  d <- read_table(file, c("scenario", "main", "design", "ps_model", "trim", "caliper", "tau2"), "note")
  stop2 <- function(...) stop("scenarios.csv: ", ..., call. = FALSE)
  if (anyDuplicated(d$scenario)) stop2("scenario が重複しています")
  if (!all(d$main %in% c("TRUE", "FALSE")) || sum(d$main == "TRUE") != 1L) stop2("main は、ちょうど1行をTRUE、ほかをFALSEにしてください")
  if (length(m <- setdiff(d$design, names(designs)))) stop2("study.R の designs にない design です: ", paste(m, collapse = ", "))
  if (!all(d$ps_model %in% c("shared", "refit"))) stop2("ps_model は shared か refit です")
  if (!all(d$trim %in% c("truncate", "drop", "none"))) stop2("trim は truncate、drop、none のどれかです")
  for (v in c("caliper", "tau2")) {
    x <- suppressWarnings(as.numeric(d[[v]]))
    if (anyNA(x) || any(x <= 0) || (v == "tau2" && any(is.infinite(x)))) stop2(v, " は正の数にしてください")
    d[[v]] <- x
  }
  d$main <- d$main == "TRUE"
  d[c("scenario", "main", "design", "ps_model", "trim", "caliper", "tau2")]
}

# 設計で使う薬効群が drug_classes.csv にあり、治療群と対照群で重ならないこと
check_design_classes <- function(designs, classes) {
  for (d in designs) {
    co <- d$cohort; what <- paste0("designs$", d$design)
    if (length(m <- setdiff(c(co$treated, co$comparator, unlist(lapply(co$exclude_dx_rx, `[[`, "rx"))), classes$class)))
      stop(what, ": drug_classes.csv にない薬効群です: ", paste(m, collapse = ", "), call. = FALSE)
    both <- intersect(classes$concept_id[classes$class %in% co$treated], classes$concept_id[classes$class %in% co$comparator])
    if (length(both)) stop(what, ": 治療群と対照群の両方に入っている concept_id があります: ", paste(both, collapse = ", "), call. = FALSE)
  }
  designs
}
