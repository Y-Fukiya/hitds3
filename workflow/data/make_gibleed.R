# GiBleed（OHDSI Eunomia、合成データ）のCSVから data/cdm.duckdb を作る
dir <- commandArgs(TRUE)[1]; out <- file.path("data", "cdm.duckdb")
if (is.na(dir) || !dir.exists(dir)) stop("CSVのフォルダを指定してください")
if (file.exists(out)) stop(out, " がすでにあります。作り直すときは先に削除してください")
tabs <- c("PERSON", "DRUG_EXPOSURE", "CONDITION_OCCURRENCE", "OBSERVATION_PERIOD", "CONCEPT")
if (length(m <- tabs[!file.exists(file.path(dir, paste0(tabs, ".csv")))])) stop("CSVがありません: ", paste(m, collapse = ", "))
tmp <- paste0(out, ".tmp"); unlink(tmp)                          # 途中で失敗しても、不完全なファイルを残さない
con <- DBI::dbConnect(duckdb::duckdb(), tmp)
for (t in tabs)
  DBI::dbExecute(con, sprintf("CREATE TABLE %s AS SELECT * FROM read_csv('%s')", tolower(t), file.path(dir, paste0(t, ".csv"))))
DBI::dbDisconnect(con, shutdown = TRUE)
invisible(file.rename(tmp, out))
