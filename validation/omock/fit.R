# Rscript fit.R <cdm.duckdb> <replicate> <out.csv>
suppressMessages({library(data.table); library(hitds3)})
a <- commandArgs(TRUE); con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), a[1], read_only = TRUE); nc <- as.character(900011:900050)
db <- omop_db(con, list(DrugA = 1000, DrugB = 2000, DrugC = 3000, CoX = 4000, CoY = 5000))
co <- suppressWarnings(build_cohort(db, treated = "DrugA", comparator = c("DrugB", "DrugC"), study_start = "1970-01-01", study_end = "2020-01-01", covariate_days = Inf, code_system = "none", include_dx = NULL, exclude_dx = NULL, exclude_dx_rx = NULL,
  covariate_dx = setNames(sprintf("^9000%02d$", 1:10), paste0("c", 1:10)), covariate_rx = c(cox = "CoX", coy = "CoY")))
r <- suppressWarnings(hitds3(co, build_outcomes(db, co, 10, always = nc), c("age", "sex", paste0("c", 1:10), "cox", "coy"), nc, n_seeds = 0, threads = 1))
e <- r$estimates; e[, `:=`(rep = a[2], om = r$null$omega, n1 = sum(co$treat), n0 = sum(1 - co$treat))]; fwrite(e, a[3]); DBI::dbDisconnect(con, shutdown = TRUE)
