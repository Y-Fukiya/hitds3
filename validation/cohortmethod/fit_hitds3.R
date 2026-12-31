# Rscript fit_hitds3.R <cdm.duckdb> <out.csv> <known|all>   covariates: the 10 true risk factors, or all 160 conditions
suppressMessages({library(data.table); library(hitds3)}); a <- commandArgs(TRUE); con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), a[1], read_only = TRUE); nc <- as.character(900011:900050)
t0 <- proc.time()[[3]]; db <- suppressWarnings(omop_db(con, list(A = 1001, B = 2001)))
X <- setNames(sprintf("^9%05d$", 1:160), paste0("c", 1:160))
co <- suppressWarnings(build_cohort(db, treated = "A", comparator = "B", study_start = "2005-01-01", study_end = "2019-12-31", covariate_days = Inf, code_system = "none", include_dx = NULL, exclude_dx = NULL, exclude_dx_rx = NULL, covariate_dx = X))
ou <- build_outcomes(db, co, 10, always = nc)
r <- suppressWarnings(hitds3(co, ou, c("age", "sex", paste0("c", if (a[3] == "all") 1:160 else 1:10)), nc, n_seeds = 0, threads = 2)); t1 <- proc.time()[[3]] - t0
e <- r$estimates; e[, `:=`(sec = t1, om = r$null$omega, omraw = r$null_raw$omega)]; fwrite(e, a[2])
