skip_if_not_installed("duckdb")
library(data.table)
con <- DBI::dbConnect(duckdb::duckdb())
withr_off <- function(e) suppressWarnings(e)
put <- function(...) { l <- list(...); for (k in names(l)) DBI::dbWriteTable(con, k, as.data.frame(l[[k]]), overwrite = TRUE) }
put(patients = s$patients, rx = s$rx, dx = s$dx, encounters = s$encounters)
db <- ehr_db(con, "patients", "rx", "dx", "encounters")

# Compare after putting both in the same patient order; ids from a database are text
same_cohort <- function(a, b) {
  a <- copy(a); b <- copy(b); a[, id := as.character(id)]; b[, id := as.character(id)]
  expect_equal(attr(a, "attrition"), attr(b, "attrition"))
  expect_equal(as.data.frame(a[order(id)]), as.data.frame(b[order(id)])[names(a)], ignore_attr = TRUE)
}
same_outcomes <- function(a, b) {
  expect_equal(a$code, b$code); expect_equal(a$n_screened, b$n_screened)
  long <- function(o, p, i, v) data.table(j = rep(seq_along(o$code), diff(o[[p]])), id = as.character(o$id)[o[[i]] + 1L], v = v)[order(j, id)]
  expect_equal(long(a, "ev_ptr", "ev_id", a$ev_time), long(b, "ev_ptr", "ev_id", b$ev_time))
  expect_equal(long(a, "pv_ptr", "pv_id", 0), long(b, "pv_ptr", "pv_id", 0))
}

test_that("DuckDB gives the same cohort, outcomes and estimates as tables in memory", {
  d <- build_cohort(db, covariate_dx = s$covariate_dx, covariate_rx = s$covariate_rx)
  same_cohort(co, d)
  o1 <- build_outcomes(s$dx, co, 5); o2 <- build_outcomes(db, d, 5)
  same_outcomes(o1, o2)
  expect_equal(scr(co, o1, ps, extra_seeds = 2:3), scr(d, o2, fit_ps(d, covs), extra_seeds = 2:3), tolerance = 1e-7)
  expect_length(grep("^hitds3_", DBI::dbListTables(con)), 0)             # nothing left behind
})

test_that("random messy data: both ways agree under every rule", {
  for (i in 1:60) {
    set.seed(i); n <- 40; day <- function(k, a = -900, b = 900) as.Date("2018-01-01") + sample(a:b, k, TRUE); id <- function(k) sample(n, k, TRUE)
    pt <- data.table(id = 1:n, birth_date = as.Date("1998-01-01") + sample(-20000:1500, n, TRUE), sex = sample(c("F", "M"), n, TRUE), death_date = as.Date(ifelse(runif(n) < .2, day(n, 0), NA), origin = "1970-01-01"), race = sample(letters[1:3], n, TRUE))
    rx <- data.table(id = id(90), date = day(90), class = sample(c("SGLT2i", "SU", "DPP4i", "Insulin", "Statin"), 90, TRUE, c(3, 3, 2, 1, 2)))
    dx <- data.table(id = id(900), date = day(900), code = sample(c("E11.9", "E119", "e11.65", "E10.9", "O24.4", "N18.6", "I50.9", "K101", "K10.12", "S00.1", "Z00", "", "8 x", "E878.1", "U07.1", "I10", NA), 900, TRUE, c(9, 9, 9, .3, .3, .3, rep(3, 11))))
    dx <- rbind(dx, data.table(id = 1:n, date = as.Date("2014-01-01"), code = "E11.9")); dx[sample(.N, 5), date := NA]; rx[sample(.N, 2), date := NA]
    en <- rbind(data.table(id = id(150), date = day(150, -900, 1200)), data.table(id = 1:n, date = as.Date("2015-01-01")), data.table(id = 3, date = as.Date(NA)))
    put(patients = pt, rx = rx, dx = dx, encounters = en); b <- ehr_db(con, "patients", "rx", "dx", "encounters")
    a <- list(washout = sample(c(100L, 365L), 1), min_age = sample(c(18, 40), 1), covariate_dx = c(hf = "^I50", ht = "^I10$"), covariate_rx = c(st = "Statin"),
              covariate_index_day = i %% 2 == 0, covariate_days = sample(c(200, Inf), 1), comparator = c("SU", "DPP4i"))
    if (i %% 5 == 0) a["include_dx"] <- list(NULL)
    if (i %% 7 == 0) a$include_any_time <- TRUE
    x <- withr_off(do.call(build_cohort, c(list(pt, rx, dx, en), a))); y <- withr_off(do.call(build_cohort, c(list(b), a)))
    same_cohort(x, y)
    if (nrow(x)) {
      f <- function(d, k) tryCatch(withr_off(build_outcomes(d, k, 1, sex_specific = if (all(c("F", "M") %in% k$sex)) list(F = "^K"))), error = conditionMessage)
      p <- f(dx, x); q <- f(b, y); if (is.character(p)) expect_equal(p, q) else same_outcomes(p, q)
    }
  }
})

test_that("Parquet files, text dates, SELECT statements and big ids work", {
  f <- tempfile(fileext = ".parquet"); on.exit(unlink(f))
  put(patients = s$patients, rx = s$rx, dx = s$dx, encounters = s$encounters)
  DBI::dbExecute(con, sprintf("COPY (SELECT id + 9000000000000000000 AS id, strftime(date, '%%Y-%%m-%%d') AS date, code FROM dx) TO '%s'", f))
  b <- ehr_db(con, "SELECT * REPLACE (id + 9000000000000000000 AS id) FROM patients", "SELECT id + 9000000000000000000 AS id, CAST(date AS TIMESTAMP) + INTERVAL 23 HOUR AS date, class FROM rx", f,
              "SELECT id + 9000000000000000000 AS id, date FROM encounters")
  d <- build_cohort(b); expect_equal(sort(as.numeric(substring(d$id, 2))), sort(as.numeric(co$id)))
  e <- copy(co)[, id := sprintf("9%018.0f", id)]
  same_outcomes(build_outcomes(copy(s$dx)[, id := sprintf("9%018.0f", id)], e, 5), build_outcomes(b, d, 5))
})

test_that("unsuitable input stops with a reason", {
  g <- function(dx) build_cohort(ehr_db(con, "patients", "rx", dx, "encounters"))
  expect_error(g("SELECT id, '31-12-2019' AS date, code FROM dx"), "YYYY-MM-DD")
  expect_error(g("SELECT id, CAST(date AS TIMESTAMPTZ) AS date, code FROM dx"), "time zone")
  expect_error(g("SELECT id + 0.5 AS id, date, code FROM dx"), "BIGINT")
  expect_error(ehr_db(con, "patients", "rx", "SELECT id, date FROM dx", "encounters"), "lacks")
  expect_error(build_cohort(db, s$rx), "come with")
  expect_warning(g("SELECT id, date, code, CASE WHEN code = 'I10' THEN 'ICD9CM' ELSE 'ICD10CM' END AS vocabulary FROM dx"), "vocabulary is not")
})

test_that("omop_db equals from_omop", {
  set.seed(1); n <- 300; D <- function(k, a, b) as.Date("2018-01-01") + sample(a:b, k, TRUE)
  pe <- data.frame(person_id = 1:n, gender_concept_id = sample(c(8507, 8532, 0), n, TRUE), year_of_birth = sample(1940:1990, n, TRUE), month_of_birth = sample(c(NA, 1:12), n, TRUE), day_of_birth = sample(c(NA, 1:28), n, TRUE), race_concept_id = 5)
  de <- data.frame(person_id = sample(n, 400, TRUE), drug_concept_id = sample(c(10, 11, 20, 21, 99), 400, TRUE), drug_exposure_start_date = D(400, 0, 300))
  cc <- data.frame(person_id = sample(n, 5000, TRUE), condition_concept_id = sample(c(0, 4000000, 1:30), 5000, TRUE), condition_source_concept_id = sample(c(0, 201:206), 5000, TRUE), condition_start_date = D(5000, -500, 900))
  cn <- data.frame(concept_id = 201:206, concept_code = c("E11.9", "K10.1", "I50.9", "250.0", "E878.1", "J20.9"), vocabulary_id = c(rep("ICD10CM", 3), "ICD9CM", "ICD9CM", "ICD10CM"))
  op <- data.frame(person_id = c(1:n, 1:20), observation_period_start_date = D(n + 20, -900, -300), observation_period_end_date = D(n + 20, 100, 900))
  vi <- data.frame(person_id = sample(n, 2000, TRUE), visit_start_date = D(2000, -900, 800)); vi$visit_end_date <- vi$visit_start_date + sample(c(NA, 0:60), 2000, TRUE)
  dd <- data.frame(person_id = c(1:30, 1:5), death_date = c(D(30, 100, 800), D(4, 100, 800), NA)); an <- data.frame(ancestor_concept_id = c(10, 20), descendant_concept_id = c(11, 21))
  put(person = pe, drug_exposure = de, condition_occurrence = cc, concept = cn, observation_period = op, visit_occurrence = vi, death = dd, concept_ancestor = an)
  k <- list(A = 10, B = 20)
  for (code in c("concept", "source")) for (fo in c("observation_period", "visits")) withr_off({
    x <- from_omop(pe, de, cc, k, if (fo == "visits") NULL else op, vi, dd, an, code, cn); y <- omop_db(con, k, follow_up = fo, code = code, schema = "main")
    a <- if (code == "concept") list(code_system = "none", include_dx = NULL, exclude_dx = c(x = "^7$"), exclude_dx_rx = NULL, covariate_dx = c(z = "^4000000$")) else list(covariate_dx = c(z = "^I50"))
    a <- c(a, list(treated = "A", comparator = "B")); p <- do.call(build_cohort, c(unname(x), a)); q <- do.call(build_cohort, c(list(y), a))
    expect_gt(nrow(p), 20); same_cohort(p, q); same_outcomes(build_outcomes(x$dx, p, 2), build_outcomes(y, q, 2))
  })
  DBI::dbExecute(con, "ALTER TABLE death RENAME TO death_x"); expect_warning(omop_db(con, k), "No DEATH"); DBI::dbExecute(con, "ALTER TABLE death_x RENAME TO death")
  expect_error(omop_db(con, list(1)), "distinct name"); expect_warning(omop_db(con, list(A = 10, C = 5)), "class C")
})

test_that("an all-NA death column, which R writes as BOOLEAN, means alive", {
  p <- copy(s$patients)[, death_date := NA]; put(patients2 = p, rx = s$rx, dx = s$dx, encounters = s$encounters)
  same_cohort(build_cohort(p, s$rx, s$dx, s$encounters), build_cohort(ehr_db(con, "patients2", "rx", "dx", "encounters")))
  put(patients2 = as.data.frame(p)[-4] |> transform(death_date = TRUE)); expect_error(build_cohort(ehr_db(con, "patients2", "rx", "dx", "encounters")), "BOOLEAN")
})

DBI::dbDisconnect(con, shutdown = TRUE)

test_that("other vocabularies are left out of outcomes, and a drug in two classes is reported", {
  s <- simulate_ehr(1500, 40, n_signals = 4, n_nco = 6, seed = 5)
  dx <- data.table::copy(s$dx)[, vocabulary := ifelse(seq_len(.N) %% 3 == 0, "ICD9CM", "ICD10CM")]
  con <- DBI::dbConnect(duckdb::duckdb()); on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  for (k in c("patients", "rx", "encounters")) DBI::dbWriteTable(con, k, as.data.frame(s[[k]]))
  DBI::dbWriteTable(con, "dx", as.data.frame(dx))
  db <- ehr_db(con, "patients", "rx", "dx", "encounters")
  co <- suppressWarnings(build_cohort(db)); a <- build_outcomes(db, co, 5)
  c2 <- suppressWarnings(build_cohort(s$patients, s$rx, dx, s$encounters)); b <- build_outcomes(dx, c2, 5)
  f <- function(o) { i <- rep(seq_along(o$code), diff(o$ev_ptr)); z <- data.table::data.table(o$code[i], as.numeric(o$id[o$ev_id + 1]), o$ev_time); data.table::setorder(z, V1, V2)[] }
  expect_equal(f(a), f(b)); expect_false(nrow(f(a)) == nrow(f(build_outcomes(s$dx, c2, 5))))
  DBI::dbExecute(con, "CREATE SCHEMA c5"); w <- function(n, d) DBI::dbWriteTable(con, DBI::Id("c5", n), d)
  w("person", data.frame(person_id = 1, gender_concept_id = 8507, year_of_birth = 1950, month_of_birth = 1, day_of_birth = 1, race_concept_id = 0))
  w("drug_exposure", data.frame(person_id = 1, drug_concept_id = 7, drug_exposure_start_date = as.Date("2020-01-01")))
  expect_match(testthat::capture_warnings(try(omop_db(con, list(A = 7, B = 7), schema = "c5", descendants = FALSE), silent = TRUE)), "more than one class", all = FALSE)
})
