test_that("Rust equals the coxph reference for every outcome and option", {
  for (o in c("random", "largest", "smallest")) for (tr in c("truncate", "drop", "none")) {
    a <- scr(co, oc, ps, match_order = o, trim = tr, threads = 2)
    b <- scr(co, oc, ps, match_order = o, trim = tr, engine = "r")
    expect_equal(a, b, tolerance = 1e-7)
  }
})

test_that("thread count does not change results", {
  expect_identical(scr(co, oc, ps, threads = 1), scr(co, oc, ps, threads = 4))
})

test_that("heavy ties agree with coxph", {
  c2 <- data.table::copy(co)[, fu := ceiling(fu / 200)]
  o2 <- oc; o2$ev_time <- ceiling(o2$ev_time / 200)
  expect_equal(scr(c2, o2, ps), scr(c2, o2, ps, engine = "r"), tolerance = 1e-7)
})

test_that("tied propensity scores: engines agree and row order does not matter", {
  for (v in list("sex", c("sex", "htn", "statin", "lipid"))) {
    p <- fit_ps(co, v)
    expect_gt(sum(duplicated(p$lps)), 2000)
    for (o in c("random", "largest", "smallest"))
      expect_equal(scr(co, oc, p, match_order = o), scr(co, oc, p, match_order = o, engine = "r"), tolerance = 1e-7)
    c2 <- co[sample(.N)]
    o2 <- suppressWarnings(build_outcomes(s$dx, c2, min_events = 3, always = s$truth[nco == TRUE, code]))
    expect_equal(scr(co, oc, p), scr(c2, o2, fit_ps(c2, v)), tolerance = 1e-7)
  }
  expect_false(isTRUE(all.equal(scr(co, oc, p)$psm_beta, scr(co, oc, p, seed = 2)$psm_beta)))
})

test_that("matching equals MatchIt when scores have no ties", {
  skip_if_not_installed("MatchIt")
  set.seed(3); n <- 1500; tr <- rbinom(n, 1, .35); l <- rnorm(n, .5 * tr); id <- seq_len(n)
  # MatchIt's "data" order on key-sorted rows is our random order; key = row here
  for (o in c("random", "largest", "smallest")) {
    m <- MatchIt::matchit(tr ~ 1, data = data.frame(tr), distance = l, method = "nearest",
                          m.order = if (o == "random") "data" else o, caliper = .02, std.caliper = FALSE)$match.matrix
    r <- .Call(hitds3:::C_match, as.integer(tr), l, id, .02, hitds3:::ORDERS[[o]])
    mine <- vapply(as.integer(rownames(m)), function(i)
      if (r[i] == 0) NA_integer_ else setdiff(which(r == r[i]), i), 1L)
    expect_identical(mine, as.integer(m[, 1]))
  }
})

test_that("cohort rules hold on hand-made patients", {
  d <- as.Date
  pt <- data.table::data.table(id = 1:8, birth_date = d("1960-01-01"), sex = "F", death_date = d(NA))
  pt[id == 4, birth_date := d("2005-01-01")]; pt[id == 7, death_date := d("2018-12-31")]
  rx <- data.table::data.table(
    id = c(1, 2, 2, 3, 3, 4, 5, 6, 7, 8, 8), date = d(c("2018-01-01", "2017-06-01", "2018-01-01", "2018-01-01",
      "2018-01-01", "2018-01-01", "2018-01-01", "2018-01-01", "2018-01-01", "2015-08-01", "2016-02-01")),
    class = c("SGLT2i", "SU", "SGLT2i", "SU", "SGLT2i", "SGLT2i", "SU", "SGLT2i", "DPP4i", "SU", "SGLT2i"))
  dx <- data.table::data.table(id = c(1:8, 5, 1, 1, 7), date = d(c(rep("2015-07-01", 8), "2016-01-01", "2018-01-01", "2018-03-01", "2018-06-01")),
    code = c(rep("E119", 8), "N186", "B3731", "N760", "N76.01"))
  en <- data.table::data.table(id = rep(1:8, 2), date = d(rep(c("2015-01-01", "2020-01-01"), each = 8)))
  en[id == 6 & date == d("2015-01-01"), date := d("2017-12-01")]
  r <- build_cohort(pt, rx, dx, en)
  # 3: both classes same day; 4: age 12; 5: ESRD; 6: no year of history; 8: SU within washout
  expect_equal(r$id, c(1, 2, 7))
  expect_equal(r$treat, c(1, 0, 0))                    # 2 starts with SU
  expect_equal(r$fu[3], as.integer(d("2018-12-31") - d("2018-01-01")))  # death
  o <- build_outcomes(dx, r, min_events = 1)
  expect_equal(o$code, "N76.0")                        # index-day B37.3 is prevalent
  expect_equal(o$ev_time, as.double(c(d("2018-03-01"), d("2018-06-01")) - d("2018-01-01")))
})

test_that("shrinkage, null and E-value match closed forms", {
  b <- c(.5, -.2, 1); se <- c(.1, .3, .8); mu <- sum(b / se^2) / sum(1 / se^2)
  r <- shrink_semibayes(b, se)
  expect_equal(r$beta, (b * .25 + mu * se^2) / (.25 + se^2))
  expect_equal(r$se, sqrt(.25 * se^2 / (.25 + se^2)))
  set.seed(1); se <- runif(4000, .05, .3); b <- rnorm(4000, .1, sqrt(.15^2 + se^2)); f <- fit_null(b, se)
  expect_equal(c(f$delta, f$omega), c(.1, .15), tolerance = .06)
  g <- optim(c(0, log(.1)), function(q) -sum(dnorm(b, q[1], sqrt(exp(2 * q[2]) + se^2), log = TRUE)), control = list(reltol = 1e-14))
  expect_equal(c(f$delta, f$omega), c(g$par[1], exp(g$par[2])), tolerance = 1e-3)
  expect_equal(e_value(c(2, .5)), rep(2 + sqrt(2), 2))
  expect_equal(e_value(1.5, .9), 1)
  expect_equal(e_value(2, common = TRUE), 2.606409, tolerance = 1e-6)
})

test_that("codes are normalized", {
  expect_equal(normalize_icd10(c("b37.31", "I10", "N760", "E11.65")), c("B37.3", "I10", "N76.0", "E11.6"))
})

test_that("messy input gives the same cohort or a clear error", {
  pt <- data.table::copy(s$patients)[, death_date := ifelse(is.na(death_date), "", format(death_date))]
  expect_equal(cohort_of(pt = pt)$fu, co$fu)                       # blank = alive
  expect_error(cohort_of(pt = data.table::copy(pt)[1, death_date := "31/12/2020"]), "YYYY-MM-DD")
  expect_warning(z <- cohort_of(en = rbind(s$encounters, data.table::data.table(id = 1:100, date = as.Date(NA)))), "100 row")
  expect_equal(z$fu, co$fu)
  rx <- data.table::copy(s$rx)[, `:=`(treated = "x", comparator = "x", washout = 1)]
  expect_equal(cohort_of(rx = rx)$treat, co$treat)                 # columns must not mask arguments
  tok <- function(d) data.table::copy(d)[, date := as.POSIXct(format(date), tz = "Asia/Tokyo")]
  expect_equal(cohort_of(dx = tok(s$dx))$ckd, co$ckd)
  expect_equal(build_outcomes(tok(s$dx), co)$ev_time, build_outcomes(s$dx, co)$ev_time)
  expect_error(cohort_of(rx = data.table::copy(s$rx)[, id := as.character(id)]), "text in some")
  before <- data.table::copy(s$dx); cohort_of(); expect_identical(s$dx, before)
})

test_that("a reordered cohort is refused", {
  expect_error(screen_outcomes(co[order(age)], oc, ps), "different order")
  expect_error(screen_outcomes(co, oc, fit_ps(co[order(age)], covs)), "different order")
})

test_that("non-ICD codes stay whole and rules can be switched off", {
  dx <- data.table::copy(s$dx)[, code := paste0("1926", match(code, unique(code)))]
  c2 <- suppressWarnings(build_cohort(s$patients, s$rx, dx, s$encounters, code_system = "none",
                                      include_dx = NULL, exclude_dx = NULL, exclude_dx_rx = NULL))
  expect_equal(nrow(c2), 2500)
  expect_equal(build_outcomes(dx, c2, 1)$n_screened, build_outcomes(s$dx, co, 1, exclude = "^$")$n_screened)
  v <- data.table::data.table(id = 1, date = "2017-01-01", code = c("E8781", "E119", "K921"), vocabulary = c("ICD9CM", "ICD10CM", "ICD10CM"))
  expect_warning(z <- hitds3:::take_dx(v, "icd10cm"), "1 row")
  expect_equal(z$code, c("E11.9", "K92.1"))
})

test_that("baseline covariates stop the day before index unless asked", {
  i <- as.Date(co$index[1], origin = "1970-01-01")
  dx <- rbind(s$dx[!(id == co$id[1] & grepl("^I50", code))], data.table::data.table(id = co$id[1], date = i, code = "I50.9"), use.names = TRUE)
  expect_equal(cohort_of(dx = dx)$hf[1], 0)
  expect_equal(cohort_of(dx = dx, covariate_index_day = TRUE)$hf[1], 1)
})

test_that("problems that used to be silent now warn", {
  expect_warning(build_cohort(s$patients, s$rx, s$dx, s$encounters, covariate_dx = c(cvd = "^I251")), "matches nobody")
  expect_warning(fit_ps(data.table::copy(co)[, k := 0], c("age", "k")), "Constant")
  expect_warning(hitds3(co, oc, covs, nco = c(s$truth[nco == TRUE, code], "Q99.9")), "not among")
  flip <- data.table::copy(co)[, treat := 1 - treat]
  expect_warning(screen_outcomes(flip, oc, fit_ps(flip, covs)), "more treated")
  expect_warning(fit_null(rnorm(10), rep(.1, 10)), "Only 10")
})

test_that("excess risk is the calibrated HR applied to the comparator rate", {
  r <- suppressWarnings(hitds3(co, oc, covs, nco = s$truth[nco == TRUE, code]))$estimates
  expect_equal(r$excess_per_1000py, r$psm_ev0 / r$psm_pt0 * 365250 * (r$cal_hr - 1))
})

test_that("one-armed outcomes are listed with an exact P value", {
  o <- oc; k <- which(co$treat == 1)[1:40]
  prev <- s$dx[, .N, by = id]
  o$code <- c(oc$code, "R99.0"); o$ev_id <- c(oc$ev_id, k - 1L); o$ev_time <- c(oc$ev_time, rep(1, 40))
  o$ev_ptr <- c(oc$ev_ptr, length(o$ev_id)); o$pv_ptr <- c(oc$pv_ptr, length(oc$pv_id))
  r <- suppressWarnings(hitds3(co, o, covs, nco = s$truth[nco == TRUE, code]))
  expect_true(is.na(r$estimates[code == "R99.0", psm_beta]))
  q <- r$not_estimable[code == "R99.0"]
  expect_lt(q$harm_p, 1e-6); expect_equal(q$events_only_in, "treated")
  g <- r$estimates[code == "R99.0"]
  expect_equal(g$pairs_treated_first, g$psm_ev1); expect_equal(log(q$harm_p), g$psm_ev1 * log(.5))
})

test_that("covariates that separate the arms give an infinite SMD", {
  X <- cbind(c(1, 1, 0, 0), c(5, 5, 5, 5))
  expect_equal(hitds3:::smd_r(X, c(1, 1, 0, 0), rep(1, 4)), Inf)
  expect_equal(hitds3:::smd_r(X[, 2, drop = FALSE], c(1, 1, 0, 0), rep(1, 4)), 0)
})

test_that("seed columns repeat the main run over other seeds, for every outcome", {
  nc <- s$truth[nco == TRUE, code]
  f <- function(seed, k) suppressWarnings(hitds3(co, oc, covs, nco = nc, seed = seed, n_seeds = k))$estimates
  a <- f(1, 3); b <- do.call(cbind, lapply(1:4, function(i) f(i, 0)$psm_beta)); k <- rowSums(!is.na(b)) > 1
  expect_gt(sum(k), 50)
  expect_equal(a$psm_hr_mean[k], exp(rowMeans(b[k, ], na.rm = TRUE)))
  expect_equal(a$psm_seed_sd[k], apply(b[k, ], 1, sd, na.rm = TRUE))
  expect_equal(a$psm_hr_max[k], exp(apply(b[k, ], 1, max, na.rm = TRUE)))
})

test_that("refitted PS equals glm in each risk set", {
  a <- scr(co, oc, ps, ps_model = "refit"); b <- scr(co, oc, ps, ps_model = "refit", engine = "r")
  expect_equal(a, b, tolerance = 1e-6)
  expect_gt(max(abs(a$iptw_beta - scr(co, oc, ps)$iptw_beta), na.rm = TRUE), 1e-4)
})

test_that("shared PS is biased after excluding prevalent cases, refit is not", {
  set.seed(9)
  z <- replicate(40, {
    n <- 4000; X <- rnorm(n); D <- rbinom(n, 1, plogis(-1 + X)); A <- rbinom(n, 1, plogis(-.8 + .5 * X + 2 * D))
    d <- data.table::data.table(id = 1:n, treat = A, x = X, fu = 2000L, index = 0L)
    t <- ceiling(rexp(n) / (1.5e-4 * exp(.7 * X))); i <- which(t <= 2000); k <- which(D == 1)
    dx <- data.table::data.table(id = c(i, k), date = as.Date(c(t[i], rep(-5, length(k))), origin = "1970-01-01"), code = "K10.1")
    o <- build_outcomes(dx, d); p <- fit_ps(d, "x")
    c(scr(d, o, p)$iptw_beta, scr(d, o, p, ps_model = "refit")$iptw_beta)
  })
  expect_lt(mean(z[1, ]), -.1); expect_lt(abs(mean(z[2, ])), .05)
})

test_that("propagating the null keeps type I error with few negative controls", {
  set.seed(4)
  p <- replicate(1500, {
    n <- suppressWarnings(fit_null(rnorm(6, rnorm(6, .07, .07), .15), rep(.15, 6)))
    b <- rnorm(1, rnorm(1, .07, .07), .1); c(calibrate(b, .1, n)$p, calibrate(b, .1, n, propagate = TRUE)$p)
  })
  expect_gt(mean(p[1, ] < .05), .08); expect_lt(mean(p[2, ] < .05), .065)
  # many controls: both agree, and P matches the interval
  n <- fit_null(rnorm(2000, .1, .2), rep(.05, 2000)); b <- seq(-1, 1, .1)
  x <- calibrate(b, rep(.1, 21), n); y <- calibrate(b, rep(.1, 21), n, propagate = TRUE)
  expect_equal(x$lcl, y$lcl, tolerance = .01); expect_equal(x$p, y$p, tolerance = .02)
  expect_equal(y$p < .05, y$lcl > 1 | y$ucl < 1)
})

test_that("the other sex leaves sex-specific risk sets", {
  o <- build_outcomes(s$dx, co, min_events = 3, sex_specific = list(F = "^N"))
  a <- scr(co, o, ps); f <- sum(co$sex == "F")
  expect_true(all(a[grepl("^N", code), n1 + n0] <= f)); expect_equal(a[!grepl("^N", code)], scr(co, oc, ps)[code %in% a$code & !grepl("^N", code)])
})

test_that("covariate window can be widened", {
  i <- as.Date(co$index[1], origin = "1970-01-01") - 900
  dx <- rbind(s$dx[!(id == co$id[1] & grepl("^I50", code))], data.table::data.table(id = co$id[1], date = i, code = "I50.9"), use.names = TRUE)
  expect_equal(cohort_of(dx = dx)$hf[1], 0)
  expect_equal(cohort_of(dx = dx, covariate_days = Inf)$hf[1], 1)
})

test_that("OMOP tables convert, with integer64 ids and source vocabularies", {
  skip_if_not_installed("bit64")
  i <- bit64::as.integer64(c("2196996137133111821", "2196996137133111822"))
  pe <- data.frame(person_id = i, gender_concept_id = c(8507, 8532), year_of_birth = 1950, month_of_birth = 2, day_of_birth = NA, race_concept_id = 0)
  de <- data.frame(person_id = i, drug_concept_id = bit64::as.integer64(c(11, 20)), drug_exposure_start_date = "2018-01-01")
  cc <- data.frame(PERSON_ID = i[c(1, 1)], CONDITION_CONCEPT_ID = c(5, 0), CONDITION_SOURCE_CONCEPT_ID = c(100, 101), CONDITION_START_DATE = "2019-01-01")
  op <- data.frame(person_id = i, observation_period_start_date = "2010-01-01", observation_period_end_date = "2020-01-01")
  cn <- data.frame(concept_id = 100:101, concept_code = c("E11.9", "E878.1"), vocabulary_id = c("ICD10CM", "ICD9CM"))
  an <- data.frame(ancestor_concept_id = 10, descendant_concept_id = c(10, 11))
  x <- from_omop(pe, de, cc, list(A = 10, B = 20), observation_period = op, concept_ancestor = an, code = "source", concept = cn)
  expect_equal(x$patients$id, bit64::as.character.integer64(i))
  expect_equal(format(x$patients$birth_date), rep("1950-02-01", 2)); expect_equal(sort(x$rx$class), c("A", "B"))
  expect_equal(x$dx$vocabulary, c("ICD10CM", "ICD9CM"))
  y <- from_omop(pe, de, cc, list(A = 10, B = 20), observation_period = op, concept_ancestor = an)
  expect_equal(y$dx$code, "5")                                    # concept 0 dropped
  z <- build_cohort(y$patients, y$rx, y$dx, y$encounters, "A", "B", code_system = "none", include_dx = NULL, exclude_dx = NULL, exclude_dx_rx = NULL)
  expect_equal(nrow(z), 2)
})

test_that("tiny cohorts with few or no pairs agree between engines", {
  for (i in 1:40) {
    set.seed(i); n <- sample(6:25, 1)
    d <- data.table::data.table(id = 1:n, treat = rep(0:1, length.out = n), age = round(rnorm(n, 60, 9)), index = 17000L, fu = sample(5:30, n, TRUE))
    dx <- data.table::data.table(id = sample(n, 60, TRUE), date = as.Date(17000 + sample(-3:15, 60, TRUE), origin = "1970-01-01"),
                                 code = sample(paste0("K", 10:19, ".1"), 60, TRUE))
    p <- suppressWarnings(tryCatch(fit_ps(d, "age"), error = function(e) NULL)); if (is.null(p)) next
    o <- build_outcomes(dx, d, min_events = 1)
    for (cal in c(.01, .2, Inf)) {
      a <- scr(d, o, p, caliper = cal); b <- scr(d, o, p, caliper = cal, engine = "r")
      est <- is.finite(b$psm_beta) & abs(b$psm_beta) < 10 & is.finite(b$iptw_beta) & abs(b$iptw_beta) < 10
      cnt <- c("n1", "n0", "psm_pairs", "psm_ev1", "psm_ev0", "psm_pt1", "iptw_ev1", "iptw_wpt1", "psm_smd", "iptw_smd")
      expect_equal(a[n1 > 1 & n0 > 1, cnt, with = FALSE], b[n1 > 1 & n0 > 1, cnt, with = FALSE], tolerance = 1e-7)
      est <- est & a$n1 > 1 & a$n0 > 1
      expect_equal(a[est, .(psm_beta, psm_se, iptw_beta, iptw_se)], b[est, .(psm_beta, psm_se, iptw_beta, iptw_se)], tolerance = 1e-6)
    }
  }
})

# One treated and one comparator patient with everything at a chosen boundary
mini <- function(..., rx = NULL, dx = NULL, born = "1960-01-01", death = NA, first = "2017-01-01", last = "2019-01-01") {
  d <- as.Date; i <- d("2018-01-01")
  T <- function(id, date, v, nm) { z <- data.table::data.table(id = id, date = d(date), v = v); data.table::setnames(z, "v", nm); z }
  a <- list(patients = data.table::data.table(id = 1:2, birth_date = d(c(born, "1960-01-01")), sex = "F", death_date = d(c(death, NA))),
    rx = rbind(T(1:2, c("2018-01-01", "2018-01-01"), c("SGLT2i", "SU"), "class"), if (!is.null(rx)) T(1, rx[1], rx[2], "class")),
    dx = rbind(T(1:2, "2017-06-01", "E11.9", "code"), if (!is.null(dx)) T(1, dx[1], dx[2], "code")),
    encounters = data.table::data.table(id = c(1, 1, 2, 2), date = d(c(first, last, "2016-01-01", "2019-01-01"))))
  a$co <- build_cohort(a$patients, a$rx, a$dx, a$encounters, ...)
  a
}
kept <- function(...) 1 %in% mini(...)$co$id

test_that("cohort rules hold on their exact boundary days", {
  expect_true(kept())
  # washout: 365 days before blocks, 366 does not
  expect_false(kept(rx = c("2017-01-01", "SU"), study_start = "2017-06-01"))
  expect_true(kept(rx = c("2016-12-31", "SU"), study_start = "2017-06-01"))
  # 18th birthday on index day counts, the day after does not
  expect_true(kept(born = "2000-01-01")); expect_false(kept(born = "2000-01-02"))
  # exclusion diagnoses: index day counts, the day after does not
  for (k in c("O24.4", "N18.6")) { expect_false(kept(dx = c("2018-01-01", k))); expect_true(kept(dx = c("2018-01-02", k))) }
  # history starts exactly 365 days before
  expect_true(kept(first = "2017-01-01")); expect_false(kept(first = "2017-01-02"))
  # type 1 needs the diagnosis and insulin within the washout window
  t1 <- function(day) { a <- mini(dx = c("2017-06-01", "E10.9"), rx = c(day, "Insulin")); 1 %in% a$co$id }
  expect_false(t1("2017-01-01")); expect_true(t1("2016-12-31")); expect_true(t1("2018-01-02")); expect_true(kept(dx = c("2017-06-01", "E10.9")))
  # follow-up ends at the first of death, last encounter, study end
  fu <- function(...) mini(...)$co$fu[1]
  expect_equal(fu(), 365); expect_equal(fu(study_end = "2018-03-01"), 59); expect_equal(fu(death = "2018-02-01"), 31)
  # baseline window: 365 days before is in, 366 is out
  cv <- function(day) mini(dx = c(day, "I50.9"), covariate_dx = c(hf = "^I50", dm = "^E11"))$co$hf[1]
  expect_equal(suppressWarnings(c(cv("2016-12-31"), cv("2017-01-01"), cv("2017-12-31"), cv("2018-01-01"))), c(0, 1, 1, 0))
})

test_that("outcome rules hold on their exact boundary days", {
  o <- function(day, code = "K10.1", ...) { a <- mini(dx = c(day, code)); tryCatch(build_outcomes(a$dx, a$co, ...), error = function(e) NULL) }
  expect_equal(o("2019-01-01", min_events = 1)$ev_time, 365)            # last day of follow-up counts
  expect_equal(o("2018-01-02", min_events = 1)$ev_time, 1)
  expect_length(o("2018-06-01", min_events = 1)$code, 1); expect_length(o("2018-06-01", min_events = 2)$code, 0)
  for (k in c("S00.1", "T88.7", "V01.1", "Y99.8", "Z00.0")) expect_null(o("2018-06-01", k, min_events = 1))
  expect_equal(o("2018-06-01", "U07.1", min_events = 1)$code, "U07.1")
  # a diagnosis on the index day makes a later one prevalent, not incident
  a <- mini(dx = c("2018-01-01", "K10.1"))
  dx <- rbind(a$dx, data.table::data.table(id = 1, date = as.Date("2018-06-01"), code = "K10.1"))
  z <- build_outcomes(dx, a$co, min_events = 1)
  expect_equal(z$ev_id, 0L); expect_equal(z$pv_id, 0L)
})

test_that("the pipeline follows the paper's rule step by step", {
  nc <- s$truth[nco == TRUE, code]
  r <- suppressWarnings(hitds3(co, oc, covs, nco = nc, seed = 8, n_seeds = 4)); e <- r$estimates   # seed 8: IPTW decides one code
  x <- scr(co, oc, ps, seed = 8); z <- qnorm(.975)
  sh <- function(b, v, mu = sum(b / v^2, na.rm = TRUE) / sum(1 / v^2, na.rm = TRUE))
    list(b = (b / v^2 + mu / .25) / (1 / v^2 + 4), s = 1 / sqrt(1 / v^2 + 4), mu = mu)
  P <- sh(x$psm_beta, x$psm_se); I <- sh(x$iptw_beta, x$iptw_se)
  low <- function(q) !is.na(q$b) & q$b - z * q$s > 0
  k <- x$code %in% nc & !is.na(P$b)
  nl <- optim(c(0, log(.1)), function(q) -sum(dnorm(P$b[k], q[1], sqrt(exp(2 * q[2]) + P$s[k]^2), log = TRUE)), control = list(reltol = 1e-14, maxit = 5000))$par
  expect_equal(c(r$null$delta, r$null$omega), c(nl[1], exp(nl[2])), tolerance = 1e-2)
  lcl <- P$b - r$null$delta - z * sqrt(P$s^2 + r$null$omega^2)
  cand <- low(P) & low(I) & !x$code %in% nc
  expect_gt(sum(cand), 0); expect_gt(sum(low(P) & !low(I)), 0)
  expect_equal(e$candidate, cand); expect_equal(e$prioritized, cand & lcl > 0)
  expect_equal(e$cal_lcl, exp(lcl)); expect_equal(unname(r$mu), c(P$mu, I$mu))
  hit <- rowMeans(vapply(9:12, function(i) {
    y <- scr(co, oc, ps, seed = i); q <- sh(y$psm_beta, y$psm_se, P$mu)
    !is.na(q$b) & q$b - z * q$s > 0 & q$b - r$null$delta - z * sqrt(q$s^2 + r$null$omega^2) > 0
  }, logical(nrow(x))))
  expect_equal(e$stability, hit)
  expect_equal(e$balanced, x$psm_smd < .1 & x$iptw_smd < .1)
  h <- mapply(function(u, v) if (u + v == 0) NA else binom.test(u, u + v, alternative = "greater")$p.value, x$pairs_treated_first, x$pairs_comparator_first)
  expect_equal(e$harm_p, h); expect_equal(e$harm_q[!e$is_nco], p.adjust(h[!e$is_nco], "BH"))
  cm <- x$km_risk > .15; expect_true(any(cm) && any(!cm))
  expect_equal(e$e_value, e_value(e$cal_hr, common = cm))
})

test_that("stability needs calibration to pass, not only shrinkage", {
  nc <- s$truth[nco == TRUE, code]; big <- data.table::copy(oc)
  r <- suppressWarnings(hitds3(co, oc, covs, nco = s$truth[log_hr > 0, code], n_seeds = 2))   # signals as NCOs: null far above 1
  e <- r$estimates[psm_sig == TRUE & cal_lcl < 1]
  expect_gt(nrow(e), 0); expect_true(any(e$stability < .5))
})

test_that("dates that are not YYYY-MM-DD stop the run", {
  for (bad in c("31-12-2019", "19-12-31", "2018-01-012", "2018-02-30", "20180101", "2018/01/01", "x"))
    expect_error(cohort_of(pt = data.table::copy(s$patients)[, death_date := c(bad, rep("", .N - 1))]), "YYYY-MM-DD")
  expect_equal(hitds3:::days(c("2018-01-02", "2018-01-02T10:00:00Z", "2018-01-02 23:59:59", " ")), c(17533L, 17533L, 17533L, NA))
})

test_that("round numeric codes and unnamed or clashing covariates", {
  dx <- data.table::copy(s$dx)[, code := ifelse(code == "I50.9", 4000000, 1234567)]
  f <- function(...) suppressWarnings(build_cohort(s$patients, s$rx, dx, s$encounters, code_system = "none", include_dx = NULL, exclude_dx_rx = NULL, ...))
  expect_equal(nrow(f(exclude_dx = "^4000000$")), sum(co$hf == 0) - sum(!co$id[co$hf == 0] %in% setdiff(co$id, s$dx[code == "I50.9" & as.integer(date) <= co$index[match(id, co$id)], id])))
  expect_equal(hitds3:::norm_codes(c(3e5, 1e5), "none"), c("300000", "100000"))
  expect_error(build_cohort(s$patients, s$rx, s$dx, s$encounters, covariate_dx = "^I50"), "name")
  expect_error(build_cohort(s$patients, s$rx, s$dx, s$encounters, covariate_dx = c(sex = "^I50")), "clash")
  expect_warning(build_cohort(s$patients, s$rx, s$dx, s$encounters, comparator = c("DPP4i", "SUU")), "SUU")
  expect_warning(z <- hitds3:::take_dx(data.frame(id = 1, date = "2018-01-01", code = c("E878.1", "E11.65")), "icd10cm"), "1 row"); expect_equal(z$code, "E11.6")
})

test_that("negative zero does not break ties, ids give one result as text or number", {
  set.seed(5); n <- 60; l <- sample(c(-0.0, 0, -1e-10, .1, -.1), n, TRUE)
  d <- data.table::data.table(id = 1:n, treat = rep(0:1, n / 2), fu = sample(5:50, n, TRUE))
  p <- list(id = as.numeric(1:n), ps = plogis(l), lps = l, X = cbind(x = rnorm(n)), coefficients = c(0, 0))
  o <- structure(list(code = "A", id = as.numeric(1:n), code_system = "none", n_screened = 1, ev_ptr = c(0L, 20L), ev_id = 0:19, ev_time = rep(3, 20),
                      pv_ptr = c(0L, 0L), pv_id = integer()), class = "hitds3_outcomes")
  for (i in 1:30) expect_equal(scr(d, o, p, seed = i), scr(d, o, p, seed = i, engine = "r"))
  expect_false(any(1 / fit_ps(co, covs)$lps == -Inf))
  tx <- function(z) data.table::copy(z)[, id := as.character(id)]
  c2 <- build_cohort(tx(s$patients), tx(s$rx), tx(s$dx), tx(s$encounters), covariate_dx = s$covariate_dx, covariate_rx = s$covariate_rx)
  o1 <- build_outcomes(s$dx, co, 5); o2 <- build_outcomes(tx(s$dx), c2, 5)
  expect_equal(scr(co, o1, ps), scr(c2, o2, fit_ps(c2, covs)), tolerance = 1e-7)
})

test_that("the caller's random number stream is left alone", {
  set.seed(1); a <- runif(1); b <- runif(1)
  set.seed(1); runif(1); scr(co, oc, ps); expect_equal(runif(1), b)
  expect_true(all(ps$lps == round(ps$lps, 9)))
})

test_that("OMOP deaths, visits and bad input", {
  skip_if_not_installed("bit64")
  pe <- data.frame(person_id = 1:2, gender_concept_id = 8507, year_of_birth = 1950, month_of_birth = bit64::as.integer64(c(NA, 3)), day_of_birth = NA, race_concept_id = 0)
  de <- data.frame(person_id = 1:2, drug_concept_id = c(1, 2), drug_exposure_start_date = "2018-01-01")
  cc <- data.frame(person_id = 1, condition_concept_id = 4e6, condition_start_date = "2018-05-01")
  vi <- data.frame(person_id = c(1, 1, 2), visit_start_date = c("2015-01-01", "2018-01-30", "2015-01-01"), visit_end_date = c("2015-01-01", "2018-06-01", NA))
  dd <- data.frame(person_id = c(1, 1, 1), death_date = c(NA, "2018-07-01", "2018-06-15"))
  f <- function(p = pe, k = list(A = 1, B = 2)) from_omop(p, de, cc, k, visit_occurrence = vi, death = dd)
  x <- f()
  expect_equal(x$patients$death_date, as.Date(c("2018-06-15", NA))); expect_equal(x$dx$code, "4000000")
  expect_equal(max(x$encounters$date), as.Date("2018-06-01")); expect_equal(format(x$patients$birth_date), c("1950-07-01", "1950-03-01"))
  expect_error(f(p = transform(pe, day_of_birth = c(1, 32))), "person_id 2")
  expect_error(f(k = list(1, 2)), "distinct name"); expect_error(f(k = list(A = 1, A = 2)), "distinct name")
  expect_warning(f(k = list(A = 1, B = 99)), "class B")
})

test_that("propagated calibration equals brute-force integration over delta and omega", {
  set.seed(8); v <- runif(7, .05, .3); y <- rnorm(7, .1, sqrt(.1^2 + v^2)); n <- suppressWarnings(fit_null(y, v))
  g <- expand.grid(d = seq(-3, 3, .01), o = seq(.0025, 10 * sd(y) + max(v), .005))
  l <- rowSums(vapply(1:7, function(i) dnorm(y[i], g$d, sqrt(v[i]^2 + g$o^2), log = TRUE), numeric(nrow(g)))); w <- exp(l - max(l)); w <- w / sum(w)
  for (b in c(-.4, .3, .8)) {
    up <- sum(w * pnorm((b - g$d) / sqrt(.1^2 + g$o^2)))
    expect_equal(calibrate(b, .1, n, propagate = TRUE)$p, 2 * min(up, 1 - up), tolerance = 5e-3)
  }
})

test_that("balance needs both analyses", {
  # strong confounder left out of truncation: IPTW stays unbalanced while matching is fine
  set.seed(2); n <- 6000; x <- rnorm(n); d <- data.table::data.table(id = 1:n, treat = rbinom(n, 1, plogis(-1 + 1.6 * x)), x = x, fu = 1000L, index = 0L)
  day <- ceiling(rexp(n, 2e-4)); i <- which(day <= 1000)
  mk <- function(k, code) data.table::data.table(id = k, date = as.Date(day[k], origin = "1970-01-01"), code = code)
  o <- build_outcomes(data.table::rbindlist(lapply(0:7, function(j) mk(i, paste0("K1", j, ".1")))), d)
  r <- suppressWarnings(hitds3(d, o, "x", nco = paste0("K1", 0:5, ".1"), n_seeds = 0, trim_q = c(.05, .95)))$estimates
  expect_true(all(r$psm_smd < .1)); expect_true(all(r$iptw_smd > .1)); expect_false(any(r$balanced))
})

test_that("extra seeds equal separate runs, in both engines and with a refitted PS", {
  for (m in c("shared", "refit")) {
    a <- scr(co, oc, ps, seed = 3, extra_seeds = 4:6, ps_model = m); r <- attr(a, "seed_runs")
    for (i in 1:3) { b <- scr(co, oc, ps, seed = 3 + i, ps_model = m); expect_identical(r$beta[, i], b$psm_beta); expect_identical(r$se[, i], b$psm_se) }
    data.table::setattr(a, "seed_runs", NULL); expect_identical(a, scr(co, oc, ps, seed = 3, ps_model = m))
  }
  a <- attr(scr(co, oc, ps, extra_seeds = 2:3), "seed_runs"); b <- attr(scr(co, oc, ps, extra_seeds = 2:3, engine = "r"), "seed_runs")
  expect_equal(a, b, tolerance = 1e-7)
})

# ---- Counterexamples from the external review of 0.4.0 ----

test_that("large whole numbers stay distinct or are refused", {
  expect_equal(hitds3:::text(c(1, 1e15, 1e15 + 1, 2^53)), c("1", "1000000000000000", "1000000000000001", "9007199254740992"))
  expect_error(hitds3:::text(2^53 + 2), "integer64"); expect_error(hitds3:::norm_id(1e17), "integer64")
})

test_that("unknown sex leaves sex-specific risk sets", {
  d <- data.table::data.table(id = 1:4, treat = c(1, 0, 1, 0), sex = c("F", "M", NA, "F"), index = 17000L, fu = 30L)
  o <- build_outcomes(data.table::data.table(id = 1:4, date = as.Date(17001:17004, origin = "1970-01-01"), code = "N76.0"), d, 1, sex_specific = list(F = "^N"))
  expect_equal(o$pv_id, 1:2)
})

test_that("the null is the global optimum when the likelihood has several peaks", {
  b <- c(.021, -.014, -.587, -.120, -.564, -.401); s6 <- c(.01, .01, .25, .25, .25, .25)
  n <- suppressWarnings(fit_null(b, s6)); expect_equal(c(n$delta, n$omega), c(-.00094, .0153), tolerance = .02)
  set.seed(6)
  for (i in 1:200) {
    k <- sample(5:12, 1); se <- exp(runif(k, log(.01), log(.5))); y <- rnorm(k, 0, sqrt(.1^2 + se^2)) * sample(c(1, 2), k, TRUE)
    f <- function(o) { v <- se^2 + o^2; d <- sum(y / v) / sum(1 / v); .5 * sum(log(v) + (y - d)^2 / v) }
    expect_lte(f(suppressWarnings(fit_null(y, se))$omega), min(vapply(seq(0, 5 * sd(y), length.out = 4000), f, 0)) + 1e-8)
  }
})

test_that("propagated calibration does not depend on where the estimates lie", {
  set.seed(1); b <- rnorm(30, 0, .1); a <- calibrate(c(0, .2), c(.01, .3), fit_null(b, rep(.01, 30)), TRUE)
  for (k in c(-5, 1, 50)) {
    z <- calibrate(c(0, .2) + k, c(.01, .3), fit_null(b + k, rep(.01, 30)), TRUE)
    expect_equal(z$lcl, a$lcl, tolerance = 1e-6); expect_equal(z$ucl, a$ucl, tolerance = 1e-6); expect_equal(z$p, a$p, tolerance = 1e-6)
  }
  z <- calibrate(1, .01, fit_null(rep(1, 30), rep(.01, 30)), TRUE); expect_equal(c(z$lcl, z$ucl), c(.9799, 1.0205), tolerance = 1e-3)
})

test_that("balance does not depend on origin or scale", {
  p <- ps; p$coefficients <- c(ps$coefficients, 0); g <- function(a, b) { p$X <- cbind(ps$X, z = a + b * (ps$lps + co$treat)); list(scr(co, oc, p), scr(co, oc, p, engine = "r")) }
  v <- c("psm_smd", "iptw_smd", "crude_smd"); r <- g(0, 1)
  for (k in list(c(1e6, 1), c(-1e6, 1e-3), c(0, 1e-7))) for (e in g(k[1], k[2])) expect_equal(e[, v, with = FALSE], r[[1]][, v, with = FALSE], tolerance = 1e-5)
})

test_that("crude counts are those before trimming", {
  a <- scr(co, oc, ps, trim = "drop", trim_q = c(.15, .85))
  expect_equal(a$crude_ev1 + a$crude_ev0, a$n_events); expect_true(any(a$iptw_ev1 + a$iptw_ev0 < a$n_events))
})

pairs_of <- function(tm, ev, a, seed = 1) {              # everyone matched, order by seed
  k <- which(ev == 1); id <- as.numeric(seq_along(a))
  o <- structure(list(code = "A", id = id, code_system = "none", n_screened = 1, ev_ptr = c(0L, length(k)), ev_id = k - 1L, ev_time = tm[k],
                      pv_ptr = c(0L, 0L), pv_id = integer()), class = "hitds3_outcomes")
  # distinct scores per pair, so that patient i is matched to patient i + n/2
  l <- rep(seq_len(length(a) / 2), 2) / 10
  scr(data.table::data.table(id = id, treat = a, fu = tm), o, list(id = id, ps = plogis(l), lps = l, X = cbind(x = l), coefficients = c(0, 1)), caliper = 1e-6, seed = seed)
}

test_that("sign test over pairs: counts, and type I error under dependence and unequal follow-up", {
  a <- rep(1:0, each = 7)
  #          treated first | control first | same day | none | control censored earlier | censored that day | both, treated first
  tm <- c(3, 9, 5, 9, 8, 4, 2,   9, 3, 5, 9, 6, 4, 7); ev <- c(1, 0, 1, 0, 1, 1, 1,   0, 1, 1, 0, 0, 0, 1)
  r <- pairs_of(tm, ev, a); expect_equal(c(r$psm_pairs, r$pairs_treated_first, r$pairs_comparator_first), c(7, 3, 1))
  set.seed(3); n <- 80; a <- rep(1:0, each = n)
  for (dep in c("independent", "positive", "negative")) for (cut in list(c(20, 20), c(5, 20), c(20, 5))) {
    p <- replicate(600, {
      u <- runif(n); v <- switch(dep, independent = runif(n), positive = ifelse(runif(n) < .8, u, runif(n)), negative = 1 - u)
      t <- ceiling(c(-log(u), -log(v)) / .06); f <- rep(cut, each = n); ev <- as.numeric(t <= f)
      r <- pairs_of(pmin(t, f), ev, a); pbinom(r$pairs_treated_first - 1, r$pairs_treated_first + r$pairs_comparator_first, .5, lower.tail = FALSE)
    })
    expect_lt(mean(p < .05), .05 + 3 * sqrt(.05 * .95 / 600))
  }
})

test_that("lengths and tampered outcomes are checked", {
  n <- fit_null(rnorm(30, 0, .1), .1)
  expect_equal(calibrate(c(.5, .6), .1, n, TRUE), calibrate(c(.5, .6), c(.1, .1), n, TRUE)); expect_false(anyNA(shrink_semibayes(1:3 / 10, .1)$beta))
  expect_error(calibrate(1:3, c(.1, .2), n), "length"); expect_error(fit_null(1:6, c(.1, .2)), "length"); expect_error(shrink_semibayes(1:3, c(.1, .2)), "length")
  for (f in list(function(o) { o$ev_id <- o$ev_id + .5; o }, function(o) { o$ev_time[2] <- -1; o }, function(o) { o$ev_time[2] <- NaN; o })) expect_error(scr(co, f(oc), ps))
})

test_that("observation periods: the one containing the index date counts", {
  pt <- data.table::data.table(id = 1:4, birth_date = as.Date("1960-01-01"), sex = "F", death_date = as.Date(NA))
  rx <- data.table::data.table(id = 1:4, date = as.Date("2018-01-01"), class = c("SGLT2i", "SU", "SU", "SGLT2i")); dx <- data.table::data.table(id = 1:4, date = as.Date("2017-01-01"), code = "E11.9")
  en <- data.table::data.table(id = c(1, 2, 2, 3, 3, 4), date = as.Date(c("2016-01-01", "2010-01-01", "2017-12-01", "2010-01-01", "2018-06-01", "2016-01-01")),
                               end_date = as.Date(c("2018-03-01", "2017-06-01", "2019-01-01", "2017-06-01", "2020-01-01", "2018-02-01")))
  en <- rbind(en, data.table::data.table(id = 1, date = as.Date("2018-09-01"), end_date = as.Date("2020-01-01")))  # later period must not extend follow-up
  z <- build_cohort(pt, rx, dx, en)       # 2: too short a history in this period; 3: index falls in a gap
  expect_equal(z$id, c(1, 4)); expect_equal(z$fu, c(59, 31))
})

test_that("an empty follow-up stops without a stray warning", {
  expect_no_warning(expect_error(build_outcomes(s$dx[1:50][, code := "Z00.0"], co), "No diagnosis"))
})

# ---- Counterexamples from the external review of 0.5.0 ----

test_that("propagated calibration integrates omega to infinity", {
  n <- fit_null(rep(0, 5), rep(.1, 5)) |> suppressWarnings()
  d <- function(o) (.01 + o^2)^-2                       # flat priors, delta integrated out
  P <- function(b) 2 * integrate(function(o) d(o) * pnorm(-b / sqrt((.01 + o^2) * 1.2)), 0, Inf, rel.tol = 1e-10)$value / integrate(d, 0, Inf, rel.tol = 1e-10)$value
  for (b in c(.05, .25, 1, 5)) expect_equal(calibrate(b, .1, n, TRUE)$p, P(b), tolerance = 1e-4)
  z <- calibrate(.25, .1, n, TRUE); expect_lt(z$lcl, 1); expect_equal(P(.25 - log(z$lcl)), .05, tolerance = 1e-4)
  n <- fit_null(rep(0, 30), rep(.1, 30)); d <- function(o) (.01 + o^2)^-14.5 * 1e-29
  q <- integrate(function(o) d(o) * pnorm(-1 / sqrt((.01 + o^2) * (1 + 1 / 30))), 0, Inf, rel.tol = 1e-10)$value / integrate(d, 0, Inf, rel.tol = 1e-10)$value
  expect_equal(calibrate(1, .1, n, TRUE)$p, 2 * q, tolerance = 1e-3)
})

test_that("excluded patients do not affect balance", {
  r2 <- sqrt(2); x <- c(rep(c(-r2, r2), 50) + 1, rep(c(-r2, r2), 50), 1e9, 1e9); D <- function(d) as.Date(17000 + d, origin = "1970-01-01")
  d <- data.table::data.table(id = 1:202, treat = c(rep(1, 100), rep(0, 100), 1, 0), index = 17000L, fu = 30L)
  o <- build_outcomes(data.table::data.table(id = c(1:40, 150:180, 201, 202), date = D(c(rep(1:20, 2), 1:20, 1:11, -1, -1)), code = "K10.1"), d, 1)
  p <- list(id = as.numeric(1:202), ps = rep(.5, 202), lps = rep(0, 202), X = cbind(x = x), coefficients = c(0, 0))
  for (e in c("rust", "r")) { s1 <- scr(d, o, p, caliper = Inf, engine = e); expect_equal(c(s1$crude_smd, s1$psm_smd, s1$iptw_smd), rep(1 / r2, 3)) }
})

test_that("missing text covariates become a level, missing numbers stop", {
  d <- data.table::copy(co)[, race := rep(c("a", "b", NA), length.out = .N)]
  expect_message(p <- fit_ps(d, c("age", "race")), "unknown"); expect_true("raceunknown" %in% gsub("`", "", colnames(p$X)))
  expect_error(fit_ps(d[, age := replace(age, 1, NA)], "age"), "Missing")
})

test_that("OMOP concept ids beyond 2^53 stay apart; no encounters gives no stray warning", {
  skip_if_not_installed("bit64")
  i <- bit64::as.integer64(c("9007199254740992", "9007199254740993"))
  pe <- data.frame(person_id = 1:3, gender_concept_id = 8507, year_of_birth = 1950, month_of_birth = 1, day_of_birth = 1, race_concept_id = 0)
  de <- data.frame(person_id = 1:3, drug_concept_id = i[c(1, 2, 1)], drug_exposure_start_date = "2018-01-01")
  op <- data.frame(person_id = 1:3, observation_period_start_date = "2015-01-01", observation_period_end_date = "2019-01-01")
  x <- from_omop(pe, de, data.frame(person_id = 1, condition_concept_id = 5, condition_start_date = "2018-05-01"), list(A = i[1], B = i[2]), observation_period = op)
  expect_equal(x$rx[order(id), class], c("A", "B", "A"))
  for (e in list(x$encounters[0], data.table::data.table(id = numeric(), date = as.Date(character()))))
    expect_no_warning(z <- build_cohort(x$patients, x$rx, x$dx, e, "A", "B", code_system = "none", include_dx = NULL, exclude_dx = NULL, exclude_dx_rx = NULL))
  expect_equal(nrow(z), 0)
})

# ---- Round 1 of the internal review of 0.6.0 ----

test_that("covariate_balance uses the pairs and weights of the screen", {
  # no prevalent cases: the risk set is the whole cohort, so the largest SMDs must agree
  dx <- data.table::data.table(id = co$id[1:60], date = as.Date(co$index[1:60] + 1L, origin = "1970-01-01"), code = "K10.1")
  o <- build_outcomes(dx, co, 1)
  for (m in c("random", "largest")) for (tr in c("truncate", "drop", "none")) {
    b <- covariate_balance(co, ps, caliper = .1, match_order = m, seed = 4, trim = tr, trim_q = c(.05, .95))
    x <- scr(co, o, ps, caliper = .1, match_order = m, seed = 4, trim = tr, trim_q = c(.05, .95))
    expect_equal(c(max(abs(b$crude)), max(abs(b$psm)), max(abs(b$iptw))), c(x$crude_smd, x$psm_smd, x$iptw_smd))
    expect_equal(attr(b, "n")[["pairs"]], x$psm_pairs)
  }
  expect_equal(sign(b[covariate == "age", crude]), sign(mean(co$age[co$treat == 1]) - mean(co$age[co$treat == 0])))
  expect_error(covariate_balance(co[order(age)], ps), "different order")
})

test_that("limit_followup moves the start and caps the end", {
  a <- mini(dx = c("2018-01-20", "K10.1"))       # event on day 19, follow-up 365
  before <- data.table::copy(a$co)
  f <- function(...) { d <- limit_followup(a$co, ...); o <- tryCatch(build_outcomes(a$dx, d, 1), error = function(e) NULL); list(fu = d$fu[1], t = o$ev_time, id = d$id) }
  expect_equal(f()$fu, 365); expect_equal(f()$t, 19)
  expect_equal(f(lag = 18)$t, 1); expect_equal(f(lag = 18)$fu, 347); expect_null(f(lag = 19)$t)       # day 19 is then prevalent
  expect_equal(f(max_followup = 19)$t, 19); expect_null(f(max_followup = 18)$t); expect_equal(f(lag = 10, max_followup = 30)$fu, 30)
  expect_length(f(lag = 364)$id, 2); expect_length(f(lag = 365)$id, 0)
  expect_identical(a$co, before); expect_error(f(lag = -1)); expect_error(f(lag = 1.5)); expect_error(f(max_followup = 0))
  expect_equal(attr(limit_followup(a$co, lag = 365), "attrition")[["followed_after_lag"]], 0)
})

test_that("a warning says when shrinkage hides systematic error", {
  # through the pipeline: many weak negative controls with strong unmeasured confounding
  z <- simulate_ehr(4000, 300, n_signals = 4, n_nco = 60, confounding = 2.5, seed = 5)
  k <- suppressWarnings(build_cohort(z$patients, z$rx, z$dx, z$encounters)); nc <- z$truth[nco == TRUE, code]
  o <- suppressWarnings(build_outcomes(z$dx, k, 5, always = nc)); m <- character()
  r <- withCallingHandlers(hitds3(k, o, "age", nc, n_seeds = 0), warning = function(x) { m <<- c(m, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_equal(any(grepl("Shrinkage may hide", m)), r$null_raw$omega > .05 && r$null$omega < r$null_raw$omega / 2)
})

test_that("derived columns follow their definitions", {
  r <- suppressWarnings(hitds3(co, oc, covs, nco = s$truth[nco == TRUE, code], n_seeds = 0)); e <- r$estimates
  expect_equal(e$matched_rate_diff_per_1000py, (e$psm_ev1 / e$psm_pt1 - e$psm_ev0 / e$psm_pt0) * 365250)
  k <- which(!is.na(e$cal_hr)); near <- ifelse(e$cal_hr[k] >= 1, e$cal_lcl[k], e$cal_ucl[k])
  expect_equal(e$e_value_ci[k], ifelse((e$cal_hr[k] - 1) * (near - 1) <= 0, 1, e_value(near, common = e$km_risk[k] > .15)))
  expect_false(is.unsorted(r$signals$cal_p)); n <- r$not_estimable; expect_false(is.unsorted(na.omit(n$harm_p)))
  expect_equal(n$iptw_hr, exp(e$iptw_beta[match(n$code, e$code)]))
  st <- r$stages; expect_equal(unname(st[c("psm_raw", "iptw_raw", "psm_shrunk", "iptw_shrunk", "both", "prioritized", "both_calibrations")]),
    c(sum(e$psm_raw_sig), sum(e$iptw_raw_sig), sum(e$psm_sig), sum(e$iptw_sig), sum(e$candidate), sum(e$prioritized), sum(e$both_calibrations)))
})

test_that("large but finite log hazard ratios are kept, up to 20", {
  # 400 against 1 event early on: log HR near 6
  n <- 3000; d <- data.table::data.table(id = 1:n, treat = rep(1:0, each = n / 2), x = rnorm(n), fu = 400L, index = 0L)
  dx <- data.table::data.table(id = c(1:400, n), date = as.Date(c(1:400, 1), origin = "1970-01-01"), code = "K10.1")
  a <- scr(d, build_outcomes(dx, d, 1), suppressWarnings(fit_ps(d, "x"))); b <- scr(d, build_outcomes(dx, d, 1), suppressWarnings(fit_ps(d, "x")), engine = "r")
  expect_gt(a$crude_beta, 5); expect_equal(a$crude_beta, b$crude_beta)
})

test_that("observation periods: rows with missing start are dropped with their end; bad ends stop", {
  a <- mini(); en <- data.table::data.table(id = c(1, 1, 2), date = as.Date(c(NA, "2016-01-01", "2016-01-01")), end_date = as.Date(c("2030-01-01", "2018-02-01", "2018-03-01")))
  expect_warning(z <- build_cohort(a$patients, a$rx, a$dx, en), "1 row"); expect_equal(z$fu, c(31, 59))
  for (bad in list(c(NA, "2018-03-01"), c("2015-01-01", "2018-03-01")))
    expect_error(build_cohort(a$patients, a$rx, a$dx, data.table::data.table(id = 1:2, date = as.Date("2016-01-01"), end_date = as.Date(bad))), "end_date")
})

test_that("thresholds must be numbers and a dead exclusion rule is reported", {
  s <- simulate_ehr(1500, 40, n_signals = 4, n_nco = 6, seed = 5)
  f <- function(...) build_cohort(s$patients, s$rx, s$dx, s$encounters, ...)
  expect_error(f(min_age = "18"), "min_age must be one number"); expect_error(f(washout = "365"), "washout must be")
  expect_error(f(min_age = c(18, 20)), "min_age"); expect_error(f(covariate_days = NA_real_), "covariate_days")
  w <- testthat::capture_warnings(f(exclude_dx_rx = list(t1d = c(dx = "^E10", rx = "Insuline"))))
  expect_match(w, "'t1d': no cohort patient has a prescription of class Insuline", all = FALSE)
})

test_that("the balance warning separates chance from real imbalance", {
  set.seed(4); n <- 4000
  co <- data.table::data.table(id = 1:n, treat = rep(1:0, n / 2), x = 0, z = rnorm(n), index = 0L, fu = 1000, sex = "F")
  co[, x := treat * 0.5 + rnorm(n)]
  dx <- data.table::data.table(id = 1:n, date = as.Date("1970-01-01") + sample(1:900, n, TRUE), code = rep(c("A01.0", "B01.0"), n / 2))
  o <- build_outcomes(dx, co, 10)
  ps <- suppressWarnings(fit_ps(co, "z")); ps2 <- suppressWarnings(fit_ps(co, "x"))
  w <- testthat::capture_warnings(r <- screen_outcomes(co, o, ps2, caliper = Inf))
  big <- sum(r$psm_smd >= pmax(.1, qnorm(1 - .025 / ncol(ps2$X)) * sqrt(2 / r$psm_pairs)))
  expect_gt(big, 0)
  expect_match(w, sprintf("PSM: largest SMD 0.10 or more in %d of 2 outcome\\(s\\), %d of them", sum(r$psm_smd >= .1), big), all = FALSE)
})
test_that("simulate_ehr refuses fewer than 4 signals", expect_error(simulate_ehr(100, 40, n_signals = 2), "4 or more"))

test_that("limits must be numbers and the code system survives them", {
  s <- simulate_ehr(1500, 40, n_signals = 4, n_nco = 6, seed = 5)
  co <- suppressWarnings(build_cohort(s$patients, s$rx, s$dx, s$encounters, code_system = "none"))
  expect_error(limit_followup(co, max_followup = "365"), "max_followup must be"); expect_error(limit_followup(co, lag = "3"), "lag must be")
  expect_identical(attr(limit_followup(co, 10), "code_system"), "none")
})

test_that("codes to keep are normalized like the diagnoses", {
  s <- simulate_ehr(1500, 40, n_signals = 4, n_nco = 6, seed = 5); co <- suppressWarnings(build_cohort(s$patients, s$rx, s$dx, s$encounters))
  o <- build_outcomes(s$dx, co, 1); n <- setNames(diff(o$ev_ptr), o$code); k <- names(which.min(n[grepl(".", names(n), fixed = TRUE)])); m <- n[[k]] + 1L
  expect_false(k %in% build_outcomes(s$dx, co, m)$code)
  expect_true(k %in% build_outcomes(s$dx, co, m, always = tolower(sub(".", "", k, fixed = TRUE)))$code)
})

test_that("calraw is the propagated calibration, with q values over the other outcomes only", {
  s <- simulate_ehr(3000, 150, n_signals = 6, n_nco = 32, seed = 2); co <- suppressWarnings(build_cohort(s$patients, s$rx, s$dx, s$encounters))
  nco <- s$truth[nco == TRUE, code]
  r <- suppressWarnings(hitds3(co, build_outcomes(s$dx, co, 5), c("age", "sex"), nco, n_seeds = 0)); e <- r$estimates
  a <- calibrate(e$psm_beta, e$psm_se, r$null_raw, propagate = TRUE)
  expect_equal(e$calraw_p, a$p); expect_equal(e$calraw_lcl, a$lcl)
  expect_false(isTRUE(all.equal(e$calraw_p, calibrate(e$psm_beta, e$psm_se, r$null_raw)$p)))
  expect_true(all(is.na(e[is_nco == TRUE, calraw_q]))); expect_equal(e[is_nco == FALSE, calraw_q], p.adjust(e[is_nco == FALSE, calraw_p], "BH"))
  expect_error(fit_null(c(.1, 0, -.1, .2), rep(.1, 4)), "at least 5")
})

test_that("the shrinkage hint has its documented limits", {
  f <- hitds3:::omega_lost
  expect_true(f(.049, .1)); expect_false(f(.051, .1)); expect_false(f(0, .05)); expect_true(f(0, .051))
})

test_that("from_omop reports a drug in two classes", {
  pe <- data.frame(person_id = 1, gender_concept_id = 8507, year_of_birth = 1950, month_of_birth = 1, day_of_birth = 1, race_concept_id = 0)
  de <- data.frame(person_id = 1, drug_concept_id = 7, drug_exposure_start_date = as.Date("2020-01-01"))
  cc <- data.frame(person_id = 1, condition_concept_id = 5, condition_start_date = as.Date("2020-02-01"))
  op <- data.frame(person_id = 1, observation_period_start_date = as.Date("2018-01-01"), observation_period_end_date = as.Date("2021-01-01"))
  expect_warning(from_omop(pe, de, cc, list(A = 7, B = 7), observation_period = op), "more than one class")
})

test_that("negative controls survive the excluded chapters, in memory and in DuckDB", {
  s <- simulate_ehr(1500, 40, n_signals = 4, n_nco = 6, seed = 5)
  s$dx <- rbind(s$dx, s$encounters[seq(1, .N, 9), .(id, code = "S93.401", date)], s$encounters[seq(1, .N, 7), .(id, code = "T78.2", date)], use.names = TRUE)
  co <- suppressWarnings(build_cohort(s$patients, s$rx, s$dx, s$encounters)); o <- build_outcomes(s$dx, co, 5)
  expect_false(any(c("S93.4", "T78.2") %in% o$code))
  o <- build_outcomes(s$dx, co, 5, always = "S934"); expect_true("S93.4" %in% o$code); expect_false("T78.2" %in% o$code)
  skip_if_not_installed("duckdb")
  con <- DBI::dbConnect(duckdb::duckdb()); on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  for (k in c("patients", "rx", "dx", "encounters")) DBI::dbWriteTable(con, k, as.data.frame(s[[k]]))
  z <- build_outcomes(ehr_db(con, "patients", "rx", "dx", "encounters"), co, 5, always = "S934")
  expect_identical(z$code, o$code); expect_equal(diff(z$ev_ptr), diff(o$ev_ptr))
})

test_that("an exclusion rule with one absent class of two is not called dead", {
  s <- simulate_ehr(1500, 40, n_signals = 4, n_nco = 6, seed = 5)
  w <- testthat::capture_warnings(build_cohort(s$patients, s$rx, s$dx, s$encounters, exclude_dx_rx = list(a = list(dx = "^I10", rx = c("SU", "None")))))
  expect_false(any(grepl("removes nobody", w)))
})

test_that("weighted SMDs that chance explains are not called imbalance", {
  set.seed(8); n <- 3000; p <- 20
  k <- vapply(1:12, function(i) {
    X <- matrix(rnorm(n * p), n, dimnames = list(NULL, paste0("x", 1:p))); a <- rbinom(n, 1, plogis(X %*% rep(1.8 / sqrt(p), p)))
    co <- data.table::data.table(id = 1:n, treat = a, index = 0L, fu = 1000, sex = "F", X)
    dx <- data.table::data.table(id = 1:n, date = as.Date("1970-01-01") + sample(1:900, n, TRUE), code = "A01.0")
    w <- testthat::capture_warnings(screen_outcomes(co, build_outcomes(dx, co, 10), fit_ps(co, paste0("x", 1:p)), trim = "none"))
    any(grepl("IPTW: largest SMD 0.10 or more in 1 of 1 outcome\\(s\\), 1 of them", w))
  }, NA)
  expect_lte(sum(k), 3)
})

test_that("both_calibrations needs the paper's rule and the calibration without shrinkage", {
  s <- simulate_ehr(3000, 150, n_signals = 8, n_nco = 32, seed = 2); co <- suppressWarnings(build_cohort(s$patients, s$rx, s$dx, s$encounters))
  r <- suppressWarnings(hitds3(co, build_outcomes(s$dx, co, 5), c("age", "sex"), s$truth[nco == TRUE, code], n_seeds = 0)); e <- r$estimates
  expect_identical(e$both_calibrations, e$prioritized & !is.na(e$calraw_lcl) & e$calraw_lcl > 1)
  expect_false(anyNA(e$both_calibrations)); expect_false(any(e[is_nco == TRUE, both_calibrations])); expect_true(any(e$both_calibrations))
  # imprecise controls with systematic error and a precise outcome: the two rules must differ
  set.seed(1); b <- rnorm(40, 0, .15) + rnorm(40, 0, .3); n0 <- fit_null(shrink_semibayes(b, rep(.3, 40))$beta, shrink_semibayes(b, rep(.3, 40))$se)
  sh <- shrink_semibayes(c(b, .2), c(rep(.3, 40), .06)); a <- calibrate(sh$beta[41], sh$se[41], n0); z <- calibrate(.2, .06, fit_null(b, rep(.3, 40)), propagate = TRUE)
  expect_gt(a$lcl, 1); expect_lt(z$lcl, 1)
})

test_that("the integration over omega stays exact with many negative controls", {
  for (n in c(40, 84, 300, 2000)) {
    set.seed(n); b <- rnorm(n, .05, .2); s <- rep(.01, n); nu <- fit_null(b, s)
    lpost <- function(o) vapply(o, function(o) { v <- s^2 + o^2; w <- sum(1 / v); d <- sum(b / v) / w; -.5 * sum(log(v) + (b - d)^2 / v) - .5 * log(w) }, 0)
    d <- mean(b); r <- nu$omega * exp(c(-10, 10) / sqrt(2 * n)); top <- lpost(nu$omega)      # equal s: delta | omega is centred at the mean
    f <- function(o, x) exp(lpost(o) - top) * pnorm(-(x - d) / sqrt(.05^2 + o^2 + (s[1]^2 + o^2) / n))
    I <- function(g) integrate(g, r[1], r[2], rel.tol = 1e-10, subdivisions = 1000)$value
    x <- c(.2, .4, .6); p <- vapply(x, function(x) 2 * I(function(o) f(o, x)), 0) / I(function(o) exp(lpost(o) - top))
    expect_equal(calibrate(x, .05, nu, TRUE)$p, p, tolerance = 1e-3)
  }
})

test_that("calibrate gives NA for standard errors that are not above 0", {
  set.seed(1); nu <- fit_null(rnorm(40, 0, .2), rep(.1, 40))
  for (pr in c(FALSE, TRUE)) {
    z <- calibrate(rep(.5, 5), c(.1, 0, -.1, NA, Inf), nu, pr); one <- calibrate(.5, .1, nu, pr)
    expect_equal(z[1], one); expect_true(all(is.na(as.matrix(z[2:5])))); expect_equal(nrow(z), 5)
  }
})
