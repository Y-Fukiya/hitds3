# Simulate an OMOP CDM with measured confounding, optional hidden confounding, and known effects.
# Rscript simulate.R <seed> <patients> <out.duckdb> <hidden confounder 0/1> [rare]
# Conditions 1-10: risk factors. 11-50: negative controls. 51-150: no effect. 151-156: HR 1.5, 2, 2, 3, 3, 0.5.
# "rare": negative controls are rare and the other no-effect conditions common.
suppressMessages(library(data.table)); a <- commandArgs(TRUE); set.seed(as.integer(a[1])); n <- as.integer(a[2]); U1 <- as.numeric(a[4])
K <- 160L; NC <- 11:50; id <- 1:n
start <- as.IDate("2005-01-01") + sample(0:2000, n, TRUE); len <- 500 + round(rexp(n, 1 / 1500)); end <- pmin(start + len, as.IDate("2019-12-31"))
age <- runif(n, 20, 80); fem <- rbinom(n, 1, .5); u <- rbinom(n, 1, .3) * U1
rate <- exp(runif(K, log(.003), log(.04))); rate[1:10] <- .08                      # measured risk factors
if (length(a) > 4 && a[5] == "rare") { rate[11:50] <- exp(runif(40, log(.001), log(.003))); rate[51:150] <- exp(runif(100, log(.03), log(.08))) }
bx <- matrix(rnorm(K * 10, .1, .15), K); bx[1:10, ] <- 0; ba <- rnorm(K, .015, .01); bu <- rnorm(K, .15, .5)    # effects differ by condition
hr <- rep(1, K); hr[151:156] <- c(1.5, 2, 2, 3, 3, .5); rate[151:156] <- c(.02, .02, .005, .02, .005, .02)
idx <- start + 366L + floor(runif(n) * pmax(1, as.integer(end - start) - 400)); ok <- end - idx > 0
# risk factors before the index date
z <- matrix(rbinom(n * 10, 1, 1 - exp(-.08 * as.integer(idx - start) / 365.25)), n)
trt <- rbinom(n, 1, plogis(-.9 + z %*% rep(.45, 10) - .35 * .45 * 10 * .5 + .01 * (age - 50) + 1.2 * (u - .3 * U1)))
ev <- list()
for (k in 1:K) {
  lp <- log(rate[k]) + (if (k > 10) z %*% bx[k, ] else 0) + ba[k] * (age - 50) + bu[k] * u
  if (k <= 10) { w <- z[, k] == 1; ev[[length(ev) + 1L]] <- data.table(p = id[w], k, d = idx[w] - 1L - floor(runif(sum(w)) * as.integer(idx - start)[w])) }
  else { t0 <- rexp(n, exp(log(rate[k]) + ba[k] * (age - 50) + bu[k] * u)) * 365.25; w <- t0 < as.integer(idx - start); ev[[length(ev) + 1L]] <- data.table(p = id[w], k, d = start[w] + floor(t0[w])) }
  t1 <- ceiling(rexp(n, exp(lp) * ifelse(trt == 1, hr[k], 1)) * 365.25); w <- t1 <= as.integer(end - idx); ev[[length(ev) + 1L]] <- data.table(p = id[w], k, d = idx[w] + t1[w])
}
ev <- rbindlist(ev); by <- 2010L; Y <- year(idx) - floor(age)
person <- data.frame(person_id = id, gender_concept_id = ifelse(fem == 1, 8532L, 8507L), year_of_birth = as.integer(Y), month_of_birth = 1L, day_of_birth = 1L, birth_datetime = as.POSIXct(NA), race_concept_id = 0L, ethnicity_concept_id = 0L)
op <- data.frame(observation_period_id = id, person_id = id, observation_period_start_date = as.Date(start), observation_period_end_date = as.Date(end), period_type_concept_id = 0L)
de <- data.frame(drug_exposure_id = id, person_id = id, drug_concept_id = ifelse(trt == 1, 1001L, 2001L), drug_exposure_start_date = as.Date(idx), drug_exposure_end_date = as.Date(idx + 30L), drug_type_concept_id = 0L)
co <- data.frame(condition_occurrence_id = seq_len(nrow(ev)), person_id = ev$p, condition_concept_id = 900000L + ev$k, condition_start_date = as.Date(ev$d), condition_end_date = as.Date(ev$d), condition_type_concept_id = 0L)
cc <- c(1001L, 2001L, 900000L + 1:K, 8507L, 8532L)
concept <- data.frame(concept_id = cc, concept_name = c("DrugA", "DrugB", paste("Condition", 1:K), "MALE", "FEMALE"), domain_id = c("Drug", "Drug", rep("Condition", K), "Gender", "Gender"), vocabulary_id = c("RxNorm", "RxNorm", rep("SNOMED", K), "Gender", "Gender"),
  concept_class_id = "x", standard_concept = "S", concept_code = as.character(cc), valid_start_date = as.Date("1970-01-01"), valid_end_date = as.Date("2099-12-31"), invalid_reason = NA_character_)
anc <- data.frame(ancestor_concept_id = cc, descendant_concept_id = cc, min_levels_of_separation = 0L, max_levels_of_separation = 0L)
cohort <- data.frame(cohort_definition_id = c(ifelse(trt == 1, 1L, 2L), 900000L + ev$k), subject_id = c(id, ev$p), cohort_start_date = as.Date(c(idx, ev$d)), cohort_end_date = as.Date(c(end, ev$d)))
con <- DBI::dbConnect(duckdb::duckdb(), a[3]); L <- list(person = person, observation_period = op, drug_exposure = de, condition_occurrence = co, concept = concept, concept_ancestor = anc, cohort = cohort)
L$cdm_source <- data.frame(cdm_source_name = "sim", cdm_version = "5.4", vocabulary_version = "x"); L$death <- data.frame(person_id = integer(), death_date = as.Date(character()))
for (k in names(L)) DBI::dbWriteTable(con, k, L[[k]]); DBI::dbDisconnect(con, shutdown = TRUE); cat("ok", nrow(ev), mean(trt), "\n")
