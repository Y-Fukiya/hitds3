# Build an OMOP CDM with omock (drugs and conditions unrelated by construction), then plant known effects.
# Rscript make_omock.R <seed> <patients> <out.duckdb> <plant 0/1>
suppressMessages({library(omock); library(dplyr)})
a <- commandArgs(TRUE); seed <- as.integer(a[1]); n <- as.integer(a[2]); out <- a[3]; plant <- a[4] == "1"
ing <- c(DrugA = 1000L, DrugB = 2000L, DrugC = 3000L, CoX = 4000L, CoY = 5000L)      # ingredients; exposures use two products each
kid <- as.vector(rbind(ing + 1L, ing + 2L)); cond <- 900000L + 1:160
concept <- tibble(concept_id = c(ing, kid, cond), concept_name = c(names(ing), paste("Product", kid), paste("Condition", 1:160)),
  domain_id = c(rep("Drug", 15), rep("Condition", 160)), vocabulary_id = c(rep("RxNorm", 15), rep("SNOMED", 160)), concept_class_id = "x",
  standard_concept = c(rep("C", 5), rep("S", 170)), concept_code = as.character(c(ing, kid, cond)),
  valid_start_date = as.Date("1970-01-01"), valid_end_date = as.Date("2099-12-31"), invalid_reason = NA_character_)
anc <- tibble(ancestor_concept_id = c(ing, rep(ing, each = 2)), descendant_concept_id = c(ing, kid), min_levels_of_separation = 0L, max_levels_of_separation = 1L)
cdm <- suppressMessages(suppressWarnings(mockCdmReference() |> mockVocabularyTables(concept = concept, conceptAncestor = anc, conceptSet = NULL) |>
  mockPerson(nPerson = n, seed = seed) |> mockObservationPeriod(seed = seed + 1L) |> mockDrugExposure(recordPerson = .3, seed = seed + 2L) |>
  mockConditionOccurrence(recordPerson = 24, seed = seed + 3L) |> mockDeath(recordPerson = .1, seed = seed + 4L)))
t <- lapply(c("person", "observation_period", "drug_exposure", "condition_occurrence", "death", "concept", "concept_ancestor"), function(k) as.data.frame(cdm[[k]]))
names(t) <- c("person", "observation_period", "drug_exposure", "condition_occurrence", "death", "concept", "concept_ancestor")
if (plant) {                                                       # conditions 151-157 get a known rate
  set.seed(seed + 9L); hr <- c(1.5, 2, 2, 3, 3, .5); base <- c(.02, .02, .005, .02, .005, .02)
  op <- t$observation_period |> group_by(person_id) |> slice(1) |> ungroup()
  ix <- t$drug_exposure |> filter(drug_concept_id < 4000) |> transmute(person_id, d = as.Date(drug_exposure_start_date), trt = drug_concept_id < 2000) |>
    filter(d >= as.Date("1970-01-01")) |> arrange(person_id, d) |> group_by(person_id) |> slice(1) |> ungroup() |> inner_join(op, by = "person_id")
  add <- bind_rows(lapply(1:6, function(k) ix |> mutate(d = d + ceiling(rexp(n(), base[k] * ifelse(trt, hr[k], 1)) * 365.25)) |> filter(d <= observation_period_end_date) |> transmute(person_id, c = 900150L + k, d)),
    ix |> filter(trt) |> slice_sample(n = 40) |> mutate(d = d + 1L) |> filter(d <= observation_period_end_date) |> transmute(person_id, c = 900157L, d))
  co <- t$condition_occurrence |> filter(!condition_concept_id %in% 900151:900157); r <- co[rep(1, nrow(add)), ]
  r$condition_occurrence_id <- max(co$condition_occurrence_id) + seq_len(nrow(add)); r$person_id <- add$person_id; r$condition_concept_id <- add$c; r$condition_start_date <- add$d; r$condition_end_date <- add$d
  t$condition_occurrence <- bind_rows(co, r)
}
if (file.exists(out)) stop(out, " exists"); con <- DBI::dbConnect(duckdb::duckdb(), out)
for (k in names(t)) DBI::dbWriteTable(con, k, t[[k]]); DBI::dbDisconnect(con, shutdown = TRUE)
cat(seed, vapply(t, nrow, 0L), "\n")
