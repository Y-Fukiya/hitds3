# Rscript fit_cohortmethod.R <cdm.duckdb> <out.csv> [cvRepetitions]   PS from all condition history, 1:1 matching, Cox
suppressMessages({library(CohortMethod); library(dplyr)}); a <- commandArgs(TRUE); f <- tempfile("cm"); dir.create(f); options(andromedaTempFolder = tempfile("an")); dir.create(getOption("andromedaTempFolder"))
cd <- DatabaseConnector::createConnectionDetails(dbms = "duckdb", server = a[1]); t0 <- proc.time()[[3]]
cov <- FeatureExtraction::createCovariateSettings(useDemographicsGender = TRUE, useDemographicsAge = TRUE, useConditionOccurrenceAnyTimePrior = TRUE, endDays = -1)
oc <- lapply(900001:900160, function(o) { nc <- o %in% 900011:900050; createOutcome(outcomeId = o, outcomeOfInterest = !nc, trueEffectSize = if (nc) 1 else NA) })
an <- createCmAnalysis(1, "PS 1:1", createGetDbCohortMethodDataArgs(washoutPeriod = 365, restrictToCommonPeriod = FALSE, covariateSettings = cov),
  createCreateStudyPopulationArgs(riskWindowStart = 1, endAnchor = "cohort end"), createCreatePsArgs(control = Cyclops::createControl(noiseLevel = "silent", cvType = "auto", seed = 1, resetCoefficients = TRUE, tolerance = 2e-7, cvRepetitions = if (length(a) > 2) as.integer(a[3]) else 1L, startingVariance = .01)), matchOnPsArgs = createMatchOnPsArgs(maxRatio = 1),
  computeSharedCovariateBalanceArgs = createComputeCovariateBalanceArgs(), fitOutcomeModelArgs = createFitOutcomeModelArgs("cox", stratified = FALSE))
r <- runCmAnalyses(cd, "main", exposureDatabaseSchema = "main", exposureTable = "cohort", outcomeDatabaseSchema = "main", outcomeTable = "cohort", outputFolder = f, multiThreadingSettings = createMultiThreadingSettings(createPsThreads = 1, psCvThreads = 2, createStudyPopThreads = 2, trimMatchStratifyThreads = 2, fitOutcomeModelThreads = 2),
  cmAnalysesSpecifications = createCmAnalysesSpecifications(cmAnalysisList = list(an), targetComparatorOutcomesList = list(createTargetComparatorOutcomes(1, 2, oc, excludedCovariateConceptIds = c(1001, 2001)))))
s <- getResultsSummary(f); s$sec <- proc.time()[[3]] - t0; write.csv(s, a[2], row.names = FALSE)
