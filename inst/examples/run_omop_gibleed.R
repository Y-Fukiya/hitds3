# OMOPデモデータ（OHDSI Eunomia GiBleed）で、セレコキシブ対ジクロフェナクを通しで解析する。
# 使い方: Rscript run_omop_gibleed.R <GiBleedのCSVフォルダ>
# データ: https://github.com/OHDSI/EunomiaDatasets （datasets/GiBleed/GiBleed_5.3.zip）
library(hitds3); library(data.table)
dir <- commandArgs(TRUE)[1]
rd <- function(x) fread(file.path(dir, paste0(x, ".csv")))
concept <- rd("CONCEPT"); setnames(concept, tolower(names(concept)))

x <- from_omop(rd("PERSON"), rd("DRUG_EXPOSURE"), rd("CONDITION_OCCURRENCE"),
               drug_classes = list(Celecoxib = 1118084, Diclofenac = 1124300),
               observation_period = rd("OBSERVATION_PERIOD"))
# このデータの消化性潰瘍は開始の1年より前に記録されているので、既往は全期間から拾う
cov <- c(peptic_ulcer = 4027663, chronic_sinusitis = 257012, bronchitis = 260139, otitis = 372328,
         sinusitis_viral = 40481087, pharyngitis_viral = 4112343, strep = 28060)
co <- build_cohort(x$patients, x$rx, x$dx, x$encounters, treated = "Celecoxib", comparator = "Diclofenac",
                   study_start = "1900-01-01", study_end = "2019-12-31", code_system = "none",
                   include_dx = NULL, exclude_dx = NULL, exclude_dx_rx = NULL,
                   covariate_days = Inf, covariate_dx = setNames(sprintf("^%s$", cov), names(cov)))
print(attr(co, "attrition")); print(co[, .N, treat])
oc <- build_outcomes(x$dx, co, min_events = 10)
# 動作確認用の陰性対照: 外傷。デモデータなので臨床的に選んだものではない
injury <- concept[grepl("sprain|fracture|laceration|burn|concussion|whiplash|injury|rupture", concept_name, ignore.case = TRUE), concept_id]
fit <- hitds3(co, oc, c("age", "sex", "race", names(cov)), nco = intersect(injury, oc$code))
print(fit)
g <- fit$estimates[code == "192671"]
ci <- function(b, s) sprintf("%.2f (%.2f-%.2f)", exp(b), exp(b - 1.96 * s), exp(b + 1.96 * s))
print(g[, .(GI_bleeding = n_events, crude = ci(crude_beta, crude_se), IPTW = ci(iptw_beta, iptw_se),
            PSM = ci(psm_beta, psm_se), PSM_calibrated = sprintf("%.2f (%.2f-%.2f)", cal_hr, cal_lcl, cal_ucl),
            PSM_seeds = sprintf("%.2f (%.2f-%.2f)", psm_hr_mean, psm_hr_min, psm_hr_max), psm_smd = round(psm_smd, 3), iptw_smd = round(iptw_smd, 3))])
