# hitds3

[日本語](README.ja.md)

An **unofficial** R and Rust implementation of HiT-DS3, a method that screens many diagnoses at once for possible drug safety signals (Dai et al. 2026, *iScience*, [doi:10.1016/j.isci.2026.118506](https://doi.org/10.1016/j.isci.2026.118506)). It was written independently and is not affiliated with the authors, whose own code is at [Throwfox/HiT-DS3](https://github.com/Throwfox/HiT-DS3).

> **Experimental.** It has been tested on simulated and demo data only, never on real clinical data. Do not use it for patient care, regulatory reporting, or conclusions about drug safety. Much of the code and testing was done with AI tools (Claude and Codex), and no outside expert has reviewed it.

## What it does

It compares new users of one drug with new users of a similar drug. For every diagnosis code it matches and weights patients on a propensity score, fits Cox models, shrinks the estimates, and calibrates them against negative controls (diagnoses the drug should not affect).

A result is a **candidate for follow-up, not evidence of harm**. The paper's rule (`prioritized`) does not control the false discovery rate, and an empty list does not mean that a drug is safe.

## What this version adds

The paper's calibration treats the systematic error estimated from negative controls as if it were known exactly. When the controls are rare, it is not, and too many outcomes are flagged. The column `both_calibrations` also requires a second calibration to agree, one that allows for this uncertainty and does not shrink the estimates first.

The problem itself is known. The OHDSI package [EmpiricalCalibration](https://github.com/OHDSI/EmpiricalCalibration) reports a credible interval around each calibrated P value for this reason, while the P value and the confidence limits stay at the median. hitds3 averages over the uncertainty instead, so one interval already includes it.

In simulated data with rare negative controls, 60 datasets of 12,000 patients:

| Rule | No-effect outcomes flagged | Real effects found |
|---|---|---|
| Paper's rule | 6.0–10.8% | 95–97% |
| `both_calibrations` | 0.4–1.2% | 85–89% |

The ranges cover two sets of propensity score covariates: all 160 conditions, or only the 10 true risk factors. Most of the gain comes from allowing for the uncertainty, less from not shrinking first ([details](validation/README.md)). The added rule misses more real effects. It does not help against chance findings, and when there is no systematic error it changes almost nothing.

Other additions: matching repeated over 20 seeds, a test for outcomes seen in the treated arm only, balance for every outcome, and direct reading of OMOP CDM data in DuckDB.

## Compared with CohortMethod

[CohortMethod](https://github.com/OHDSI/CohortMethod) is the established OHDSI package, and far more complete. On the same simulated data the two gave nearly the same hazard ratios on average, and similar error rates. See [validation/](validation/README.md) for the numbers and their limits. For a serious study, start with CohortMethod.

## Install

You need R 4.1 or later and Rust 1.70 or later (`cargo`). Linux and macOS only.

```r
remotes::install_github("Y-Fukiya/hitds3")
```

## Try it

```r
library(hitds3)
s <- simulate_ehr(n = 8000, n_codes = 800, n_signals = 20, n_nco = 50, seed = 1)
cohort <- build_cohort(s$patients, s$rx, s$dx, s$encounters,
                       covariate_dx = s$covariate_dx, covariate_rx = s$covariate_rx)
nco <- s$truth[nco == TRUE, code]
outcomes <- build_outcomes(s$dx, cohort, min_events = 10, always = nco)
fit <- hitds3(cohort, outcomes, c("age", "sex", names(s$covariate_dx), names(s$covariate_rx)), nco = nco)
fit
```

[`workflow/`](workflow/README.md) is a `targets` project that is set up through configuration files and writes a report. The report and that README are in Japanese; [`docs/example_report.html`](docs/example_report.html) is an example made from `omock` data (download it to view it). In that example, 4 of the 9 prioritized signals are false, and all 4 also pass `both_calibrations`.

## Known limits

- Hidden confounding stays unless the negative controls share it. The choice of controls needs clinical judgment.
- Patients stay in the group of their first drug, even after stopping or switching.
- If follow-up ends at the last visit, groups with different visit frequency are compared unfairly. Use known observation periods where you can.
- No code lists are included, so you supply the codes. The paper's 84 negative controls are in its Table S3 (on [PubMed Central](https://pmc.ncbi.nlm.nih.gov/articles/PMC13915000)); see its supplement for the rest.
- Default settings follow the paper and skip ICD-10-CM chapters S, T and V–Z, which include fractures and anaphylaxis. Change `exclude` to screen them.

The [Japanese README](README.ja.md) documents every choice that the paper leaves open.

## Cite

Cite the original paper first. `CITATION.cff` has the details for both. Released under the [MIT license](LICENSE.md).
