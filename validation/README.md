# Validation

All data here are simulated by the author of hitds3. Nothing here says how the method performs on real patients.

Versions: hitds3 0.7.3 (the estimates are unchanged in 0.8.0), CohortMethod 6.0.3, EmpiricalCalibration 3.1.4, omock 0.7.0.9000 (commit db1d4c8).

## 1. CohortMethod (`cohortmethod/`)

Each dataset has 12,000 patients, 10 measured risk factors that drive both prescribing and disease, 40 negative controls, 104 conditions the drug does not affect, and 6 it does. Both tools received the same patients and outcomes and used 1:1 matching with a caliper of 0.2.

- **hidden**: a further risk factor is missing from the data
- **none**: no hidden risk factor
- **rare**: as *hidden*, but negative controls are rare and most other conditions common

False = share of the 104 unaffected conditions flagged as raised. Found = share of the 5 harmful effects flagged. Monte Carlo standard errors are in [`results/summary.csv`](cohortmethod/results/summary.csv).

| Rule | hidden: false / found | none: false / found | rare: false / found |
|---|---|---|---|
| Paper's rule | 2.8% / 94% | 1.1% / 100% | 6.0% / 97% |
| Paper's rule, only the 10 true risk factors as covariates | 2.7% / 92% | 0.7% / 100% | 10.8% / 95% |
| `both_calibrations` | 2.4% / 93% | 1.1% / 100% | 0.4% / 89% |
| `both_calibrations`, only the 10 true risk factors | 2.2% / 88% | 0.7% / 100% | 1.2% / 85% |
| CohortMethod, calibrated interval above 1 | 4.3% / 93% | 2.2% / 100% | 6.0% / 97% |
| CohortMethod, uncalibrated interval above 1 | 10.5% / 98% | 2.6% / 100% | 13.3% / 98% |

Datasets: 24 hidden, 12 none, 60 rare (24 for CohortMethod). Except where stated, both tools got the history of all 160 conditions as covariates. The mean difference in log hazard ratio between the tools was below 0.006 in each setting.

**Read this comparison with care**

- The paper's rule demands more than one interval: PSM and IPTW must agree. That alone lowers its error rate, so the table compares rules, not packages.
- CohortMethod ran with 1 cross-validation repeat instead of its default of 10, to save time. In 4 datasets rerun with 10, it flagged 44 conditions instead of 46.
- CohortMethod's stratification, variable-ratio matching and diagnostics were not used. Its own guidance is to drop analyses that fail diagnostics.
- One simulation design, by the author of one of the two tools.
- On 2 threads hitds3 took 3 to 9 seconds per dataset and CohortMethod 136 to 263. They do different amounts of work, so this is not a benchmark.

### Why does the paper's calibration flag too much when controls are rare?

[`decompose.R`](cohortmethod/decompose.R) changes one thing at a time. Shown is the share of the 100 common unaffected conditions whose calibrated lower limit is above 1, in the *rare* setting; the second number is for the 10 true risk factors as covariates.

| Calibration | False |
|---|---|
| Shrunk first, null taken as known (paper) | 7.5% / 11.9% |
| Not shrunk, null taken as known | 6.3% / 7.7% |
| Shrunk first, null uncertain | 1.1% / 3.3% |
| Not shrunk, null uncertain (`calraw_*`) | 0.4% / 1.2% |

Taking the null as known does most of the harm; shrinking first adds a little. In the *hidden* setting, where controls are common, the four differ by less than 1 percentage point.

## 2. omock (`omock/`)

[omock](https://github.com/ohdsi/omock) draws drugs and conditions independently, so every hazard ratio is 1. Seven conditions were then replaced with known effects. 120 datasets of 12,000 patients:

| True HR | PSM | IPTW | Prioritized |
|---|---|---|---|
| 1.5 | 1.51 | 1.51 | 117 of 120 |
| 2 (common) | 2.02 | 2.02 | 120 |
| 2 (rare) | 1.97 | 1.97 | 115 |
| 3 (common) | 3.02 | 3.01 | 120 |
| 3 (rare) | 3.02 | 2.99 | 120 |
| 0.5 | 0.51 | 0.51 | 0 |

The seventh condition occurs in treated patients only. It has no hazard ratio, and the pair test (`harm_q`) flagged it in all 119 datasets where it was screened. For unaffected conditions, 95% intervals covered 1 in 95% of cases, and 1.1 of 110 were prioritized per dataset (range 0 to 4). There is no confounding here, so this checks the arithmetic, not the method.

## Run it

```bash
RSCRIPT_OMOCK=/path/to/Rscript RSCRIPT_HITDS3=/path/to/Rscript validation/omock/run.sh
RSCRIPT_OHDSI=/path/to/Rscript RSCRIPT_HITDS3=/path/to/Rscript validation/cohortmethod/run.sh
```

The packages may live in one R installation or two. Set `JOBS` for parallel runs, and `N`, `N_HIDDEN`, `N_NONE` and `N_RARE` for fewer datasets. CohortMethod needs Java. The full comparison takes several hours; the stored results can be scored again with `Rscript summarise.R` and `Rscript decompose.R`.
