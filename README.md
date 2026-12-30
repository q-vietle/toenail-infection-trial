# Two treatments for toenail infection: a longitudinal binary outcome

Which conclusion does a trial support when two standard models of the same data disagree? The trial compared terbinafine and itraconazole at up to seven visits over about 12 months. With a straight-line trend, a population-averaged model (GEE) gives p = 0.15 for a difference between the treatments and a random-intercept model gives p = 0.04. The data do not follow a straight line, and with a slope that may change at month 6 the p-values are 0.39 and 0.21. The estimates favor terbinafine, but the evidence for a difference is weak.

## Data

The trial of [De Backer et al. (1998)](SOURCES.md) randomized 378 patients. The public file has 294 of them, and its documentation does not say why 84 are missing. The outcome is the separation of the nail plate from the nail bed (onycholysis), recorded as none or mild against moderate or severe.

<p align="center"><img src="outputs/figures/patients-1.png" width="760" alt="One row per patient and one column per visit for each treatment. In more than half of the rows the separation is never moderate or severe"></p>

At no visit did 163 of the 294 patients have moderate or severe separation, so most information about the treatments comes from the other 131. The last scheduled visit has 264 patients. It took place between month 10.5 and month 18.5, with a median of 12.2. The odds of not returning after a visit were similar with and without moderate or severe separation (odds ratio 0.71, 95% CI 0.26 to 1.94).

## Methods

- **Last visit:** shares by treatment with Newcombe intervals and Fisher's exact test, for all patients and for those with moderate or severe separation at the start. Each comparison is repeated with the last observation carried forward.
- **All visits:** a GEE with exchangeable correlation and a logistic model with a random intercept per patient, using the actual month of each visit. GEE describes the share of patients, and the random-intercept model describes the odds for one patient. [`marginal_prob()`](R/marginal_prob.R) averages the second over patients, which puts both on one scale.
- **Shape of the trend:** both models are fitted with a straight line in the log odds and with a slope that may change at month 6. The difference between treatments is tested with a Wald test for GEE and a likelihood ratio test for the random-intercept model.

## Results

### The last visit

| Moderate or severe | Terbinafine | Itraconazole | Difference (95% CI) | Fisher p |
|---|---:|---:|---:|---:|
| **All patients** | | | | |
| Seen at the visit | 6 of 131 (5%) | 14 of 133 (11%) | -5.9 points (-12.8 to 0.6) | 0.10 |
| Last observation carried forward | 8 of 148 (5%) | 17 of 146 (12%) | -6.2 points (-13.0 to 0.2) | 0.06 |
| **Moderate or severe at the start** | | | | |
| Seen at the visit | 3 of 49 (6%) | 9 of 51 (18%) | -11.5 points (-24.8 to 1.6) | 0.12 |
| Last observation carried forward | 5 of 55 (9%) | 12 of 54 (22%) | -13.1 points (-26.8 to 0.7) | 0.07 |

All four comparisons favor terbinafine, and every interval includes zero. Carrying the last observation forward assumes that the nail stayed as it was, which is a strong assumption for an outcome that improves over time.

In the 109 patients with moderate or severe separation at the start, the treatments are close until month 3 and then move apart:

<p align="center"><img src="outputs/figures/started-1.png" width="760" alt="Share still moderate or severe by scheduled month for patients with moderate or severe separation at the start. The treatments are close until month 3, then terbinafine is lower"></p>

### All visits

| Model with a straight line | Monthly odds ratio, itraconazole | Ratio of monthly odds ratios, terbinafine to itraconazole (95% CI) |
|---|---:|---:|
| GEE, population average | 0.84 | 0.93 (0.83 to 1.03) |
| Random intercept, one patient | 0.68 | 0.87 (0.76 to 1.00) |

The coefficients of the second model are expected to be larger in size, because patients differ widely (random-intercept standard deviation 4.0). On one scale the models are close: at month 6 on itraconazole the averaged second model gives 18.3%, and GEE gives 16.7%.

The straight line does not fit. The observed shares fall until month 6 and then level off, while the fitted curves keep falling:

<p align="center"><img src="outputs/figures/months-1.png" width="760" alt="Share with moderate or severe separation by scheduled month and treatment, with the straight-line GEE fit. The observed shares fall until month 6 and then stay level, while the fitted curves keep falling"></p>

| p for a different trend between treatments | Straight line | Slope may change at month 6 |
|---|---:|---:|
| GEE | 0.15 | 0.39 |
| Random intercept | 0.04 | 0.21 |

Letting the slope change improves the random-intercept model (AIC lower by 22), and the small p-value disappears. The result that looked significant depends on a trend that the data do not follow.

### Limitations

The 84 missing patients weaken the protection that randomization gives, and nothing in the file shows whether they differ between the treatments. The subgroup and the change of slope at month 6 were chosen after looking at the data. The rows for patients seen at the last visit assume that those who missed it resemble those who came. The file has no other baseline measurements to adjust for.

## Reproduce

R 4.5 with geepack, lme4, HSAUR3, ggplot2 and testthat. The data come with HSAUR3.

```sh
Rscript R/01_analysis.R
Rscript R/02_figures.R
Rscript tests/test_marginal_prob.R
```

[Last visit](outputs/tables/last_visit.csv) · [Models](outputs/tables/repeated_models.csv) · [Tests of the trend](outputs/tables/trend_tests.csv) · [Numbers on this page](outputs/readme_numbers.csv) · [Data source](SOURCES.md)
