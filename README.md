# Two treatments for toenail infection: a longitudinal binary outcome

Which conclusion does a trial support when two standard models of the same data disagree? In a randomized trial of terbinafine and itraconazole, 294 patients had up to seven visits over 12 months ([De Backer et al., 1998](SOURCES.md)). The outcome is a moderate or severe infection. A population-averaged model (GEE) gives p = 0.15 for the difference between treatments and a random-intercept model gives p = 0.04. They answer different questions, and both assume a trend that the data do not follow. The estimates favor terbinafine, and the evidence for a difference is weak to moderate.

Methods: GEE, logistic mixed model, averaging over random effects, Newcombe intervals, Fisher's exact test. R.

## The data

<p align="center"><img src="outputs/figures/patients-1.png" width="760" alt="One row per patient and one column per visit for each treatment. In more than half of the rows the infection is never moderate or severe"></p>

At no visit did 163 of the 294 patients have a moderate or severe infection. Most information about the treatments comes from the other 131. Attendance is high, with 264 patients at the last scheduled visit. The odds of not returning after a visit were similar with and without a moderate or severe infection (odds ratio 0.71, 95% CI 0.26 to 1.94).

## Two models

| Model | Monthly odds ratio, itraconazole | Ratio of monthly odds ratios, terbinafine to itraconazole | p |
|---|---:|---:|---:|
| GEE, population average | 0.84 | 0.93 (95% CI 0.83 to 1.03) | 0.15 |
| Random intercept, one patient | 0.68 | 0.87 (95% CI 0.76 to 1.00) | 0.04 |

The two rows estimate different quantities. GEE describes how the share of patients with an infection changes. The random-intercept model describes how the odds change for one patient, and with a random-intercept standard deviation of 4.0 its coefficients are expected to be larger in size. To compare them on one scale, [`marginal_prob()`](R/marginal_prob.R) averages the second model over patients. At month 6 on itraconazole it gives 18.3%, and GEE gives 16.7%.

Both models assume a constant change in log odds per month. The next check is whether the data support that.

<p align="center"><img src="outputs/figures/months-1.png" width="760" alt="Share with a moderate or severe infection by month and treatment, with the GEE fit. The observed shares fall until month 6 and then stay level, while the fitted curves keep falling"></p>

The observed shares fall quickly until month 6 and then level off, while the fitted curves keep falling. The monthly odds ratios are therefore averages over a fast early phase and a flat later one.

## Month 12

A comparison at one time point does not need that assumption. Among the 109 patients with a moderate or severe infection at the first visit, before treatment, the groups separate after month 3.

<p align="center"><img src="outputs/figures/started-1.png" width="760" alt="Share still moderate or severe by month for patients with a moderate or severe infection at the start. The treatments are close until month 3, then terbinafine is lower"></p>

| Still moderate or severe | Terbinafine | Itraconazole | Difference (95% CI) | Fisher p |
|---|---:|---:|---:|---:|
| Observed at the last scheduled visit | 3 of 49 (6%) | 9 of 51 (18%) | -11.5 points (-24.8 to 1.6) | 0.12 |
| Last observation carried forward | 5 of 55 (9%) | 12 of 54 (22%) | -13.1 points (-26.8 to 0.7) | 0.07 |

The first row uses patients seen at the visit. The second also includes those who stopped earlier and assumes that their infection stayed as it was, which is a strong assumption for an outcome that improves over time. Both point in the same direction, and neither is conclusive.

## Limits

The subgroup of 109 patients and the comparison at month 12 were chosen after looking at the data. The observed-case row assumes that patients who missed the visit resemble those who came. The public file has no other baseline measurements to adjust for.

## Reproduce

R 4.5 with geepack, lme4, HSAUR3, ggplot2 and testthat. The data come with HSAUR3.

```sh
Rscript R/01_analysis.R
Rscript R/02_figures.R
Rscript tests/test_marginal_prob.R
```

[Models](outputs/tables/repeated_models.csv) · [Month 12](outputs/tables/month12.csv) · [Every number on this page](outputs/readme_numbers.csv) · [Data source](SOURCES.md)

This analysis was part of [assessment-scoring](https://github.com/q-vietle/assessment-scoring) until December 26, 2026. Its earlier commits are there.
