# Privacy-preserving causal mediation analysis using distributed EHR networks

Code for the simulation studies and simulation figures of the manuscript *Privacy-preserving
causal mediation analysis using distributed electronic health record networks*.

The code implements the federated natural-effect imputation (NEI) estimator. Both regression
models are fitted with sequential renewable estimating equations (Luo and Song, 2020): sites
are visited once, by default from the largest to the smallest, and pass on only a parameter
estimate and a cumulative information matrix. No step iterates across sites. The variance is
obtained afterwards in one aggregation round.

| Scenario (in the manuscript) | Outcome | Question | Script | Figures |
|---|---|---|---|---|
| A (Scenario 1) | continuous | Does the estimator, with its patient-clustered variance, estimate the natural effects without bias and with nominal coverage, with one mediator–outcome pair per patient and with repeated pairs? | `simulation/scenarioA_continuous.R` | 1, S1 |
| B (Scenario 2) | continuous | What does cross-site patient overlap of 10–40% do to the estimates and to the coverage of confidence intervals? | `simulation/scenarioB_overlap.R` | 2, S2 |
| C (Scenario 3) | continuous | How does the bias grow with the strength of the dependence of overlap on the mediator or the outcome? | `simulation/scenarioC_informative_overlap.R` | 3, S3 |
| D (Scenario 4) | binary, 10% events | With a logit link the renewable update is approximate. How close is the federated estimate to the pooled one and to the true effects, and how much does it depend on the order of the sites? | `simulation/scenarioD_binary.R` | 4 |

## Quick start

Requirements: R ≥ 4.1 with the packages `MASS`, `dplyr` and `ggplot2`.

```bash
Rscript install_packages.R                 # installs the packages that are missing
SIM_B=20 SIM_CORES=4 Rscript run_all.R     # quick test: 20 replicates per setting
Rscript run_all.R                          # full run: 3000 replicates per setting, all cores
Rscript run_all.R scenarioA                # selected parts only
```

Run everything from the repository root. The parts are `check`, `scenarioA`, `scenarioB`,
`scenarioC`, `scenarioD` and `figures`. In an interactive R session (e.g. RStudio), set the
working directory to the repository root and run
`Sys.setenv(SIM_CORES = "8"); source("run_all.R")`.

The scenarios and the figures run in one R session. Each scenario writes one table of summary
statistics to `results/` and leaves its replicates in memory (`replicates_A`, …,
`replicates_D`); the figures are drawn from these replicates, which are not written to disk.
The figures therefore need all four scenarios in the same session, and scenario C needs the
replicates of scenario B (it takes the odds ratios 1 and 3 from them).

`SIM_CORES` sets the number of cores (default: all cores of the machine) and `SIM_B` the
number of replicates per setting (default: 3000, as in the manuscript). The workers are
forked processes (`parallel::mclapply`); on Windows the code runs on one core.

The repository includes the summary tables of the full run in `results/` and its figures in
`figures/`. A new run overwrites these files. With a small `SIM_B` the figures are drawn but
are not meaningful (some values fall outside the fixed axis ranges).

Running time: the full run has 22 settings with 3000 replicates each. It is expected to take
about one hour on 50 cores (extrapolated from short runs) and several hours on a laptop.

## Repository structure

```
R/                              source code
  load_all.R                      loads everything below
  utils.R                         design matrices, canonical GLM links, coverage, Wilson interval
  renewable.R                     sequential renewable estimating equations and site ordering
  nei_estimator.R                 federated NEI estimator and its joint sandwich variance
  dgp.R                           data-generating processes
  truth.R                         true effects for the binary outcome
  simulation_tools.R              parallel replicates and summary statistics
simulation/                     one script per scenario (writes results/); overlap_common.R holds
                                the analyses shared by scenarios B and C
figures/make_figures.R          draws the figures from the replicates in memory
tests/check_estimator.R         numerical checks of the source code
run_all.R                       runs the checks, every scenario and the figures
install_packages.R              installs MASS, dplyr, ggplot2
results/                        one table of summary statistics per scenario (CSV)
```

## The estimator (`R/nei_estimator.R`)

`fit_federated_renewable_nei(batches, confounders, family, id_var, site_order, weight_var)`
takes a list of site data sets. Called with a list holding one pooled data set, the same
function gives the pooled (centralized) estimator.

1. **Outcome model**, `g{E(Y | A, M, C)} = α0 + αA A + αM M + αC'C` (no A×M term).
   Sites are ordered by decreasing number of patients. Site 1 solves its own score equation.
   Site k solves `U_k(α) − H_{1:k−1}(α − α̂_{k−1}) = 0` using only `α̂_{k−1}` and the
   cumulative information `H_{1:k−1}`. Newton steps run within a site, and no site is revisited.
2. **Local expansion.** The final `α̂` is broadcast. Each site creates an observed row
   (a = a* = A, Y† = Y) and a counterfactual row (a = 1 − A, a* = A,
   Y† = Ê(Y | A = 1 − A, M, C)) for every mediator–outcome pair.
3. **Natural effect model**, `g{E(Y† | a, a*, C)} = η0 + ηa a + ηa* a* + ηC'C`. It is fitted by a
   second renewable pass over the expanded data, in the same site order.
4. **Joint sandwich variance (one aggregation round).** The final `η̂` is broadcast. Each site
   computes the bread `A_k` and meat `B_k` of the stacked estimating equations at `(α̂, η̂)`,
   with scores summed within patient. The coordinator forms `A⁻¹ B A⁻ᵀ`. The off-diagonal
   block of the bread carries the uncertainty of `α̂` into the variance of `η̂`.

With `family = "gaussian"` (identity link), ηa, ηa* and ηa + ηa* are the NDE, NIE and TE, and
the federated estimate equals the pooled one exactly, for any site order. With
`family = "binomial"` (logit link), they are log odds ratios, and the federated estimate is an
approximation of the pooled one that depends on the site order.

`id_var` names the cluster of the sandwich variance, that is, the patient identifier available
to the analysis. `site_order` is `"largest_first"` (the default), `"smallest_first"`,
`"random"` or `"as_given"`. `weight_var` optionally names a column of row weights.

## Data-generating process (`R/dgp.R`)

| Component | Specification |
|---|---|
| Confounders (patient) | X = (X1, …, X10) ~ N(0, Σ), Σ_jl = 0.35^\|j−l\| |
| Treatment (patient) | A ~ Bernoulli(expit(−0.15 + X'β_A)), β_A = 0.55 × (0.8, −0.7, 0.6, −0.5, 0.4, −0.35, 0.3, −0.25, 0.2, −0.15) |
| Patient effects | u_M ~ N(0, 1.5²), u_Y ~ N(0, 1.5²), independent of each other and of (X, A) |
| Mediator (pair) | M = 0.3 + 0.9A + X'γ_M + u_M + e_M, e_M ~ N(0, 0.5²), γ_M = (0.55, −0.35, 0.25, 0.15, −0.10, 0.10, 0.05, −0.05, 0.05, −0.05) |
| Continuous outcome (pair) | Y = 0.5 + 1.0A + 0.8M + X'γ_Y + u_Y + e_Y, e_Y ~ N(0, 0.5²), γ_Y = (0.40, −0.25, 0.20, 0.10, −0.10, 0.10, 0.05, −0.05, 0.05, −0.05) |
| Binary outcome (pair) | Y ~ Bernoulli(expit(b0 + 0.5A + 0.5M + X'γ_Y)), b0 = −3.343 (10% events) |
| True effects, continuous | NDE = 1.00, NIE = 0.8 × 0.9 = 0.72, TE = 1.72 |
| True effects, binary | natural effects on the log odds ratio scale, by integration (below) |

The patient effects are independent of each other and of (X, A), so the outcome model is
correctly specified for E(Y | A, M, X). The repeated pairs of a patient share X, A, u_M and
u_Y, which gives an exchangeable within-patient correlation; the sandwich variance clusters on
the patient. The binary outcome has no u_Y, so that the logistic outcome model stays correctly
specified. The intercepts for 5% and 20% events are used by the code checks only.

### Designs

| | Scenario A | Scenarios B and C | Scenario D |
|---|---|---|---|
| Outcome | continuous | continuous | binary, 10% events |
| Patients | N = 5000 | N = 5000 distinct | N = 5000 |
| Sites K | 5, 10 | 10 | 5, 10 |
| Site sizes | fixed and unequal. K = 5: 2000, 1250, 1000, 500, 250. K = 10: 1500, 1000, 750, 500, 400, 300, 200, 150, 100, 100 | each patient-site record at a site drawn uniformly (575 to 800 records per site on average) | as scenario A |
| Pairs | 1 per patient, or R ~ Uniform{1, …, 5} per patient | 1 per patient-site record | 1 per patient |
| Cross-site overlap | none | B: on average P = 10%, 20%, 30%, 40% of patients attend 2 or 3 sites (equally likely). C: 20% | none |
| Settings | 2 × 2 = 4 | B: 3 × 4 = 12. C: 2 × 2 = 4 | 2 |
| Replicates | 3000 per setting | 3000 per setting | 3000 per setting |
| Analyses | pooled; federated (largest to smallest site); the federated estimate with three standard errors that leave out a part of the proposed variance | federated (largest to smallest site), unlinked; pooled, unlinked; pooled, linked; pooled, linked, patient-weighted | pooled; federated, largest to smallest site; federated, random site order; federated, eligible site first (not in the manuscript) |
| Seed of replicate b | 10000000 + 1000000 × s + b, setting s = 1, …, 4 | B: 20000000 + 1000000 × j + 10000 × 100P + b. C: 30000000 + 1000000 × j + 10000 × 10 × odds ratio + b | 1000000 × s + b, s = 1 (K = 5), 2 (K = 10) |

**Scenario A.** With the identity link the federated estimate and its standard error equal the
pooled ones for any site order (the script prints the largest absolute difference). The scenario therefore evaluates the imputation estimator and the
patient-clustered joint sandwich variance. To show what each part of that variance
contributes, the federated estimate is summarized with three further standard errors
(`nei_alternative_se` in `R/nei_estimator.R`); the point estimate is the same in all four:

- `Federated, SE without propagation`: the imputed responses are treated as fixed data, that
  is, the sandwich of the natural effect model alone, without the off-diagonal block of the
  bread that carries the uncertainty of `α̂`.
- `Federated, SE without patient clustering`: the joint sandwich with every mediator–outcome
  pair as its own cluster. With one pair per patient it equals the proposed standard error.
- `Federated, SE without either`: both.

**Scenario B.** Patient i attends 2 or 3 sites with probability expit(c0 + c1 Z_i), with Z
standardized within the cohort and c0 solved in each replicate so that the mean probability
is P. The treatment effects are the same for every patient.

- `random`: c1 = 0, so overlap is unrelated to the patient (Figure 2).
- `mediator`: Z is the patient's mediator level (its mean given treatment, confounders and
  u_M) and c1 = log(3): the odds of being a multi-site patient triple per SD.
- `outcome`: Z is the patient's outcome level (including the patient effect u_Y) and
  c1 = log(3).

The manuscript reports the `random` settings (Figures 2 and S2) and, as the odds ratio 3 of
scenario C, the `mediator` and `outcome` settings at 20% overlap. The `mediator` and `outcome`
settings at 10%, 30% and 40% overlap are additional settings whose results are in the table
but not in the manuscript.

The script prints the mean mediator and outcome of the records of multi-site and single-site
patients.

**Scenario C.** With the odds ratio fixed at 3, the bias of the unweighted analyses is not
monotone in the overlap share, because the share moves treated and untreated patients along
the selection curve at the same time. Scenario C therefore fixes the overlap at 20% and varies
the odds ratio per SD of Z (1.5 and 2). The odds ratios 1 (overlap unrelated to the patient)
and 3 at 20% overlap are settings of scenario B; the script adds their replicates from scenario
B, so that `scenarioC_summary.csv` holds the odds ratios 1, 1.5, 2 and 3. The manuscript and
Figures 3 and S3 report the odds ratios 1, 2 and 3; the odds ratio 1.5 is an additional setting
whose results are in the table only.

**Analyses of scenarios B and C.** The first three analyses give every pair the weight 1. The
unlinked ones cluster the sandwich on the site-specific record (`local_id`), as a federated
network must; the linked one clusters on the true patient (`global_id`). Federated and pooled
unlinked analyses are identical (identity link), and pooled linked shares their point
estimates by construction. The patient-weighted analysis gives each pair the weight
1 / (pairs of the patient over all sites), in both models, so that every patient counts once,
and clusters on the true patient; it needs record linkage.

**Scenario D, site orders.** Three federated analyses are fitted to every data set:

- *Largest to smallest site*: sites in decreasing size.
- *Random site order*: a random permutation of the sites. The script prints the number of fits
  that did not converge by size of the site that starts the pass.
- *Eligible site first*: not reported in the manuscript. The first site is drawn at random
  from the sites with at least 26 observations in the rarer outcome category, and the other
  sites follow in random order. It stays in the code because the random order above is drawn
  after it within each replicate; removing it would change the random numbers, and with them
  the published results of the random order.

The expected number of events is 200, 125, 100, 50 and 25 in the five sites of K = 5, and
150, 100, 75, 50, 40, 30, 20, 15, 10 and 10 in the ten sites of K = 10.

**Scenario D, true effects (`R/truth.R`).** The estimates are compared with the true natural
effects on the log odds ratio scale. For a patient with confounders x,
P{Y(a, M(a*)) = 1 | x} is the outcome model integrated over the mediator distribution under
a*; NDE(x) compares (a, a*) = (1, 0) with (0, 0) and NIE(x) compares (1, 1) with (1, 0), and
the true value is the average over patients. No model is fitted to obtain it. A logistic
outcome model and a logistic natural effect model are not exactly compatible, so the logit
natural effect model is a working model; the large-sample limit of its coefficients is
computed as well; the script prints the true effects, the limit and their difference, and the
column `true_value` of `scenarioD_summary.csv` holds the true effects.

## Output (`results/`)

One table of summary statistics per scenario. The replicates stay in memory and are not
written to disk.

- `scenarioA_summary.csv`, `scenarioB_summary.csv`, `scenarioC_summary.csv`,
  `scenarioD_summary.csv`: by setting, analysis and effect: number of fits summarized, failed
  and not converged; true value; bias and its Monte Carlo SE; empirical SD; mean SE; SE/SD;
  RMSE; coverage with its Monte Carlo SE and Wilson interval; mean CI width.

Further checks are printed while a scenario runs and are not saved: the difference between
federated and pooled estimates of the same data (all scenarios), the realised overlap
(scenarios B and C), and the true effects and the fits not converged by size of the first site
(scenario D).

**Fits that fail or do not converge.** A fit is summarized when it returns finite estimates
and standard errors and the Newton iterations of both renewable passes meet the tolerance
(10⁻⁸) at every site within the iteration limit. All other fits are counted in `n_failed` and
`n_nonconverged` for every setting and analysis, and are left out of the summaries. Such fits
occur in scenario D when a site with few events starts the renewable pass. The summaries of
the random site order are therefore conditional on convergence and should be read together
with its number of fits that did not converge.

## Figures (`figures/make_figures.R`)

| File | Content |
|---|---|
| `figure1_scenarioA.png` | continuous outcome: bias and coverage of the federated estimator |
| `figure2_scenarioB.png` | patient overlap unrelated to the patient: bias and coverage |
| `figure3_scenarioC.png` | informative overlap: bias by odds ratio |
| `figure4_scenarioD.png` | binary outcome: bias and coverage, pooled and two site orders |
| `figureS1_scenarioA.png` | standard errors that leave out a part of the proposed variance |
| `figureS2_scenarioB.png` | patient overlap unrelated to the patient: mean standard error over empirical SD |
| `figureS3_scenarioC.png` | informative overlap: coverage by odds ratio (the settings of Figure 3) |

## Reproducibility

Every replicate sets its own seed, so a run gives the same numbers whatever the number of
cores. Runs on different machines can give different simulated data for the same seed, because
`MASS::mvrnorm` relies on an eigendecomposition whose sign conventions depend on the
linear-algebra library; the results then agree within Monte Carlo error rather than digit for
digit. The tables in `results/` are from a run with R 4.4.0 on Linux (x86_64).

## Checks (`tests/check_estimator.R`)

The script compares the source code with independent computations and stops at the first
failure: pooled estimates against `stats::glm`; the bread of the joint sandwich against a
numerical derivative of the stacked estimating function; the patient-clustered meat and the
reported standard errors against a direct computation; federated against pooled estimates for
three site orders (equal under the identity link, close but not equal under the logit link);
weighted fits against fits to repeated rows; the standard errors that leave out a part of the
proposed variance against a closed-form computation; the true effects for the binary outcome
against a patient-by-patient numerical integration, and their rare-outcome limit; the binary
intercepts against the stated event rates; the fixed site sizes and the site orders against
direct counts; the patient weights of the overlap data; and the box plot summaries against a
direct computation.

## License

The code is released under the MIT License (see `LICENSE`).

## References

Luo L, Song PXK. Renewable estimation and incremental inference in generalized linear models
with streaming data sets. *J R Stat Soc B* 2020;82(1):69–97.

Steen J, Loeys T, Moerkerke B, Vansteelandt S. medflex: an R package for flexible mediation
analysis using natural effect models. *J Stat Softw* 2017;76(11):1–46.

Vansteelandt S, Bekaert M, Lange T. Imputation strategies for the estimation of natural direct
and indirect effects. *Epidemiol Methods* 2012;1(1):131–158.
