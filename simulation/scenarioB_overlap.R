## =====================================================================
## Scenario B: cross-site patient overlap, continuous outcome
## (Figure 2, Supplementary Figure S2)
## What does overlap do to the coverage of confidence intervals, and to the
## estimates when the patients who attend several sites differ from the
## other patients?
##
##   Patients    N = 5000 distinct patients, K = 10 sites
##   Outcome     continuous (identity link); one mediator-outcome pair per patient-site
##               record. The records of a multi-site patient share X, A and the
##               patient effects u_M and u_Y, so they are correlated.
##   Overlap     on average P = 10%, 20%, 30%, 40% of patients attend 2 or 3 sites
##               (equally likely), drawn uniformly from the K sites; the others attend
##               one site
##   Dependence  patient i is multi-site with probability expit(c0 + c1 Z_i), with Z
##               standardized within the cohort and c0 solved in each replicate so
##               that the mean probability is P:
##     "random"    c1 = 0: the same probability for every patient
##     "mediator"  Z = the patient's mediator level, c1 = log(3)
##     "outcome"   Z = the patient's outcome level,  c1 = log(3)
##               In "mediator" and "outcome" the odds of being a multi-site patient
##               triple per SD of Z. The treatment effects are the same for every
##               patient in all cases, and both models stay correctly specified
##               for a patient counted once.
##   Settings    3 kinds of dependence x 4 overlap levels = 12;  B = 3000 replicates each
##   Analyses    every pair counted once (weight 1):
##                 Federated, unlinked   renewable pass (largest to smallest site), sandwich
##                                       clustered on the site record
##                 Pooled, unlinked      sandwich clustered on the site record
##                 Pooled, linked        sandwich clustered on the true patient
##               every patient counted once:
##                 Pooled, linked, patient-weighted
##                                       each pair weighted by 1 / (pairs of the patient
##                                       over all sites), clustered on the true patient
##   True effects  TE = 1.72, NDE = 1.00, NIE = 0.72, the same for every patient
##   Seeds       replicate b of dependence j (1 = random, 2 = mediator, 3 = outcome) at
##               level P uses 20000000 + 1000000 * j + 10000 * 100P + b
##
## With the identity link the federated and pooled unlinked analyses give the
## same estimates and standard errors; pooled linked has the same point
## estimates and a different (patient-clustered) variance.
## Site sizes are not fixed here: every patient-site record is at a site drawn
## uniformly, so the sites hold on average 575 records at 10% overlap and 800
## at 40% (5000 x (1 + 1.5 P) / 10).
##
## Output
##   results/scenarioB_summary.csv   bias, empirical SD, mean SE, RMSE and coverage by
##                                   setting, analysis and effect
##   replicates_B (in memory)        one row per replicate, analysis and effect; used by
##                                   scenario C and by figures/make_figures.R, and not
##                                   written to disk
##   The realised overlap and the difference between the federated and the pooled
##   unlinked estimates are printed.
## The strength of the dependence (odds ratio per SD) is varied at a fixed overlap
## in simulation/scenarioC_informative_overlap.R.
## Run from the repository root:  Rscript run_all.R scenarioB scenarioC figures
##   (or, in an R session:  source("simulation/scenarioB_overlap.R"))
## =====================================================================
source(file.path("R", "load_all.R"))
source(file.path("simulation", "overlap_common.R"))    # the four analyses and the output rows

SETTINGS <- list(overlap = c(0.10, 0.20, 0.30, 0.40), odds_ratio = 3,
                 N_unique = 5000, K = 10, B = get_B(3000))
DESIGN <- data.frame(setting    = c("random", "mediator", "outcome"),
                     depends_on = c("none",   "mediator", "outcome"), stringsAsFactors = FALSE)
N_CORES <- get_n_cores()
PAR     <- dgp_parameters("continuous")
TRUTH   <- true_effects_continuous(PAR)

one_replicate <- function(b, j, overlap) {
  set.seed(20000000 + 1000000 * j + 10000 * round(100 * overlap) + b)
  dat <- simulate_informative_overlap_network(
    SETTINGS$N_unique, SETTINGS$K, overlap, PAR,
    depends_on = DESIGN$depends_on[j], odds_ratio = SETTINGS$odds_ratio,
    R_min = 1, R_max = 1)
  cbind(setting = DESIGN$setting[j], overlap = overlap, sim = b,
        overlap_rows(dat, TRUTH), row.names = NULL)
}

cat(sprintf("Scenario B: %d settings, B = %d each, %d cores\n",
            nrow(DESIGN) * length(SETTINGS$overlap), SETTINGS$B, N_CORES))
grid <- expand.grid(overlap = SETTINGS$overlap, j = seq_len(nrow(DESIGN)))
raw  <- do.call(rbind, lapply(seq_len(nrow(grid)), function(g) {
  t0  <- Sys.time()
  out <- run_scenario(SETTINGS$B, function(b) one_replicate(b, grid$j[g], grid$overlap[g]), N_CORES)
  cat(sprintf("  dependence %-8s, overlap %2.0f%%: done in %.1f min\n",
              DESIGN$setting[grid$j[g]], 100 * grid$overlap[g], elapsed_min(t0)))
  out
}))

by <- c("setting", "overlap")
summary_tab   <- summarise_performance(raw, c(by, "method", "effect"))
agreement     <- compare_methods(raw, "Federated, unlinked", "Pooled, unlinked", by = by)
overlap_check <- overlap_check_table(raw, by)

save_result(summary_tab, "scenarioB_summary")
replicates_B <- raw          # kept in memory for scenario C and figures/make_figures.R
print(overlap_check, digits = 3)
print(agreement[, c(by, "effect", "n_compared", "max_abs_diff_est", "max_abs_diff_se")], digits = 3)
print(summary_tab[, c(by, "method", "effect", "n_rep", "n_failed", "n_nonconverged",
                      "bias", "mcse_bias", "se_over_sd", "coverage")], digits = 3)
