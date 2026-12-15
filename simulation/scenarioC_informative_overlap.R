## =====================================================================
## Scenario C: informative cross-site patient overlap (Figure 3, Supplementary Figure S3)
## How large is the bias of the analyses that count every pair once when
## the patients who attend several sites are selected more or less strongly
## on their mediator or outcome level?
##
## Design as scenario B (simulation/scenarioB_overlap.R): N = 5000 distinct
## patients, K = 10 sites, continuous outcome, one pair per patient-site
## record, the same four analyses. Here the overlap is fixed and the
## strength of the dependence is varied:
##
##   Overlap     on average 20% of patients attend 2 or 3 sites
##   Dependence  patient i is multi-site with probability expit(c0 + c1 Z_i), with Z
##               the standardized mediator level ("mediator") or outcome level
##               ("outcome") and c0 solved in each replicate so that the mean
##               probability is 20%
##   Strength    odds ratio per SD of Z, exp(c1) = 1.5 or 2
##   Settings    2 kinds of dependence x 2 odds ratios = 4;  B = 3000 replicates each
##   Seeds       replicate b of dependence j (2 = mediator, 3 = outcome, as in scenario B)
##               with odds ratio r uses 30000000 + 1000000 * j + 10000 * (10 r) + b
##
## The odds ratios 1 (overlap unrelated to the patient) and 3 at 20% overlap are
## settings of scenario B (random, mediator and outcome at 20% overlap). Their
## replicates are taken from scenario B (replicates_B, in memory), so that every
## odds ratio from 1 to 3 is in one table; the "random" setting is the odds
## ratio 1 of both kinds of dependence. Run scenario B first, in the same R session.
##
## Why the strength and not the overlap share is varied: with a fixed odds
## ratio, the bias of the unweighted analyses is not monotone in the overlap
## share (scenario B: largest at 10%, near zero at 40%), because the share moves
## treated and untreated patients along the selection curve at the same
## time. At a fixed share the bias grows with the odds ratio.
##
## Output
##   results/scenarioC_summary.csv   bias, empirical SD, mean SE, RMSE and coverage by
##                                   setting, odds ratio, analysis and effect
##   replicates_C (in memory)        one row per replicate, analysis and effect; used by
##                                   figures/make_figures.R and not written to disk
## Run from the repository root:  Rscript run_all.R scenarioB scenarioC figures
##   (or, in an R session, after scenario B:  source("simulation/scenarioC_informative_overlap.R"))
## =====================================================================
source(file.path("R", "load_all.R"))
source(file.path("simulation", "overlap_common.R"))    # the four analyses and the output rows

SETTINGS <- list(overlap = 0.20, odds_ratio = c(1.5, 2),
                 N_unique = 5000, K = 10, B = get_B(3000))
DESIGN <- data.frame(j = c(2, 3), setting = c("mediator", "outcome"), stringsAsFactors = FALSE)
N_CORES <- get_n_cores()
PAR     <- dgp_parameters("continuous")
TRUTH   <- true_effects_continuous(PAR)

one_replicate <- function(b, d, odds_ratio) {
  set.seed(30000000 + 1000000 * DESIGN$j[d] + 10000 * round(10 * odds_ratio) + b)
  dat <- simulate_informative_overlap_network(
    SETTINGS$N_unique, SETTINGS$K, SETTINGS$overlap, PAR,
    depends_on = DESIGN$setting[d], odds_ratio = odds_ratio, R_min = 1, R_max = 1)
  cbind(setting = DESIGN$setting[d], odds_ratio = odds_ratio, overlap = SETTINGS$overlap,
        sim = b, overlap_rows(dat, TRUTH), row.names = NULL)
}

grid <- expand.grid(odds_ratio = SETTINGS$odds_ratio, d = seq_len(nrow(DESIGN)))
cat(sprintf("Scenario C: %d settings, B = %d each, %d cores\n", nrow(grid), SETTINGS$B, N_CORES))
raw <- do.call(rbind, lapply(seq_len(nrow(grid)), function(g) {
  t0  <- Sys.time()
  out <- run_scenario(SETTINGS$B, function(b) one_replicate(b, grid$d[g], grid$odds_ratio[g]), N_CORES)
  cat(sprintf("  dependence %-8s, odds ratio %.1f: done in %.1f min\n",
              DESIGN$setting[grid$d[g]], grid$odds_ratio[g], elapsed_min(t0)))
  out
}))

## ---- the odds ratios 1 and 3 at the same overlap, from the replicates of scenario B ----
## Replicates of scenario B at 20% overlap, relabelled: the "random" setting is the
## odds ratio 1 of both kinds of dependence, and the setting with the same dependence
## is the odds ratio 3.
from_scenario_B <- function(raw_B, columns) {
  x <- raw_B[abs(raw_B$overlap - SETTINGS$overlap) < 1e-9, ]
  pick <- function(from, setting, odds_ratio) {
    r <- x[x$setting == from, ]
    if (!nrow(r)) stop("the replicates of scenario B hold no '", from, "' setting at ",
                       100 * SETTINGS$overlap, "% overlap")
    r$setting <- setting; r$odds_ratio <- odds_ratio
    r[, columns]
  }
  do.call(rbind, lapply(DESIGN$setting, function(s) rbind(pick("random", s, 1), pick(s, s, 3))))
}
if (exists("replicates_B")) {
  raw <- rbind(from_scenario_B(replicates_B, names(raw)), raw)
  cat("  added the odds ratios 1 and 3 from the replicates of scenario B\n")
} else {
  cat("  scenario B has not been run in this R session: the results hold the odds",
      "ratios 1.5 and 2 only.\n")
}

by <- c("setting", "odds_ratio", "overlap")
summary_tab   <- summarise_performance(raw, c(by, "method", "effect"))
agreement     <- compare_methods(raw, "Federated, unlinked", "Pooled, unlinked", by = by)
overlap_check <- overlap_check_table(raw, by)

save_result(summary_tab, "scenarioC_summary")
replicates_C <- raw          # kept in memory for figures/make_figures.R
print(overlap_check, digits = 3)
print(agreement[, c(by, "effect", "n_compared", "max_abs_diff_est", "max_abs_diff_se")], digits = 3)
print(summary_tab[, c(by, "method", "effect", "n_rep", "n_failed", "n_nonconverged",
                      "bias", "mcse_bias", "se_over_sd", "coverage")], digits = 3)
