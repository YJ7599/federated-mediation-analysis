## =====================================================================
## Scenario A: continuous outcome, identity link (Figure 1, Supplementary Figure S1)
## Does natural-effect imputation with the patient-clustered joint sandwich
## variance estimate the natural effects without bias and with nominal
## coverage, with one mediator-outcome pair per patient and with repeated
## pairs? With the identity link the federated estimate equals the pooled
## one for any site order, so the federated analysis is run once (sites from
## the largest to the smallest) and its distance from the pooled analysis is
## reported.
##
##   Patients         N = 5000 in every setting
##   Sites            K = 5 or 10, of fixed unequal sizes (R/dgp.R, SITE_SIZES):
##                      K = 5  : 2000, 1250, 1000, 500, 250
##                      K = 10 : 1500, 1000, 750, 500, 400, 300, 200, 150, 100, 100
##   Pairs            "single"   : exactly one pair per patient
##                    "repeated" : R_i ~ Uniform{1, ..., 5} pairs per patient; the pairs
##                                 of a patient share X_i, A_i and the patient effects
##                                 u_M and u_Y
##   Outcome          Y = 0.5 + 1.0 A + 0.8 M + X' gamma_Y + u_Y + e_Y
##   Settings         2 values of K x 2 pair structures = 4;  B = 3000 replicates each
##   Analyses         Pooled; Federated (renewable pass, largest to smallest site)
##   SE comparison    the federated estimate is also summarized with three standard errors
##                    that leave out a part of the proposed variance: without the
##                    propagation of the outcome-model uncertainty, without clustering
##                    on the patient (every pair independent), and without either
##   True effects     TE = 1.72, NDE = 1.00, NIE = 0.8 x 0.9 = 0.72
##   Seeds            replicate b of setting s (row s of DESIGN) uses
##                    10000000 + 1000000 * s + b
##
## Output
##   results/scenarioA_summary.csv   bias, empirical SD, mean SE, RMSE and coverage by
##                                   setting, analysis and effect
##   replicates_A (in memory)        one row per replicate, analysis and effect; used by
##                                   figures/make_figures.R and not written to disk
##   The largest difference between the federated and the pooled estimates is printed.
## Run from the repository root:  Rscript run_all.R scenarioA figures
##   (or, in an R session:  source("simulation/scenarioA_continuous.R"))
## =====================================================================
source(file.path("R", "load_all.R"))

SETTINGS <- list(B = get_B(3000))
R_RANGE  <- list(single = c(1, 1), repeated = c(1, 5))
DESIGN   <- expand.grid(K = c(5, 10), pairs = names(R_RANGE), KEEP.OUT.ATTRS = FALSE,
                        stringsAsFactors = FALSE)
DESIGN$setting <- seq_len(nrow(DESIGN))
SE_VARIANTS <- c(no_propagation = "Federated, SE without propagation",
                 no_clustering  = "Federated, SE without patient clustering",
                 neither        = "Federated, SE without either")
N_CORES <- get_n_cores()
PAR     <- dgp_parameters("continuous")
TRUTH   <- true_effects_continuous(PAR)

one_replicate <- function(b, sc) {
  set.seed(10000000 + 1000000 * sc$setting + b)
  R     <- R_RANGE[[sc$pairs]]
  dat   <- simulate_network(sc$K, PAR, R_min = R[1], R_max = R[2],
                            n_site = fixed_site_sizes(sc$K))
  dat$pair_id <- seq_len(nrow(dat))                    # one id per mediator-outcome pair
  sites <- split(dat, dat$site)
  fits  <- list(
    "Pooled"    = safe_fit(list(dat), CONFOUNDERS, family = "gaussian", id_var = "ID"),
    "Federated" = safe_fit(sites, CONFOUNDERS, family = "gaussian", id_var = "ID",
                           site_order = "largest_first"))
  ## the federated estimate with standard errors that leave out a part of the
  ## proposed variance (same point estimate; see nei_alternative_se)
  fed <- fits[["Federated"]]
  if (is.list(fed)) {
    alt <- nei_alternative_se(sites, fed, CONFOUNDERS, family = "gaussian", pair_var = "pair_id")
    for (v in names(SE_VARIANTS)) fits[[SE_VARIANTS[[v]]]] <- modifyList(fed, list(se = alt[[v]]))
  } else {
    for (v in names(SE_VARIANTS)) fits[[SE_VARIANTS[[v]]]] <- fed
  }
  cbind(K = sc$K, pairs = sc$pairs, sim = b,
        n_patients = length(unique(dat$ID)), n_pairs = nrow(dat),
        fits_to_rows(fits, TRUTH), row.names = NULL)
}

cat(sprintf("Scenario A: %d settings, B = %d each, %d cores\n", nrow(DESIGN), SETTINGS$B, N_CORES))
raw <- do.call(rbind, lapply(seq_len(nrow(DESIGN)), function(s) {
  sc  <- DESIGN[s, ]
  t0  <- Sys.time()
  out <- run_scenario(SETTINGS$B, function(b) one_replicate(b, sc), N_CORES)
  cat(sprintf("  K = %2d, %-8s pairs: done in %.1f min\n", sc$K, sc$pairs, elapsed_min(t0)))
  out
}))

by <- c("pairs", "K")
summary_tab <- summarise_performance(raw, c(by, "method", "effect"))
agreement   <- compare_methods(raw, "Federated", "Pooled", by = by)
save_result(summary_tab, "scenarioA_summary")
replicates_A <- raw          # kept in memory for figures/make_figures.R
print(agreement[, c(by, "effect", "n_compared", "max_abs_diff_est", "max_abs_diff_se")], digits = 3)
print(summary_tab[, c(by, "method", "effect", "n_rep", "n_failed", "n_nonconverged",
                      "bias", "emp_sd", "mean_se", "se_over_sd", "coverage")], digits = 3)
