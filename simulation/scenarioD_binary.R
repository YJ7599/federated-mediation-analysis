## =====================================================================
## Scenario D: binary outcome with 10% events, logit link (Figure 4)
## With a logit link the renewable update is approximate. How close is the
## federated estimate to the pooled one and to the true natural effects, and
## how much does it depend on the order of the sites?
##
##   Patients         N = 5000 in every setting
##   Sites            K = 5 or 10, of fixed unequal sizes (R/dgp.R, SITE_SIZES):
##                      K = 5  : 2000, 1250, 1000, 500, 250
##                      K = 10 : 1500, 1000, 750, 500, 400, 300, 200, 150, 100, 100
##   Pairs            one mediator-outcome pair per patient
##   Outcome          Y ~ Bernoulli(expit(b0 + 0.5 A + 0.5 M + X' gamma_Y)), 10% events
##   Settings         K = 5 and K = 10;  B = 3000 replicates each
##   Analyses         Pooled                              : all data in one place
##                    Federated, largest to smallest site : sites in decreasing size
##                    Federated, random site order        : a random permutation of the sites
##                    Federated, eligible site first      : an additional order that is not
##                        reported in the manuscript. The first site is drawn at random
##                        from the sites whose rarer outcome category has at least 2
##                        observations per coefficient of the outcome model (2 x 13 = 26),
##                        and the others follow in random order; if no site qualifies
##                        the largest site starts (counted in `fallback`).
##   True effects     natural effects on the log odds ratio scale, obtained by
##                    integrating the outcome model over the mediator distribution
##                    and averaging over patients (R/truth.R, true_effects_binary).
##                    The logit natural effect model is a working model; the
##                    large-sample limit of its coefficients is reported next to
##                    the true effects (printed at the start of the run).
##   Seeds            replicate b of setting s (1: K = 5, 2: K = 10) uses 1000000 * s + b.
##                    Within a replicate the data are generated first, then the
##                    eligible-first order is drawn, then the random order. The
##                    eligible-first order is kept in the code for this reason: the
##                    random order of the manuscript is drawn after it.
##
## Output
##   results/scenarioD_summary.csv   bias, empirical SD, mean SE, RMSE and coverage by
##                                   setting, analysis and effect (true_value holds the
##                                   true effects)
##   replicates_D (in memory)        one row per replicate, analysis and effect; used by
##                                   figures/make_figures.R and not written to disk
##   Printed: the true effects and the working-model limit, the fits not converged by
##   size of the first site, and the difference between federated and pooled estimates.
## Run from the repository root:  Rscript run_all.R scenarioD figures
##   (or, in an R session:  source("simulation/scenarioD_binary.R"))
## =====================================================================
source(file.path("R", "load_all.R"))

SETTINGS <- list(B = get_B(3000), event_rate = 0.1, min_events_per_coefficient = 2,
                 truth_patients = as.numeric(Sys.getenv("SIM_TRUTH_PATIENTS", 2e6)),
                 limit_pairs    = as.numeric(Sys.getenv("SIM_TRUTH_PAIRS", 5e6)))
## coefficients of the outcome model: intercept, A, M and the confounders
N_COEF     <- 3 + length(CONFOUNDERS)
MIN_EVENTS <- SETTINGS$min_events_per_coefficient * N_COEF
DESIGN     <- data.frame(K = c(5, 10), event_rate = SETTINGS$event_rate)
DESIGN$setting <- seq_len(nrow(DESIGN))
N_CORES <- get_n_cores()
PAR     <- dgp_parameters("binary", event_rate = SETTINGS$event_rate)

FEDERATED <- c("Federated, largest to smallest site", "Federated, eligible site first",
               "Federated, random site order")

REFERENCE <- binary_reference_table(SETTINGS$event_rate, SETTINGS$truth_patients,
                                    SETTINGS$limit_pairs)
print(REFERENCE[, c("event_rate", "effect", "true_effect", "working_model_limit",
                    "limit_minus_true", "realised_event_rate")], digits = 4, row.names = FALSE)
TRUTH <- truth_vector(REFERENCE, SETTINGS$event_rate)

one_replicate <- function(b, sc) {
  set.seed(1000000 * sc$setting + b)
  n_site <- fixed_site_sizes(sc$K)
  dat    <- simulate_network(sc$K, PAR, R_min = 1, R_max = 1, n_site = n_site)
  sites  <- split(dat, dat$site)                    # list element k is site k
  stopifnot(identical(as.integer(names(sites)), seq_len(sc$K)),
            all(vapply(sites, nrow, numeric(1)) == n_site))

  ## site orders (positions in `sites`); the two random draws are made in this order
  eligible_order <- eligible_first_order(sites, MIN_EVENTS, outcome = "Y", id_var = "ID")
  orders <- list("Federated, largest to smallest site" = order(-n_site),
                 "Federated, eligible site first"      = as.integer(eligible_order),
                 "Federated, random site order"        = sample.int(sc$K))
  events <- attr(eligible_order, "rarer_count")     # observations of the rarer outcome, by site

  fits <- list("Pooled" = safe_fit(list(dat), CONFOUNDERS, family = "binomial", id_var = "ID"))
  for (m in FEDERATED) {
    fits[[m]] <- safe_fit(sites[orders[[m]]], CONFOUNDERS, family = "binomial", id_var = "ID",
                          site_order = "as_given")
  }
  rows  <- fits_to_rows(fits, TRUTH)
  first <- vapply(orders, function(o) o[1], numeric(1))[rows$method]   # NA for the pooled fit
  cbind(K = sc$K, event_rate = sc$event_rate, sim = b,
        n_patients = nrow(dat), n_events = sum(dat$Y),
        fallback = attr(eligible_order, "fallback"),
        first_site = unname(first), first_site_n = n_site[first],
        first_site_events = events[first],
        rows, row.names = NULL)
}

cat(sprintf("Scenario D: %d settings, B = %d each, %d cores\n", nrow(DESIGN), SETTINGS$B, N_CORES))
raw <- do.call(rbind, lapply(seq_len(nrow(DESIGN)), function(s) {
  sc  <- DESIGN[s, ]
  t0  <- Sys.time()
  out <- run_scenario(SETTINGS$B, function(b) one_replicate(b, sc), N_CORES)
  cat(sprintf("  K = %2d: done in %.1f min\n", sc$K, elapsed_min(t0)))
  out
}))

by <- c("event_rate", "K")
summary_tab <- summarise_performance(raw, c(by, "method", "effect"))
agreement   <- do.call(rbind, lapply(FEDERATED, function(m)
  compare_methods(raw, m, "Pooled", by = by)))

## ---- the first site: fits not converged by size of the site that starts the pass ----
## (fixed site sizes, so each size is one or two sites)
fed <- raw[raw$method %in% FEDERATED & raw$effect == "TE", ]
fed$not_converged <- !usable_fit(fed)
first_site_tab <- fed |>
  dplyr::group_by(dplyr::across(dplyr::all_of(c(by, "method", "first_site_n")))) |>
  dplyr::summarise(n_fits = dplyr::n(), n_not_converged = sum(not_converged),
                   share_not_converged = mean(not_converged),
                   mean_events_first_site = mean(first_site_events),
                   n_fallback = sum(fallback & method == "Federated, eligible site first"),
                   .groups = "drop") |>
  as.data.frame()

save_result(summary_tab, "scenarioD_summary")
replicates_D <- raw          # kept in memory for figures/make_figures.R
print(first_site_tab, digits = 3, row.names = FALSE)
print(agreement[, c(by, "method", "effect", "n_compared", "mean_abs_diff_est", "max_abs_diff_est",
                    "n_nonconverged")], digits = 3, row.names = FALSE)
print(summary_tab[, c(by, "method", "effect", "n_rep", "n_failed", "n_nonconverged",
                      "bias", "mcse_bias", "emp_sd", "se_over_sd", "coverage")], digits = 3)
