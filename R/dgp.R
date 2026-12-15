## =====================================================================
## dgp.R
## Data-generating processes of the simulation studies.
##
## Patient level (i):  X_i = (X1, ..., X10) ~ N(0, Sigma), Sigma_jl = 0.35^|j-l|
##                     A_i ~ Bernoulli(expit(-0.15 + X_i' beta_A))
##                     u_Mi ~ N(0, 1.5^2),  u_Yi ~ N(0, 1.5^2)   (independent)
## Pair level (i, j):  M_ij = 0.3 + 0.9 A_i + X_i' gamma_M + u_Mi + e_Mij,  e_Mij ~ N(0, 0.5^2)
##   continuous        Y_ij = 0.5 + 1.0 A_i + 0.8 M_ij + X_i' gamma_Y + u_Yi + e_Yij,
##                     e_Yij ~ N(0, 0.5^2)
##   binary            Y_ij ~ Bernoulli(expit(b0 + 0.5 A_i + 0.5 M_ij + X_i' gamma_Y)),
##                     b0 = -3.343 (10% events)
##
## Because u_M and u_Y are independent of each other and of (X, A), the
## outcome model (6) is correctly specified for E(Y | A, M, X); repeated
## pairs of a patient are correlated through X_i, A_i, u_Mi and u_Yi (an
## exchangeable within-patient correlation). The binary outcome has no
## patient effect u_Y, so that the logistic outcome model stays correctly
## specified; its repeated pairs are correlated through X_i, A_i and u_Mi.
## =====================================================================

## Intercepts of the binary outcome model that give the stated marginal
## event rates P(Y = 1). They solve E[expit(b0 + ...)] = rate
## (calibrate_binary_intercept in R/truth.R). Scenario D uses 10% events; the
## 5% and 20% intercepts are used by the code checks only.
BINARY_INTERCEPT <- c("0.05" = -4.190, "0.1" = -3.343, "0.2" = -2.372)

## Parameters of the data-generating process.
dgp_parameters <- function(outcome = c("continuous", "binary"), event_rate = NULL) {
  outcome <- match.arg(outcome)
  common <- list(
    p            = 10,
    rho          = 0.35,
    ps_intercept = -0.15,
    ps_coef      = 0.55 * c(0.8, -0.7, 0.6, -0.5, 0.4, -0.35, 0.3, -0.25, 0.2, -0.15),
    g0           = 0.3,
    gA           = 0.9,
    gamma_M      = c(0.55, -0.35, 0.25, 0.15, -0.10, 0.10, 0.05, -0.05, 0.05, -0.05),
    gamma_Y      = c(0.40, -0.25, 0.20, 0.10, -0.10, 0.10, 0.05, -0.05, 0.05, -0.05),
    sd_u_M       = 1.5,
    sd_e_M       = 0.5
  )
  if (outcome == "continuous") {
    c(common, list(outcome = "continuous", b0 = 0.5, bA = 1.0, bM = 0.8,
                   sd_u_Y = 1.5, sd_e_Y = 0.5))
  } else {
    key <- as.character(event_rate)
    if (length(key) != 1 || !key %in% names(BINARY_INTERCEPT)) {
      stop("event_rate must be one of: ", paste(names(BINARY_INTERCEPT), collapse = ", "))
    }
    c(common, list(outcome = "binary", event_rate = event_rate,
                   b0 = BINARY_INTERCEPT[[key]], bA = 0.5, bM = 0.5,
                   sd_u_Y = 0, sd_e_Y = NA))
  }
}

## True NDE, NIE and TE for the continuous outcome (additive scale)
true_effects_continuous <- function(par) {
  c(TE = par$bA + par$bM * par$gA, NDE = par$bA, NIE = par$bM * par$gA)
}

## ---- building blocks ----------------------------------------------------
draw_confounders <- function(N, par) {
  Sigma <- par$rho ^ abs(outer(seq_len(par$p), seq_len(par$p), "-"))
  X <- MASS::mvrnorm(N, mu = rep(0, par$p), Sigma = Sigma)
  colnames(X) <- paste0("X", seq_len(par$p))
  X
}

draw_treatment <- function(X, par) {
  rbinom(nrow(X), 1, plogis(par$ps_intercept + as.numeric(X %*% par$ps_coef)))
}

## Patient's mean mediator level (before the pair-level error)
mediator_level <- function(A, X, u_M, par) {
  par$g0 + par$gA * A + as.numeric(X %*% par$gamma_M) + u_M
}

draw_mediator <- function(A, X, u_M, par) {
  mediator_level(A, X, u_M, par) + rnorm(length(A), sd = par$sd_e_M)
}

outcome_linear_predictor <- function(A, M, X, u_Y, par) {
  par$b0 + par$bA * A + par$bM * M + as.numeric(X %*% par$gamma_Y) + u_Y
}

draw_outcome <- function(A, M, X, u_Y, par) {
  lp <- outcome_linear_predictor(A, M, X, u_Y, par)
  if (par$outcome == "continuous") {
    lp + rnorm(length(A), sd = par$sd_e_Y)
  } else {
    rbinom(length(A), 1, plogis(lp))
  }
}

## ---- Scenarios A and D: K sites, no cross-site overlap -------------------------

## Fixed site sizes of scenarios A and D: 5000 patients in K = 5 or K = 10 sites of
## unequal size. The sizes are the same in every replicate, so the size of the
## site that starts the renewable pass is known exactly in every analysis.
SITE_SIZES <- list(
  "5"  = c(2000, 1250, 1000, 500, 250),
  "10" = c(1500, 1000, 750, 500, 400, 300, 200, 150, 100, 100))
fixed_site_sizes <- function(K) {
  n_site <- SITE_SIZES[[as.character(K)]]
  if (is.null(n_site)) stop("No fixed site sizes are defined for K = ", K)
  n_site
}

## Site sizes
##   n_site given     site k holds n_site[k] patients (K must equal length(n_site));
##                    no random number is used for the sizes
##   otherwise        site k holds n_k ~ Uniform{n_min, ..., n_max} patients (used by
##                    the code checks)
## Each patient has R_i ~ Uniform{R_min, ..., R_max} mediator-outcome pairs
## (R_min = R_max = 1 gives exactly one pair per patient).
simulate_network <- function(K, par, n_min = 50, n_max = 1000, R_min = 1, R_max = 5,
                             n_site = NULL) {
  if (!is.null(n_site)) {
    stopifnot(length(n_site) == K, all(n_site >= 1), all(n_site == round(n_site)))
  } else {
    n_site <- sample(n_min:n_max, K, replace = TRUE)
  }
  N      <- sum(n_site)
  X      <- draw_confounders(N, par)
  A      <- draw_treatment(X, par)
  u_M    <- rnorm(N, sd = par$sd_u_M)
  u_Y    <- rnorm(N, sd = par$sd_u_Y)
  R      <- R_min + sample.int(R_max - R_min + 1, N, replace = TRUE) - 1

  idx <- rep(seq_len(N), times = R)                   # patient of each pair
  Xr  <- X[idx, , drop = FALSE]
  M   <- draw_mediator(A[idx], Xr, u_M[idx], par)
  Y   <- draw_outcome(A[idx], M, Xr, u_Y[idx], par)

  data.frame(ID   = as.character(idx),
             site = rep(seq_len(K), times = n_site)[idx],
             pair = sequence(R),
             Y = Y, M = M, A = A[idx], Xr,
             check.names = FALSE, row.names = NULL)
}

## ---- Scenarios B and C: cross-site patient overlap ------------------------------------------
## N_unique distinct patients. A multi-site patient receives care at 2 or 3
## distinct sites (equally likely), drawn uniformly from the K sites; the
## others attend one site drawn uniformly. Each patient-site record has
## R ~ Uniform{R_min, ..., R_max} pairs. X, A, u_M and u_Y belong to the
## patient and are shared by all of the patient's records.
##   local_id    : site-specific record id (what a federated analysis sees)
##   global_id   : true patient id (available only to a linked analysis)
##   n_sites           : number of sites the patient attends
##   inv_n_sites       : 1 / n_sites
##   inv_pairs_record  : 1 / (pairs in the site record); a weight every site can compute
##                       by itself, under which each site record counts once
##   inv_pairs_patient : 1 / (pairs of the patient over all sites); needs linkage, and
##                       under it each patient counts once

## Patient-level variables
draw_overlap_patients <- function(N_unique, par) {
  X   <- draw_confounders(N_unique, par)
  A   <- draw_treatment(X, par)
  u_M <- rnorm(N_unique, sd = par$sd_u_M)
  u_Y <- rnorm(N_unique, sd = par$sd_u_Y)
  list(X = X, A = A, u_M = u_M, u_Y = u_Y)
}

## Site records and mediator-outcome pairs, given which patients are multi-site
build_overlap_records <- function(pat, multi, K, par, R_min = 1, R_max = 5) {
  id_single <- which(!multi)
  id_multi  <- which(multi)
  sites_single <- sample(1:K, length(id_single), replace = TRUE)
  sites_multi  <- lapply(seq_along(id_multi),
                         function(i) sample(1:K, sample(2:3, 1), replace = FALSE))
  visits <- data.frame(
    global_id = c(id_single, rep(id_multi, times = lengths(sites_multi))),
    site      = c(sites_single, unlist(sites_multi))
  )
  n_sites <- tabulate(visits$global_id, nbins = length(pat$A))
  R   <- R_min + sample.int(R_max - R_min + 1, nrow(visits), replace = TRUE) - 1
  idx <- rep(visits$global_id, times = R)              # patient of each pair
  st  <- rep(visits$site, times = R)

  Xr <- pat$X[idx, , drop = FALSE]
  M  <- draw_mediator(pat$A[idx], Xr, pat$u_M[idx], par)
  Y  <- draw_outcome(pat$A[idx], M, Xr, pat$u_Y[idx], par)

  pairs_record  <- rep(R, times = R)                   # pairs in the pair's site record
  pairs_patient <- tabulate(idx, nbins = length(pat$A))[idx]   # pairs of the patient, all sites
  data.frame(global_id = as.character(idx),
             local_id  = paste0("site_", st, "_patient_", idx),
             site = st, n_sites = n_sites[idx], inv_n_sites = 1 / n_sites[idx],
             inv_pairs_record = 1 / pairs_record, inv_pairs_patient = 1 / pairs_patient,
             Y = Y, M = M, A = pat$A[idx], Xr,
             check.names = FALSE, row.names = NULL)
}

## Patient i is multi-site with probability
##
##     expit(c0 + log(odds_ratio) * Z_i),
##
## where Z_i is a patient-level score standardized to mean 0 and SD 1 within
## the simulated cohort, and c0 is solved so that the mean probability equals
## `overlap`.
##   depends_on = "none"      Z plays no role: every patient has probability `overlap`
##   depends_on = "mediator"  Z = patient's mediator level, g0 + gA A + X'gamma_M + u_M
##                            (the mean of the patient's mediator values)
##   depends_on = "outcome"   Z = patient's outcome level: the linear predictor of the
##                            outcome model at the patient's mediator level, including
##                            the patient effect u_Y (for the continuous outcome, the
##                            mean of the patient's outcome values)
## The treatment effects are the same for every patient in all three cases.
## The returned data carry the attribute "overlap_check": realised share of
## multi-site patients and the mean of Z among multi-site and single-site patients.
simulate_informative_overlap_network <- function(N_unique, K, overlap, par,
                                                 depends_on = c("none", "mediator", "outcome"),
                                                 odds_ratio = 3, R_min = 1, R_max = 5) {
  depends_on <- match.arg(depends_on)
  pat <- draw_overlap_patients(N_unique, par)

  mean_M <- mediator_level(pat$A, pat$X, pat$u_M, par)
  level_Y <- outcome_linear_predictor(pat$A, mean_M, pat$X, pat$u_Y, par)
  Z <- switch(depends_on, none = rep(0, N_unique), mediator = mean_M, outcome = level_Y)
  if (depends_on != "none") Z <- (Z - mean(Z)) / sd(Z)

  c1 <- if (depends_on == "none") 0 else log(odds_ratio)
  c0 <- uniroot(function(c0) mean(plogis(c0 + c1 * Z)) - overlap,
                interval = c(-20, 20), tol = 1e-10)$root
  multi <- rbinom(N_unique, 1, plogis(c0 + c1 * Z)) == 1

  dat <- build_overlap_records(pat, multi, K, par, R_min, R_max)
  attr(dat, "overlap_check") <- c(
    share_multi   = mean(multi),
    mean_Z_multi  = if (depends_on == "none") NA_real_ else mean(Z[multi]),
    mean_Z_single = if (depends_on == "none") NA_real_ else mean(Z[!multi]))
  dat
}
