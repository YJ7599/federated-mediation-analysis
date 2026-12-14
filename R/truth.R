## =====================================================================
## truth.R
## Reference values of the natural effects for the binary outcome (scenario D).
##
## 1  True effects (true_effects_binary). For a patient with confounders x,
##
##      P(a, a* | x) = P{Y(a, M(a*)) = 1 | x}
##                   = integral of expit(b0 + bA a + bM m + x' gamma_Y)
##                     over m ~ N(g0 + gA a* + x' gamma_M, sd_u_M^2 + sd_e_M^2),
##
##    which follows from the data-generating process alone; no model is
##    fitted. On the log odds ratio scale, and as in equation (1) of the paper,
##
##      NDE(x) = logit P(1, 0 | x) - logit P(0, 0 | x)      (mediator as under control)
##      NIE(x) = logit P(1, 1 | x) - logit P(1, 0 | x)      (treatment held at 1)
##      TE(x)  = logit P(1, 1 | x) - logit P(0, 0 | x) = NDE(x) + NIE(x).
##
##    The reference value of each effect is its average over the confounder
##    distribution of the patients. These are the values the estimates are
##    compared with.
##
## 2  Large-sample limit of the estimator (working_model_limit_binary). With a
##    logistic outcome model and a normal mediator, the logit natural effect
##    model is a working model: P(a, a* | x) is not exactly logistic-linear in
##    (a, a*, x). The estimator converges to the solution eta* of its
##    population estimating equation
##
##      E[ sum over the two expanded rows r of  x_r { m_r - expit(x_r' eta) } ] = 0,
##
##    with rows (a, a*) = (A, A) and (1 - A, A), x_r = (1, a_r, a*_r, X) and
##    m_r = P(Y = 1 | A = a_r, M, X) at the observed mediator M. The distance
##    between eta* and the true effects is the approximation error of the
##    working model; it is reported next to the true effects.
##
## Under a rare outcome both approach the structural log odds ratios bA
## (NDE) and bM * gA (NIE) of the data-generating process.
## =====================================================================

## E[expit(c + s Z)], Z ~ N(0, 1), for a vector c: the integral is evaluated
## by the trapezoidal rule on a fine grid of Z over a grid of c values and
## interpolated by a cubic spline (the function is smooth in c).
logistic_normal_mean <- function(c_values, s, n_grid = 2001, n_nodes = 2001) {
  z <- seq(-10, 10, length.out = n_nodes)
  w <- dnorm(z); w <- w / sum(w)
  grid <- seq(min(c_values) - 0.01, max(c_values) + 0.01, length.out = n_grid)
  f    <- vapply(grid, function(g) sum(w * plogis(g + s * z)), numeric(1))
  stats::splinefun(grid, f, method = "fmm")(c_values)
}

## True natural effects on the log odds ratio scale (see 1 above).
##   n_patients  size of the Monte Carlo sample of confounder vectors over which the
##               patient-specific effects are averaged
## Returns effects (TE, NDE, NIE), the alternative decomposition (NDE with the
## mediator as under treatment, NIE with treatment held at 0), the SD of the
## patient-specific effects, and the marginal event rate.
true_effects_binary <- function(par, n_patients = 2e6, seed = 20260601) {
  stopifnot(par$outcome == "binary")
  set.seed(seed)
  X    <- draw_confounders(n_patients, par)
  A    <- draw_treatment(X, par)
  lin_Y <- as.numeric(X %*% par$gamma_Y)
  lin_M <- as.numeric(X %*% par$gamma_M)
  s    <- par$bM * sqrt(par$sd_u_M^2 + par$sd_e_M^2)      # SD of bM * (M - its mean)
  rm(X)
  ## linear predictor at the mean mediator under a*, for the four (a, a*)
  lp <- function(a, a_star) par$b0 + par$bA * a + par$bM * (par$g0 + par$gA * a_star + lin_M) + lin_Y
  c_all <- c(lp(0, 0), lp(1, 0), lp(0, 1), lp(1, 1))
  P     <- matrix(logistic_normal_mean(c_all, s), ncol = 4,
                  dimnames = list(NULL, c("p00", "p10", "p01", "p11")))
  L     <- qlogis(P)
  nde   <- L[, "p10"] - L[, "p00"]
  nie   <- L[, "p11"] - L[, "p10"]
  list(effects = c(TE = mean(nde + nie), NDE = mean(nde), NIE = mean(nie)),
       alternative = c(NDE_mediator_as_treated = mean(L[, "p11"] - L[, "p01"]),
                       NIE_treatment_at_0      = mean(L[, "p01"] - L[, "p00"])),
       sd_over_patients = c(TE = sd(nde + nie), NDE = sd(nde), NIE = sd(nie)),
       event_rate = mean(ifelse(A == 1, P[, "p11"], P[, "p00"])),
       n_patients = n_patients)
}

## Large-sample limit of the natural effect model coefficients (see 2 above),
## by Newton's method on a Monte Carlo population of mediator-outcome pairs,
## accumulated in chunks so that memory stays small.
working_model_limit_binary <- function(par, n_pairs = 5e6, chunk_size = 5e5,
                                       seed = 20260601, tol = 1e-10, maxit = 25) {
  stopifnot(par$outcome == "binary")
  chunk_size <- min(chunk_size, n_pairs)
  n_chunks   <- ceiling(n_pairs / chunk_size)

  ## expanded design and mean response of one chunk (regenerated
  ## identically at every Newton iteration from its own seed)
  chunk_data <- function(c) {
    set.seed(seed + c)
    X    <- draw_confounders(chunk_size, par)
    A    <- draw_treatment(X, par)
    M    <- draw_mediator(A, X, rnorm(chunk_size, sd = par$sd_u_M), par)
    mu_obs <- plogis(outcome_linear_predictor(A, M, X, 0, par))
    mu_cf  <- plogis(outcome_linear_predictor(1 - A, M, X, 0, par))
    list(D = cbind(1, a = c(A, 1 - A), a_star = c(A, A), rbind(X, X)),
         m = c(mu_obs, mu_cf), event_rate = mean(mu_obs))
  }

  eta        <- rep(0, par$p + 3)
  converged  <- FALSE
  event_rate <- NA_real_
  for (it in seq_len(maxit)) {
    U <- 0; H <- 0; rate <- 0
    for (c in seq_len(n_chunks)) {
      ch   <- chunk_data(c)
      p    <- plogis(drop(ch$D %*% eta))
      U    <- U + crossprod(ch$D, ch$m - p)
      H    <- H + crossprod(ch$D, ch$D * (p * (1 - p)))
      rate <- rate + ch$event_rate / n_chunks
    }
    event_rate <- rate
    step <- as.numeric(solve(H, U))
    eta  <- eta + step
    if (max(abs(step)) < tol) { converged <- TRUE; break }
  }
  if (!converged) stop("Newton iterations for the working-model limit did not converge")
  names(eta) <- c("(Intercept)", "a", "a_star", paste0("X", seq_len(par$p)))
  list(effects    = c(TE  = unname(eta["a"] + eta["a_star"]),
                      NDE = unname(eta["a"]),
                      NIE = unname(eta["a_star"])),
       event_rate = event_rate,
       n_pairs    = n_chunks * chunk_size)
}

## Intercept b0 of the binary outcome model that gives a marginal event
## rate `target`, by root finding on a fixed Monte Carlo population. This
## is how the constants BINARY_INTERCEPT of R/dgp.R were obtained.
calibrate_binary_intercept <- function(target, n = 2e6, seed = 20260601) {
  par <- dgp_parameters("binary", event_rate = as.numeric(names(BINARY_INTERCEPT)[1]))
  set.seed(seed)
  X  <- draw_confounders(n, par)
  A  <- draw_treatment(X, par)
  M  <- draw_mediator(A, X, rnorm(n, sd = par$sd_u_M), par)
  lp <- outcome_linear_predictor(A, M, X, 0, par) - par$b0
  uniroot(function(b0) mean(plogis(b0 + lp)) - target, c(-15, 15), tol = 1e-10)$root
}
