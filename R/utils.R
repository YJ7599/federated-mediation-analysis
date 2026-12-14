## =====================================================================
## utils.R
## Small helpers shared by the estimator and the simulations.
## =====================================================================

## Design matrix and response of a model formula
mm_from_formula <- function(formula, data) {
  mf <- model.frame(formula, data = data)
  list(X = model.matrix(formula, data = mf), y = model.response(mf))
}

## Linear predictor of a right-hand-side terms object at new data
predict_linear_from_terms <- function(terms_rhs, coef, newdata) {
  drop(model.matrix(terms_rhs, data = newdata) %*% coef)
}

## Canonical-link GLM pieces used by the estimating equations.
## For a canonical link the score is X'(y - mu) and the information
## is X' diag(dmu/deta) X.
glm_link <- function(family = c("gaussian", "binomial")) {
  family <- match.arg(family)
  switch(family,
    gaussian = list(family  = "gaussian",
                    linkinv = function(eta) eta,
                    mu_eta  = function(eta) rep(1, length(eta))),
    binomial = list(family  = "binomial",
                    linkinv = stats::plogis,
                    mu_eta  = function(eta) {
                      p <- stats::plogis(eta)
                      p * (1 - p)
                    }))
}

## Linear solve with a generalized-inverse fallback
safe_solve <- function(A, b) {
  tryCatch(solve(A, b), error = function(e) MASS::ginv(A) %*% b)
}

## Does the Wald interval est +/- z * se contain the truth? (vectorized)
covers <- function(est, se, truth, level = 0.95) {
  z <- qnorm(1 - (1 - level) / 2)
  as.integer(est - z * se <= truth & truth <= est + z * se)
}

## Wilson score interval for a proportion p estimated from n trials
wilson_ci <- function(p, n, level = 0.95) {
  z      <- qnorm(1 - (1 - level) / 2)
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half   <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  cbind(lower = centre - half, upper = centre + half)
}
