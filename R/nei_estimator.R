## =====================================================================
## nei_estimator.R
## Federated natural-effect imputation (NEI) estimator
## (Main text, Methods; Supplementary Method 3, Steps 1-3 and the variance round).
##
##   Step 1   Outcome model  g{E(Y | A, M, C)} = a0 + aA A + aM M + aC'C
##            fitted by one sequential renewable pass across sites.
##   Step 2   Each site expands its data locally: an observed row
##            (a = A, a* = A, Y_dag = Y) and a counterfactual row
##            (a = 1 - A, a* = A, Y_dag = E^(Y | A = 1 - A, M, C)).
##   Step 3   Natural effect model g{E(Y_dag | a, a*, C)} = e0 + ea a + ea* a* + eC'C
##            fitted by a second renewable pass over the expanded data.
##   Variance Joint (stacked) sandwich variance: each site computes its
##            bread A_k and patient-clustered meat B_k at the final
##            estimates; the coordinator sums them.
##
## family = "gaussian": identity link; ea, ea*, ea + ea* are the NDE, NIE, TE.
## family = "binomial": logit link; the same contrasts are log odds ratios.
##
## A "pooled" analysis is the same function applied to a list holding one
## data set; the renewable pass then reduces to an ordinary single-site fit.
##
## Optional row weights (weight_var) multiply every row's contribution to
## both estimating equations; an expanded row inherits the weight of the
## pair it comes from. Without weight_var every weight is 1.
## =====================================================================

## Outcome model (6) and natural effect model
nei_formulas <- function(confounders) {
  rhs <- paste(confounders, collapse = " + ")
  list(out_f = as.formula(paste("Y ~ A + M +", rhs)),
       nem_f = as.formula(paste("Y_dag ~ a + a_star +", rhs)))
}

## Row weights of a data set (all 1 when no weight variable is given)
row_weights <- function(df, weight_var = NULL) {
  if (is.null(weight_var)) return(rep(1, nrow(df)))
  w <- df[[weight_var]]
  stopifnot(!is.null(w), is.numeric(w), all(is.finite(w)), all(w > 0))
  w
}

## Step 1 estimating function at one site
out_USM_cluster <- function(df, out_f, alpha, id_var, link, weight_var = NULL) {
  mm <- mm_from_formula(out_f, df)
  lp <- drop(mm$X %*% alpha)
  w  <- row_weights(df, weight_var)
  cluster_USM_from_scores(mm$X * (w * (as.numeric(mm$y) - link$linkinv(lp))),
                          crossprod(mm$X, mm$X * (w * link$mu_eta(lp))),
                          df[[id_var]])
}

## Step 2: local expansion with imputed counterfactual responses
expand_imputed_batch_nei <- function(df, alpha, out_f, link) {
  out_terms <- delete.response(terms(out_f))
  obs <- df
  obs$a      <- df$A
  obs$a_star <- df$A
  obs$Y_dag  <- df$Y
  cf <- df
  cf$a      <- 1 - df$A
  cf$a_star <- df$A
  cf_eval   <- cf
  cf_eval$A <- cf$a                                    # A = 1 - A, observed M and C
  cf$Y_dag  <- link$linkinv(predict_linear_from_terms(out_terms, alpha, cf_eval))
  rbind(obs, cf)
}

## Step 3 estimating function at one site (scores summed by patient)
nem_USM_cluster <- function(df_exp, nem_f, eta, id_var, link, weight_var = NULL) {
  mm <- mm_from_formula(nem_f, df_exp)
  lp <- drop(mm$X %*% eta)
  w  <- row_weights(df_exp, weight_var)
  cluster_USM_from_scores(mm$X * (w * (as.numeric(mm$y) - link$linkinv(lp))),
                          crossprod(mm$X, mm$X * (w * link$mu_eta(lp))),
                          df_exp[[id_var]])
}

## Variance round, site contribution: bread A_k and patient-clustered meat B_k
## of the stacked estimating equations at (alpha, eta)
batch_USM_sum_nei_cluster <- function(df, alpha, eta, out_f, nem_f, id_var, link,
                                      weight_var = NULL) {
  p_a <- length(alpha); p_e <- length(eta); d <- p_a + p_e
  idx_a <- seq_len(p_a); idx_e <- p_a + seq_len(p_e)

  ## outcome-model scores
  mm_y    <- mm_from_formula(out_f, df)
  Xy      <- mm_y$X
  lp_y    <- drop(Xy %*% alpha)
  w_y     <- row_weights(df, weight_var)
  score_a <- Xy * (w_y * (as.numeric(mm_y$y) - link$linkinv(lp_y)))

  ## natural-effect-model scores on the expanded data
  exp_df  <- expand_imputed_batch_nei(df, alpha, out_f, link)
  mm_n    <- mm_from_formula(nem_f, exp_df)
  Xn      <- mm_n$X
  lp_n    <- drop(Xn %*% eta)
  w_n     <- row_weights(exp_df, weight_var)
  score_e <- Xn * (w_n * (as.numeric(mm_n$y) - link$linkinv(lp_n)))

  ## derivative of the imputed response with respect to alpha
  ## (non-zero on counterfactual rows only)
  is_cf    <- as.numeric(exp_df$a != exp_df$a_star)
  df_cf    <- exp_df
  df_cf$A  <- exp_df$a
  Z        <- model.matrix(delete.response(terms(out_f)), data = df_cf)
  dY_dalph <- Z * (link$mu_eta(drop(Z %*% alpha)) * is_cf)

  ## bread: minus the derivative of the stacked score
  S <- matrix(0, d, d)
  S[idx_a, idx_a] <- crossprod(Xy, Xy * (w_y * link$mu_eta(lp_y)))
  S[idx_e, idx_e] <- crossprod(Xn, Xn * (w_n * link$mu_eta(lp_n)))
  S[idx_e, idx_a] <- -crossprod(Xn * w_n, dY_dalph)

  ## stacked score summed within patient
  Uc_a <- rowsum(score_a, group = df[[id_var]])
  Uc_e <- rowsum(score_e, group = exp_df[[id_var]])
  ids  <- rownames(Uc_a)
  list(Ssum = S, Msum = crossprod(cbind(Uc_a, Uc_e[ids, , drop = FALSE])))
}

## Variance round: sum the site contributions and form A^-1 B A^-T
compute_joint_sandwich_nei <- function(batches, alpha, eta, out_f, nem_f, id_var, link,
                                       weight_var = NULL) {
  p_a <- length(alpha); p_e <- length(eta); d <- p_a + p_e
  Ssum <- matrix(0, d, d); Msum <- matrix(0, d, d)
  for (df in batches) {
    res  <- batch_USM_sum_nei_cluster(df, alpha, eta, out_f, nem_f, id_var, link, weight_var)
    Ssum <- Ssum + res$Ssum
    Msum <- Msum + res$Msum
  }
  Sinv   <- tryCatch(solve(Ssum), error = function(e) MASS::ginv(Ssum))
  Vtheta <- Sinv %*% Msum %*% t(Sinv)
  idx_e  <- p_a + seq_len(p_e)
  list(Vtheta = Vtheta, Veta = Vtheta[idx_e, idx_e, drop = FALSE], bread = Ssum, meat = Msum)
}

## Federated (or, with one data set, pooled) NEI estimator.
##   batches     list of site data sets (columns Y, M, A, confounders, id_var)
##   id_var      cluster of the sandwich variance (the patient identifier
##               available to the analysis)
##   site_order  order of the sequential pass; the paper uses "largest_first"
##   weight_var  optional column of positive row weights
## Returns the TE, NDE and NIE on the link scale with sandwich standard errors.
fit_federated_renewable_nei <- function(batches, confounders,
                                        family = c("gaussian", "binomial"),
                                        id_var = "ID",
                                        site_order = "largest_first",
                                        weight_var = NULL,
                                        tol = 1e-8, maxit = 200) {
  link    <- glm_link(match.arg(family))
  f       <- nei_formulas(confounders)
  batches <- order_sites(batches, id_var, site_order)

  ## Step 1: outcome model, one renewable pass
  p_a     <- ncol(mm_from_formula(f$out_f, batches[[1]])$X)
  fit_out <- fit_online_reg_cluster(
    batches, function(d, th) out_USM_cluster(d, f$out_f, th, id_var, link, weight_var),
    p_a, tol, maxit)
  alpha <- fit_out$theta

  ## Step 2: local expansion with the broadcast alpha
  exp_batches <- lapply(batches, expand_imputed_batch_nei,
                        alpha = alpha, out_f = f$out_f, link = link)

  ## Step 3: natural effect model, one renewable pass
  cn_eta  <- colnames(mm_from_formula(f$nem_f, exp_batches[[1]])$X)
  fit_nem <- fit_online_reg_cluster(
    exp_batches, function(d, th) nem_USM_cluster(d, f$nem_f, th, id_var, link, weight_var),
    length(cn_eta), tol, maxit)
  eta <- setNames(fit_nem$theta, cn_eta)

  ## Variance round: joint sandwich variance at the final estimates
  V   <- compute_joint_sandwich_nei(batches, alpha, eta, f$out_f, f$nem_f, id_var, link,
                                    weight_var)
  i_a <- which(cn_eta == "a"); i_s <- which(cn_eta == "a_star")
  Ve  <- V$Veta
  dimnames(Ve) <- list(cn_eta, cn_eta)
  list(
    est = c(TE  = unname(eta[i_a] + eta[i_s]),
            NDE = unname(eta[i_a]),
            NIE = unname(eta[i_s])),
    se  = c(TE  = sqrt(max(Ve[i_a, i_a] + Ve[i_s, i_s] + 2 * Ve[i_a, i_s], 0)),
            NDE = sqrt(max(Ve[i_a, i_a], 0)),
            NIE = sqrt(max(Ve[i_s, i_s], 0))),
    alpha = alpha, eta = eta, vcov_eta = Ve,
    bread = V$bread, meat = V$meat,                    # of the stacked equations (alpha, eta)
    converged  = fit_out$converged && fit_nem$converged,
    site_order = names(batches)
  )
}

## ---- Standard errors that leave out a part of the proposed variance ----------------
## For comparison only (scenario A): the point estimate is that of `fit`; the three
## standard errors below drop one or both features of the joint sandwich.
##   no_propagation  the imputed responses are treated as fixed data: the sandwich of
##                   the natural effect model alone, A_ee^-1 B_ee A_ee^-T, without the
##                   off-diagonal bread block that carries the uncertainty of alpha-hat
##   no_clustering   the joint sandwich with every mediator-outcome pair as its own
##                   cluster (pair_var), so pairs of one patient count as independent
##   neither         both
## batches must be the data the fit was computed from; pair_var names a column that
## identifies the pair (the observed and the counterfactual row of a pair share it).
nei_alternative_se <- function(batches, fit, confounders, family = c("gaussian", "binomial"),
                               pair_var = "pair_id", weight_var = NULL) {
  link <- glm_link(match.arg(family))
  f    <- nei_formulas(confounders)
  p_a  <- length(fit$alpha); idx_e <- p_a + seq_along(fit$eta)
  i_a  <- which(names(fit$eta) == "a"); i_s <- which(names(fit$eta) == "a_star")
  se_effects <- function(Ve) c(
    TE  = sqrt(max(Ve[i_a, i_a] + Ve[i_s, i_s] + 2 * Ve[i_a, i_s], 0)),
    NDE = sqrt(max(Ve[i_a, i_a], 0)),
    NIE = sqrt(max(Ve[i_s, i_s], 0)))
  nem_only <- function(bread, meat) {                  # A_ee^-1 B_ee A_ee^-T
    Ainv <- solve(bread[idx_e, idx_e, drop = FALSE])
    Ainv %*% meat[idx_e, idx_e, drop = FALSE] %*% t(Ainv)
  }
  by_pair <- compute_joint_sandwich_nei(batches, fit$alpha, fit$eta, f$out_f, f$nem_f,
                                        pair_var, link, weight_var)
  list(no_propagation = se_effects(nem_only(fit$bread, fit$meat)),
       no_clustering  = se_effects(by_pair$Veta),
       neither        = se_effects(nem_only(by_pair$bread, by_pair$meat)))
}
