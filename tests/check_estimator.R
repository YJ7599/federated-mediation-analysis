## =====================================================================
## check_estimator.R
## Numerical checks of the source code against independent computations.
## Every check stops with an error if it fails.
##
##   1  Identity link: the federated estimate and its sandwich SE equal the
##      pooled ones for every site order (the renewable update is exact).
##   2  Pooled point estimates equal those of stats::lm / stats::glm fitted
##      to the same (expanded) data, for both links.
##   3  The bread of the joint sandwich equals minus the numerical
##      derivative of the stacked estimating function (both links); this
##      covers the block that carries the outcome-model uncertainty into
##      the natural effect model.
##   4  The patient-clustered meat equals a direct computation.
##   5  Row weights: unit weights change nothing; integer weights equal
##      repeating the rows.
##   6  Logit link: the federated estimate is close to, but not equal to,
##      the pooled estimate, and depends on the site order.
##   7  The true effects for the binary outcome equal a patient-by-patient numerical
##      integration, and approach the structural log odds ratios for a rare outcome.
##   8  The binary intercepts give the stated event rates.
##   9  Fixed site sizes and the eligible-first site order.
##  10  Replicates are returned as computed, and the box plot summaries
##      equal a direct computation.
##  11  The standard errors that leave out a part of the proposed variance
##      (scenario A) equal a closed-form computation for the identity link.
##
## Run from the repository root:  Rscript tests/check_estimator.R
## =====================================================================
source(file.path("R", "load_all.R"))

check <- function(label, condition, detail = "") {
  if (!isTRUE(condition)) stop("FAILED: ", label, " ", detail, call. = FALSE)
  cat(sprintf("  ok  %-62s %s\n", label, detail))
}
max_abs <- function(a, b) max(abs(unname(a) - unname(b)))

set.seed(101)
par_c <- dgp_parameters("continuous")
par_b <- dgp_parameters("binary", event_rate = 0.2)
dat_c <- simulate_network(6, par_c, n_min = 80, n_max = 400)
dat_b <- simulate_network(6, par_b, n_min = 80, n_max = 400)
f     <- nei_formulas(CONFOUNDERS)

## independent pooled computation with lm / glm
reference_fit <- function(dat, family) {
  fam   <- if (family == "binomial") quasibinomial() else gaussian()
  out   <- glm(f$out_f, data = dat, family = fam)
  obs   <- dat; obs$a <- dat$A;     obs$a_star <- dat$A; obs$Y_dag <- dat$Y
  cf    <- dat; cf$a  <- 1 - dat$A; cf$a_star  <- dat$A
  cf_ev <- dat; cf_ev$A <- 1 - dat$A
  cf$Y_dag <- predict(out, newdata = cf_ev, type = "response")
  nem   <- glm(f$nem_f, data = rbind(obs, cf), family = fam)
  list(alpha = coef(out), eta = coef(nem))
}

## stacked estimating function, written directly from its definition
stacked_score <- function(theta, dat, family) {
  inv   <- if (family == "binomial") plogis else identity
  p_a   <- length(CONFOUNDERS) + 3
  alpha <- theta[seq_len(p_a)]; eta <- theta[-seq_len(p_a)]
  Xy    <- cbind(1, dat$A, dat$M, as.matrix(dat[, CONFOUNDERS]))
  U_a   <- Xy * (dat$Y - inv(drop(Xy %*% alpha)))
  Xcf   <- cbind(1, 1 - dat$A, dat$M, as.matrix(dat[, CONFOUNDERS]))
  y_cf  <- inv(drop(Xcf %*% alpha))
  Xn_o  <- cbind(1, dat$A,     dat$A, as.matrix(dat[, CONFOUNDERS]))
  Xn_c  <- cbind(1, 1 - dat$A, dat$A, as.matrix(dat[, CONFOUNDERS]))
  U_e   <- Xn_o * (dat$Y - inv(drop(Xn_o %*% eta))) + Xn_c * (y_cf - inv(drop(Xn_c %*% eta)))
  cbind(U_a, U_e)                                   # one row per pair
}

for (family in c("gaussian", "binomial")) {
  cat(sprintf("\n%s link\n", if (family == "gaussian") "Identity" else "Logit"))
  dat    <- if (family == "gaussian") dat_c else dat_b
  sites  <- split(dat, dat$site)
  pooled <- fit_federated_renewable_nei(list(dat), CONFOUNDERS, family, id_var = "ID")
  ref    <- reference_fit(dat, family)
  link   <- glm_link(family)

  ## 2
  check("pooled alpha equals glm", max_abs(pooled$alpha, ref$alpha) < 1e-6,
        sprintf("max diff %.1e", max_abs(pooled$alpha, ref$alpha)))
  check("pooled eta equals glm on the expanded data", max_abs(pooled$eta, ref$eta) < 1e-6,
        sprintf("max diff %.1e", max_abs(pooled$eta, ref$eta)))

  ## 3 and 4
  parts <- batch_USM_sum_nei_cluster(dat, pooled$alpha, pooled$eta, f$out_f, f$nem_f, "ID", link)
  theta <- c(pooled$alpha, pooled$eta)
  num_jac <- sapply(seq_along(theta), function(j) {
    h <- 1e-5 * max(1, abs(theta[j])); up <- theta; dn <- theta
    up[j] <- up[j] + h; dn[j] <- dn[j] - h
    (colSums(stacked_score(up, dat, family)) - colSums(stacked_score(dn, dat, family))) / (2 * h)
  })
  rel <- max(abs(parts$Ssum + num_jac)) / max(abs(parts$Ssum))
  check("bread equals minus the numerical Jacobian", rel < 1e-6, sprintf("relative diff %.1e", rel))
  meat <- crossprod(rowsum(stacked_score(theta, dat, family), dat$ID))
  rel  <- max(abs(parts$Msum - meat)) / max(abs(meat))
  check("patient-clustered meat equals direct computation", rel < 1e-8,
        sprintf("relative diff %.1e", rel))
  V   <- solve(parts$Ssum) %*% meat %*% t(solve(parts$Ssum))
  i_a <- length(pooled$alpha) + 2; i_s <- i_a + 1
  se_direct <- sqrt(c(V[i_a, i_a] + V[i_s, i_s] + 2 * V[i_a, i_s], V[i_a, i_a], V[i_s, i_s]))
  check("reported SEs equal the direct sandwich", max_abs(pooled$se, se_direct) < 1e-8,
        sprintf("max diff %.1e", max_abs(pooled$se, se_direct)))

  ## 5
  dat$w_one <- 1
  w1 <- fit_federated_renewable_nei(list(dat), CONFOUNDERS, family, id_var = "ID",
                                    weight_var = "w_one")
  check("unit weights change nothing",
        identical(w1$est, pooled$est) && identical(w1$se, pooled$se))
  dat$w_int <- 1 + (as.integer(dat$ID) %% 3)
  w_int <- fit_federated_renewable_nei(list(dat), CONFOUNDERS, family, id_var = "ID",
                                       weight_var = "w_int")
  w_rep <- fit_federated_renewable_nei(list(dat[rep(seq_len(nrow(dat)), dat$w_int), ]),
                                       CONFOUNDERS, family, id_var = "ID")
  d <- max(max_abs(w_int$est, w_rep$est), max_abs(w_int$se, w_rep$se))
  check("integer weights equal repeated rows (estimates and SEs)", d < 1e-6,
        sprintf("max diff %.1e", d))

  ## 1 and 6
  set.seed(7)
  diffs <- sapply(c("largest_first", "smallest_first", "random"), function(o) {
    fed <- fit_federated_renewable_nei(sites, CONFOUNDERS, family, id_var = "ID", site_order = o)
    c(est = max_abs(fed$est, pooled$est), se = max_abs(fed$se, pooled$se))
  })
  if (family == "gaussian") {
    check("federated equals pooled for every site order", max(diffs) < 1e-8,
          sprintf("max diff %.1e", max(diffs)))
  } else {
    check("federated is close to pooled (largest site first)",
          diffs["est", "largest_first"] < 0.05,
          sprintf("max diff %.1e", diffs["est", "largest_first"]))
    check("federated differs from pooled and depends on the order",
          all(diffs["est", ] > 1e-8) &&
            abs(diffs["est", "largest_first"] - diffs["est", "smallest_first"]) > 1e-10,
          sprintf("largest %.1e, smallest %.1e", diffs["est", "largest_first"],
                  diffs["est", "smallest_first"]))
  }

}

## 7
cat("\nTrue effects for the binary outcome\n")
par_r <- dgp_parameters("binary", event_rate = 0.05)
s_M   <- par_r$bM * sqrt(par_r$sd_u_M^2 + par_r$sd_e_M^2)
c_try <- c(-9, -5.5, -3, -1, 0.5, 2)
direct <- vapply(c_try, function(cc) integrate(function(z) plogis(cc + s_M * z) * dnorm(z),
                                               -Inf, Inf, rel.tol = 1e-12)$value, numeric(1))
check("logistic-normal mean equals numerical integration",
      max_abs(logistic_normal_mean(c_try, s_M), direct) < 1e-8,
      sprintf("max diff %.1e", max_abs(logistic_normal_mean(c_try, s_M), direct)))
## the same effects, patient by patient, with stats::integrate
tr <- true_effects_binary(par_r, n_patients = 1500, seed = 5)
set.seed(5)
X5 <- draw_confounders(1500, par_r); A5 <- draw_treatment(X5, par_r)
p_direct <- function(a, a_star) vapply(seq_len(nrow(X5)), function(i) {
  cc <- par_r$b0 + par_r$bA * a + par_r$bM * (par_r$g0 + par_r$gA * a_star + sum(X5[i, ] * par_r$gamma_M)) +
    sum(X5[i, ] * par_r$gamma_Y)
  integrate(function(z) plogis(cc + s_M * z) * dnorm(z), -Inf, Inf, rel.tol = 1e-10)$value
}, numeric(1))
L00 <- qlogis(p_direct(0, 0)); L10 <- qlogis(p_direct(1, 0)); L11 <- qlogis(p_direct(1, 1))
d <- max_abs(tr$effects, c(mean(L11 - L00), mean(L10 - L00), mean(L11 - L10)))
check("true effects equal a patient-by-patient integration", d < 1e-7, sprintf("max diff %.1e", d))
check("TE = NDE + NIE", abs(tr$effects[["TE"]] - tr$effects[["NDE"]] - tr$effects[["NIE"]]) < 1e-12)
## rare outcome: true effects and working-model limit approach bA and bM * gA
par_rare <- par_r; par_rare$b0 <- -10
tr_rare  <- true_effects_binary(par_rare, n_patients = 2e5)
lim_rare <- working_model_limit_binary(par_rare, n_pairs = 2e5)
check("rare outcome: true effects approach the structural log odds ratios",
      max_abs(tr_rare$effects[c("NDE", "NIE")], c(par_r$bA, par_r$bM * par_r$gA)) < 0.005,
      sprintf("NDE %.4f, NIE %.4f", tr_rare$effects[["NDE"]], tr_rare$effects[["NIE"]]))
check("rare outcome: working-model limit approaches them too",
      max_abs(lim_rare$effects[c("NDE", "NIE")], c(par_r$bA, par_r$bM * par_r$gA)) < 0.005,
      sprintf("NDE %.4f, NIE %.4f", lim_rare$effects[["NDE"]], lim_rare$effects[["NIE"]]))
tr5  <- true_effects_binary(par_r, n_patients = 2e5)
lim5 <- working_model_limit_binary(par_r, n_pairs = 5e5)
check("5% events: realised event rate", abs(tr5$event_rate - 0.05) < 0.002,
      sprintf("%.4f", tr5$event_rate))
check("5% events: working-model limit within 0.02 of the true effects",
      max_abs(lim5$effects, tr5$effects) < 0.02,
      sprintf("max diff %.4f", max_abs(lim5$effects, tr5$effects)))

## 8
cat("\nBinary event rates\n")
for (rate in as.numeric(names(BINARY_INTERCEPT))) {
  b0 <- calibrate_binary_intercept(rate, n = 1e6)
  check(sprintf("intercept for a %.0f%% event rate", 100 * rate),
        abs(b0 - BINARY_INTERCEPT[[as.character(rate)]]) < 0.01,
        sprintf("root %.3f, constant %.3f", b0, BINARY_INTERCEPT[[as.character(rate)]]))
}
## 9
cat("\nFixed site sizes and eligible-first order\n")
for (K in c(5, 10)) {
  n_site <- fixed_site_sizes(K)
  check(sprintf("K = %d: fixed sizes sum to 5000 and decrease", K),
        sum(n_site) == 5000 && !is.unsorted(rev(n_site)))
  set.seed(300 + K)
  d <- simulate_network(K, par_b, R_min = 1, R_max = 1, n_site = n_site)
  check(sprintf("K = %d: simulated sites have the fixed sizes, one pair per patient", K),
        all(as.numeric(table(d$site)) == n_site) && !any(duplicated(d$ID)))
  s <- split(d, d$site)
  direct <- vapply(s, function(x) min(sum(x$Y), sum(1 - x$Y)), numeric(1))
  ok_perm <- TRUE; ok_first <- TRUE; firsts <- integer(0)
  for (i in 1:200) {
    o <- eligible_first_order(s, min_events = 26)
    ok_perm  <- ok_perm  && identical(sort(as.integer(o)), seq_len(K))
    ok_first <- ok_first && direct[[o[1]]] >= 26
    firsts   <- c(firsts, o[1])
  }
  check(sprintf("K = %d: eligible-first order is a permutation", K), ok_perm)
  check(sprintf("K = %d: its first site has >= 26 of the rarer outcome", K), ok_first)
  check(sprintf("K = %d: every eligible site is used as first site, no other", K),
        setequal(unique(firsts), which(direct >= 26)),
        sprintf("%d eligible", sum(direct >= 26)))
  check(sprintf("K = %d: reported counts equal a direct count", K),
        all(attr(o, "rarer_count") == direct) && attr(o, "n_eligible") == sum(direct >= 26) &&
          !attr(o, "fallback"))
  o <- eligible_first_order(s, min_events = 1e6)
  check(sprintf("K = %d: with no eligible site the largest site starts", K),
        attr(o, "fallback") && o[1] == which.max(n_site) && attr(o, "n_eligible") == 0)
}

## overlap data: record and patient weights
set.seed(21)
ov <- simulate_informative_overlap_network(3000, 10, 0.30, par_c, depends_on = "mediator",
                                           odds_ratio = 3, R_min = 1, R_max = 1)
check("overlap data: patient weights sum to 1 within every patient",
      max(abs(tapply(ov$inv_pairs_patient, ov$global_id, sum) - 1)) < 1e-12)
check("overlap data: realised share of multi-site patients",
      abs(mean(tapply(ov$n_sites, ov$global_id, max) > 1) - 0.30) < 0.03 &&
        attr(ov, "overlap_check")[["mean_Z_multi"]] > attr(ov, "overlap_check")[["mean_Z_single"]],
      sprintf("%.3f", mean(tapply(ov$n_sites, ov$global_id, max) > 1)))

## 10
cat("\nReplicates in memory and their summaries\n")
rep_fun <- function(b) {
  set.seed(400 + b)
  d <- simulate_network(5, par_b, R_min = 1, R_max = 1, n_site = c(400, 300, 200, 150, 150))
  fits <- list("Pooled" = safe_fit(list(d), CONFOUNDERS, family = "binomial", id_var = "ID"),
               "Fails"  = safe_fit(list(d[0, ]), CONFOUNDERS, family = "binomial", id_var = "ID"))
  cbind(sim = b, fits_to_rows(fits, c(TE = 0, NDE = 0, NIE = 0)), row.names = NULL)
}
back   <- run_scenario(3, rep_fun, n_cores = 1)
direct <- do.call(rbind, lapply(1:3, rep_fun))
check("run_scenario returns the replicates as computed",
      max_abs(back$est[back$ok], direct$est[direct$ok]) < 1e-12 &&
        max_abs(back$se[back$ok], direct$se[direct$ok]) < 1e-12 &&
        identical(back$ok, direct$ok) && identical(back$error, direct$error) &&
        all(!back$ok[back$method == "Fails"]))
check("a replicate that stops with an error stops the run",
      inherits(tryCatch(run_scenario(2, function(b) stop("no data"), n_cores = 1),
                        error = function(e) e), "error"))
local({
  set.seed(7)
  toy <- data.frame(g = rep(c("a", "b"), each = 200), method = "m", effect = "TE", truth = 1,
                    est = 1 + c(rnorm(200), rt(200, 3)), se = 1, cover = 1L, ok = TRUE, converged = TRUE)
  toy$ok[1:5] <- FALSE                                   # fits that are not usable are left out
  bx  <- summarise_boxplot(toy, c("g", "method", "effect"))
  q   <- t(sapply(split(toy[toy$ok, ], toy$g[toy$ok]), function(d) quantile(d$est - d$truth, c(.25, .5, .75))))
  check("box plot quartiles equal stats::quantile over usable fits",
        max_abs(as.matrix(bx$box[, c("q25", "median", "q75")]), q) < 1e-12 && all(bx$box$n == c(195, 200)))
  lo <- q[, 1] - 1.5 * (q[, 3] - q[, 1]); hi <- q[, 3] + 1.5 * (q[, 3] - q[, 1])
  dev <- split(toy$est[toy$ok] - 1, toy$g[toy$ok])
  check("whiskers and outliers follow the 1.5 interquartile-range rule",
        all(mapply(function(d, l, h, wl, wh, n) wl == min(d[d >= l]) && wh == max(d[d <= h]) &&
                     n == sum(d < l | d > h), dev, lo, hi, bx$box$whisker_low, bx$box$whisker_high,
                   bx$box$n_outliers)) &&
          nrow(bx$outliers) == sum(bx$box$n_outliers))
})

## 11
cat("\nStandard errors that leave out a part of the proposed variance (identity link)\n")
local({
  dat <- dat_c; dat$pair_id <- seq_len(nrow(dat))
  fit <- fit_federated_renewable_nei(split(dat, dat$site), CONFOUNDERS, "gaussian", id_var = "ID")
  alt <- nei_alternative_se(split(dat, dat$site), fit, CONFOUNDERS, "gaussian", pair_var = "pair_id")
  ## closed form by ordinary least squares: influence of each pair on eta-hat, with
  ## and without the term that comes from alpha-hat, summed by patient or left by pair
  Xc <- as.matrix(dat[, CONFOUNDERS]); A <- dat$A
  Xo <- cbind(1, A, dat$M, Xc); Aaa <- crossprod(Xo)
  alpha <- solve(Aaa, crossprod(Xo, dat$Y)); res_y <- drop(dat$Y - Xo %*% alpha)
  Xt <- cbind(1, 1 - A, dat$M, Xc); y_cf <- drop(Xt %*% alpha)
  Zo <- cbind(1, A, A, Xc); Zc <- cbind(1, 1 - A, A, Xc); Aee <- crossprod(Zo) + crossprod(Zc)
  eta <- solve(Aee, crossprod(Zo, dat$Y) + crossprod(Zc, y_cf))
  psi  <- Zo * drop(dat$Y - Zo %*% eta) + Zc * drop(y_cf - Zc %*% eta)
  prop <- (Xo * res_y) %*% solve(Aaa, t(crossprod(Zc, Xt)))
  se_of <- function(infl, cluster) {
    V <- crossprod(rowsum(infl %*% solve(Aee), cluster))
    c(TE = sqrt(V[2, 2] + V[3, 3] + 2 * V[2, 3]), NDE = sqrt(V[2, 2]), NIE = sqrt(V[3, 3]))
  }
  d0 <- max_abs(fit$se, se_of(psi + prop, dat$ID))
  check("proposed SE equals the closed form", d0 < 1e-8, sprintf("max diff %.1e", d0))
  d1 <- max_abs(alt$no_propagation, se_of(psi, dat$ID))
  check("SE without propagation equals the closed form", d1 < 1e-8, sprintf("max diff %.1e", d1))
  d2 <- max_abs(alt$no_clustering, se_of(psi + prop, dat$pair_id))
  check("SE without patient clustering equals the closed form", d2 < 1e-8, sprintf("max diff %.1e", d2))
  d3 <- max_abs(alt$neither, se_of(psi, dat$pair_id))
  check("SE without either equals the closed form", d3 < 1e-8, sprintf("max diff %.1e", d3))
  one <- dat[!duplicated(dat$ID), ]
  f1  <- fit_federated_renewable_nei(list(one), CONFOUNDERS, "gaussian", id_var = "ID")
  a1  <- nei_alternative_se(list(one), f1, CONFOUNDERS, "gaussian", pair_var = "pair_id")
  check("one pair per patient: pair clustering equals patient clustering",
        max_abs(a1$no_clustering, f1$se) < 1e-12)
  check("the alternatives differ from the proposed SE",
        all(abs(alt$no_propagation - fit$se)[c("NDE", "NIE")] > 1e-4) &&
          all(abs(alt$no_clustering - fit$se) > 1e-4))
})

cat("\nAll checks passed.\n")
