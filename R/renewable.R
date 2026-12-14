## =====================================================================
## renewable.R
## Sequential renewable estimating equations (Luo and Song, 2020).
##
## Sites are visited once, in a fixed order (by default from the largest
## to the smallest site). Site 1 solves its own estimating equation; site
## k > 1 solves
##
##     U_k(theta) - H_{1:(k-1)} (theta - theta_{k-1}) = 0,
##
## where theta_{k-1} and the cumulative information H_{1:(k-1)} are the
## only quantities received from the previous site. Newton iterations run
## within a site; no site is revisited (no iteration across sites).
##
## A site's estimating function is supplied as USM_fun(df, theta), which
## returns the summed score (Usum), the information (Ssum) and the
## patient-clustered outer product of the score (Msum).
## =====================================================================

## Score, information and patient-clustered meat from row-level scores
cluster_USM_from_scores <- function(score_mat, bread_mat, id) {
  Uc <- rowsum(score_mat, group = id)
  list(Usum = colSums(score_mat), Ssum = bread_mat, Msum = crossprod(Uc))
}

## Site 1: Newton-Raphson on the site's own estimating equation
newton_site_one_reg <- function(df, USM_fun, theta0, tol = 1e-8, maxit = 100) {
  theta     <- theta0
  converged <- FALSE
  for (it in seq_len(maxit)) {
    cur   <- USM_fun(df, theta)
    step  <- as.numeric(safe_solve(cur$Ssum, cur$Usum))
    theta <- theta + step
    if (max(abs(step)) < tol) { converged <- TRUE; break }
  }
  fin <- USM_fun(df, theta)
  list(theta = theta, Ssum = fin$Ssum, Msum = fin$Msum, converged = converged)
}

## Site k > 1: renewable Newton update from (theta_prev, Ssum_prev).
## The small ridge stabilizes each Newton step and does not change the
## solution of the renewable estimating equation.
renewable_newton_reg <- function(df_k, USM_fun, theta_prev, Ssum_prev,
                                 tol = 1e-8, maxit = 200, ridge = 1e-6) {
  theta     <- theta_prev
  converged <- FALSE
  for (it in seq_len(maxit)) {
    cur   <- USM_fun(df_k, theta)
    g     <- cur$Usum - drop(Ssum_prev %*% (theta - theta_prev))
    S_cur <- Ssum_prev + cur$Ssum
    diag(S_cur) <- diag(S_cur) + ridge
    step  <- tryCatch({
      R <- chol(S_cur)
      backsolve(R, forwardsolve(t(R), g))
    }, error = function(e) safe_solve(S_cur, g))
    step  <- as.numeric(step)
    theta <- theta + step
    if (max(abs(step)) < tol) { converged <- TRUE; break }
  }
  fin <- USM_fun(df_k, theta)
  list(theta = theta, Ssum_k = fin$Ssum, Msum_k = fin$Msum, converged = converged)
}

## Order the site list for the sequential pass.
##   "largest_first"  : decreasing number of patients (ties: number of rows)
##   "smallest_first" : increasing number of patients
##   "random"         : a random permutation (uses the current RNG state)
##   "as_given"       : keep the order of the list
order_sites <- function(batches, id_var = "ID",
                        site_order = c("largest_first", "smallest_first",
                                       "random", "as_given")) {
  site_order <- match.arg(site_order)
  if (site_order == "as_given" || length(batches) < 2) return(batches)
  if (site_order == "random") return(batches[sample.int(length(batches))])
  n_patients <- vapply(batches, function(d) length(unique(d[[id_var]])), numeric(1))
  n_rows     <- vapply(batches, nrow, numeric(1))
  o <- if (site_order == "largest_first") order(-n_patients, -n_rows) else order(n_patients, n_rows)
  batches[o]
}

## ---- a first site with enough outcome events (binary outcome) -----------------
## Site 1 solves its score equation on its own data. With too few events that
## fit is unstable, and the later updates start from a poor value. A site is
## therefore eligible to start the pass when the count of its rarer outcome
## category, min(events, non-events), is at least `min_events`. Sites can report
## this count as an aggregate number.

## Count of the rarer outcome category at each site (rows of the site data)
rarer_outcome_count <- function(batches, outcome = "Y") {
  vapply(batches, function(d) {
    events <- sum(d[[outcome]] == 1)
    min(events, nrow(d) - events)
  }, numeric(1))
}

## Site order with an eligible first site: the first site is drawn at random
## from the eligible sites, and the other sites follow in random order (uses
## the current RNG state). If no site is eligible, the largest site (most
## patients) starts and `fallback` is TRUE.
## Returns the permutation of seq_along(batches), with attributes
##   n_eligible, fallback, rarer_count (per site, in the order of `batches`)
eligible_first_order <- function(batches, min_events, outcome = "Y", id_var = "ID") {
  K        <- length(batches)
  rarer    <- rarer_outcome_count(batches, outcome)
  eligible <- which(rarer >= min_events)
  fallback <- length(eligible) == 0
  first <- if (fallback) {
    which.max(vapply(batches, function(d) length(unique(d[[id_var]])), numeric(1)))
  } else {
    eligible[sample.int(length(eligible), 1)]
  }
  rest <- setdiff(seq_len(K), first)
  ord  <- c(first, rest[sample.int(length(rest))])
  structure(ord, n_eligible = length(eligible), fallback = fallback, rarer_count = unname(rarer))
}

## One sequential renewable pass over an ordered list of sites
fit_online_reg_cluster <- function(batches, USM_fun, p, tol = 1e-8, maxit = 200) {
  first <- newton_site_one_reg(batches[[1]], USM_fun, rep(0, p), tol, maxit)
  theta <- first$theta
  Ssum  <- first$Ssum
  Msum  <- first$Msum
  conv  <- first$converged
  for (k in seq_along(batches)[-1]) {
    up    <- renewable_newton_reg(batches[[k]], USM_fun, theta, Ssum, tol, maxit)
    theta <- up$theta
    Ssum  <- Ssum + up$Ssum_k
    Msum  <- Msum + up$Msum_k
    conv  <- conv && up$converged
  }
  list(theta = theta, Ssum = Ssum, Msum = Msum, converged = conv)
}
