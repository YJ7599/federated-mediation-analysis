## =====================================================================
## simulation_tools.R
## Running replicates in parallel and summarizing performance.
## =====================================================================

## Number of cores: the environment variable SIM_CORES, else all cores of the machine
get_n_cores <- function(default = parallel::detectCores()) {
  v <- Sys.getenv("SIM_CORES", "")
  n <- if (nzchar(v)) as.integer(v) else as.integer(default)
  if (.Platform$OS.type == "windows") n <- 1L         # no forking on Windows
  max(1L, n)
}

## Replicates per scenario: the paper's value unless SIM_B is set (for tests)
get_B <- function(B_paper) {
  v <- Sys.getenv("SIM_B", "")
  if (nzchar(v)) as.integer(v) else as.integer(B_paper)
}

## Fit with error capture: returns the fit or a character error message
safe_fit <- function(...) {
  tryCatch(fit_federated_renewable_nei(...), error = function(e) conditionMessage(e))
}

## One long-format block (one row per effect) for each fitted method.
##   truth  named vector (TE, NDE, NIE) of reference values
fits_to_rows <- function(fits, truth) {
  rows <- lapply(names(fits), function(m) {
    f   <- fits[[m]]
    tr  <- truth
    ok  <- is.list(f)
    est <- if (ok) f$est[names(tr)] else rep(NA_real_, length(tr))
    se  <- if (ok) f$se[names(tr)]  else rep(NA_real_, length(tr))
    good <- ok & is.finite(est) & is.finite(se) & se > 0
    data.frame(method = m, effect = names(tr), truth = unname(tr),
               est = unname(est), se = unname(se),
               cover = ifelse(good, covers(est, se, tr), NA_integer_),
               ok = good,
               converged = if (ok) f$converged else FALSE,
               error = if (ok) "" else f,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

## ---- running the replicates of one scenario ---------------------------------------
## Run replicates 1..B of one scenario on n_cores forked workers and return their
## rows in one data frame. rep_fun(b) must set its own seed, so the results do not
## depend on n_cores. The replicates are kept in memory only; the scripts write
## summary tables (save_result), not one file per replicate.
run_scenario <- function(B, rep_fun, n_cores) {
  one <- function(b) tryCatch(rep_fun(b), error = function(e) conditionMessage(e))
  res <- if (n_cores > 1) {
    parallel::mclapply(seq_len(B), one, mc.cores = n_cores)
  } else {
    lapply(seq_len(B), one)
  }
  done <- vapply(res, is.data.frame, logical(1))
  if (!all(done)) {
    msg <- unique(vapply(res[!done], function(x) paste(as.character(x), collapse = " "), character(1)))
    stop(sum(!done), " of ", B, " replicate(s) did not finish (replicates ",
         paste(utils::head(which(!done), 10), collapse = ", "), "): ",
         paste(utils::head(msg, 3), collapse = " | "))
  }
  do.call(rbind, res)
}

## A fit is summarized when it returned finite estimates (and finite SEs,
## where the method reports them) and its iterations converged; the others
## are counted separately (n_failed, n_nonconverged) and never dropped silently.
usable_fit <- function(raw) raw$ok & as.logical(raw$converged)

## Performance by group: bias, empirical SD, mean SE, RMSE, coverage
## (with Monte Carlo SEs and a Wilson interval) and mean CI width, over
## usable fits; n_failed and n_nonconverged count the fits left out
summarise_performance <- function(raw, group_vars, level = 0.95) {
  z <- qnorm(1 - (1 - level) / 2)
  raw$use <- usable_fit(raw)
  out <- raw |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) |>
    dplyr::summarise(
      n_rep          = sum(use),
      n_failed       = sum(!ok),
      n_nonconverged = sum(ok & !use),
      true_value     = dplyr::first(truth),
      mean_est       = mean(est[use]),
      bias           = mean(est[use] - truth[use]),
      mcse_bias      = sd(est[use]) / sqrt(sum(use)),
      emp_sd         = sd(est[use]),
      mean_se        = mean(se[use]),
      se_over_sd     = mean(se[use]) / sd(est[use]),
      rmse           = sqrt(mean((est[use] - truth[use])^2)),
      coverage       = mean(cover[use]),
      mean_ci_width  = mean(2 * z * se[use]),
      .groups = "drop")
  ci <- wilson_ci(out$coverage, out$n_rep, level)
  out$mcse_coverage <- sqrt(out$coverage * (1 - out$coverage) / out$n_rep)
  out$coverage_lo   <- ci[, "lower"]
  out$coverage_hi   <- ci[, "upper"]
  as.data.frame(out)
}

## Summary of the distribution of estimate minus true value, by group, over usable
## fits: the five numbers of a box plot (quartiles by quantile type 7; whiskers at
## the most extreme values within 1.5 interquartile ranges of the box) and the
## values beyond the whiskers. figures/make_figures.R computes them from the
## replicates held in memory; they are not written to disk.
## Returns list(box = one row per group, outliers = one row per value beyond a whisker).
summarise_boxplot <- function(raw, group_vars) {
  raw <- raw[usable_fit(raw), ]
  raw$deviation <- raw$est - raw$truth
  key    <- interaction(raw[, group_vars], drop = TRUE, lex.order = TRUE)
  pieces <- split(raw, key)
  one <- function(d) {
    q     <- unname(stats::quantile(d$deviation, c(0.25, 0.5, 0.75), type = 7))
    fence <- 1.5 * (q[3] - q[1])
    out   <- d$deviation < q[1] - fence | d$deviation > q[3] + fence
    list(box = cbind(d[1, group_vars, drop = FALSE], n = nrow(d),
                     whisker_low = min(d$deviation[!out]), q25 = q[1], median = q[2], q75 = q[3],
                     whisker_high = max(d$deviation[!out]), n_outliers = sum(out), row.names = NULL),
         outliers = if (any(out)) cbind(d[out, group_vars, drop = FALSE],
                                        deviation = d$deviation[out], row.names = NULL) else NULL)
  }
  res <- lapply(pieces, one)
  list(box      = do.call(rbind, c(lapply(res, `[[`, "box"), make.row.names = FALSE)),
       outliers = do.call(rbind, c(lapply(res, `[[`, "outliers"), make.row.names = FALSE)))
}

## Largest and mean absolute difference between two methods, replicate by
## replicate (e.g. federated vs pooled), over replicates where both fits are
## usable; n_nonconverged counts the replicates where `method` did not converge
compare_methods <- function(raw, method, reference, by) {
  keys <- c(by, "sim", "effect")
  use  <- usable_fit(raw)
  a <- raw[raw$method == method    & use, c(keys, "est", "se")]
  r <- raw[raw$method == reference & use, c(keys, "est", "se")]
  nc <- raw[raw$method == method & raw$ok & !use, c(by, "effect")]
  nc <- if (nrow(nc)) aggregate(list(n_nonconverged = rep(1, nrow(nc))), nc, sum) else NULL
  m <- merge(a, r, by = keys, suffixes = c("", "_ref"))
  out <- m |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(by, "effect")))) |>
    dplyr::summarise(method = method, reference = reference,
                     n_compared        = dplyr::n(),
                     max_abs_diff_est  = max(abs(est - est_ref)),
                     mean_abs_diff_est = mean(abs(est - est_ref)),
                     max_abs_diff_se   = max(abs(se - se_ref)),
                     .groups = "drop") |>
    as.data.frame()
  out$n_nonconverged <- 0L
  if (!is.null(nc)) {
    hit <- match(do.call(paste, out[, c(by, "effect")]), do.call(paste, nc[, c(by, "effect")]))
    out$n_nonconverged[!is.na(hit)] <- nc$n_nonconverged[hit[!is.na(hit)]]
  }
  out
}

## Write a data frame to results/<name>.csv and report it
save_result <- function(x, name, dir = "results") {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(dir, paste0(name, ".csv"))
  write.csv(x, path, row.names = FALSE)
  message("  wrote ", path)
  invisible(path)
}

elapsed_min <- function(t0) as.numeric(difftime(Sys.time(), t0, units = "mins"))

## ---- reference values for the binary outcome (scenario D) ---------------------------
## One table with, for each event rate, the true natural effects (integration,
## R/truth.R) and the large-sample limit of the working natural effect model.
## Scenario D prints it and takes the true effects from it.
binary_reference_table <- function(event_rates, n_patients = 2e6, n_pairs = 5e6) {
  rows <- lapply(event_rates, function(rate) {
    par   <- dgp_parameters("binary", event_rate = rate)
    true  <- true_effects_binary(par, n_patients = n_patients)
    limit <- working_model_limit_binary(par, n_pairs = n_pairs)
    data.frame(event_rate = rate, effect = names(true$effects),
               true_effect = unname(true$effects),
               sd_over_patients = unname(true$sd_over_patients[names(true$effects)]),
               working_model_limit = unname(limit$effects[names(true$effects)]),
               limit_minus_true = unname(limit$effects[names(true$effects)] - true$effects),
               NDE_mediator_as_treated = true$alternative[["NDE_mediator_as_treated"]],
               NIE_treatment_at_0 = true$alternative[["NIE_treatment_at_0"]],
               realised_event_rate = true$event_rate,
               n_patients_true = true$n_patients, n_pairs_limit = limit$n_pairs)
  })
  do.call(rbind, rows)
}

## Named vector (TE, NDE, NIE) of the true effects at one event rate
truth_vector <- function(reference_tab, event_rate) {
  rows <- reference_tab[abs(reference_tab$event_rate - event_rate) < 1e-9, ]
  setNames(rows$true_effect, rows$effect)[c("TE", "NDE", "NIE")]
}
