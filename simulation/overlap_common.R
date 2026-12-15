## =====================================================================
## overlap_common.R
## The analyses and the per-replicate output shared by the two overlap
## scripts (scenarioB_overlap.R and scenarioC_informative_overlap.R).
## =====================================================================

## Four analyses of one overlap data set (identity link). The first three give
## every pair the weight 1 and differ in the cluster of the sandwich variance;
## the fourth weights each pair by 1 / (pairs of the patient over all sites).
fit_overlap_analyses <- function(dat) {
  sites <- split(dat, dat$site)
  list(
    "Federated, unlinked" = safe_fit(sites, CONFOUNDERS, family = "gaussian",
                                     id_var = "local_id", site_order = "largest_first"),
    "Pooled, unlinked"    = safe_fit(list(dat), CONFOUNDERS, family = "gaussian",
                                     id_var = "local_id"),
    "Pooled, linked"      = safe_fit(list(dat), CONFOUNDERS, family = "gaussian",
                                     id_var = "global_id"),
    "Pooled, linked, patient-weighted" =
                            safe_fit(list(dat), CONFOUNDERS, family = "gaussian",
                                     id_var = "global_id", weight_var = "inv_pairs_patient"))
}

## Rows of one replicate: who the multi-site patients are, then one row per
## analysis and effect
overlap_rows <- function(dat, truth) {
  multi <- dat$n_sites > 1                              # records of multi-site patients
  cbind(n_patients = length(unique(dat$global_id)), n_site_records = nrow(dat),
        share_multi = attr(dat, "overlap_check")[["share_multi"]],
        mean_M_multi = mean(dat$M[multi]), mean_M_single = mean(dat$M[!multi]),
        mean_Y_multi = mean(dat$Y[multi]), mean_Y_single = mean(dat$Y[!multi]),
        fits_to_rows(fit_overlap_analyses(dat), truth), row.names = NULL)
}

## Who the multi-site patients are: one row per replicate, averaged by setting
overlap_check_table <- function(raw, by) {
  rep_rows <- raw[raw$method == "Pooled, unlinked" & raw$effect == "TE", ]
  rep_rows |>
    dplyr::group_by(dplyr::across(dplyr::all_of(by))) |>
    dplyr::summarise(n_rep = dplyr::n(), share_multi = mean(share_multi),
                     n_site_records = mean(n_site_records),
                     mean_M_multi = mean(mean_M_multi), mean_M_single = mean(mean_M_single),
                     mean_Y_multi = mean(mean_Y_multi), mean_Y_single = mean(mean_Y_single),
                     .groups = "drop") |>
    as.data.frame()
}
