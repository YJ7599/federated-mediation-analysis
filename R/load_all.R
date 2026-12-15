## =====================================================================
## load_all.R
## Loads the source code. Run every script from the repository root.
## =====================================================================
if (!file.exists(file.path("R", "load_all.R"))) {
  stop("Run the scripts from the repository root (the folder holding run_all.R).")
}
for (f in c("utils.R", "renewable.R", "nei_estimator.R", "dgp.R", "truth.R",
            "simulation_tools.R")) {
  source(file.path("R", f))
}
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
CONFOUNDERS <- paste0("X", 1:10)
