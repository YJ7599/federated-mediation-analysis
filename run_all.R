## =====================================================================
## run_all.R
## Reproduces every simulation result and figure of the manuscript.
##
##   Rscript run_all.R                        code checks, every scenario, figures
##   Rscript run_all.R scenarioA              selected parts only
##                                            (check, scenarioA, scenarioB, scenarioC,
##                                             scenarioD, figures)
##   SIM_CORES=8 Rscript run_all.R            number of cores (default: all cores)
##   SIM_B=20 Rscript run_all.R               quick test: 20 replicates per setting
##                                            (the manuscript uses 3000)
##   In an R session (e.g. RStudio):          source("run_all.R")
##
## Run from the repository root. The scenarios and the figures run in one R
## session: each scenario writes one table of summary statistics to results/
## (bias, empirical SD, mean SE, RMSE, coverage) and leaves its replicates in
## memory (replicates_A, ..., replicates_D), from which the figures are drawn.
## The replicates are not written to disk, so the figures need all four
## scenarios in the same session. Scenario C uses the replicates of scenario B.
## =====================================================================
PARTS <- list(
  check     = "tests/check_estimator.R",
  scenarioA = "simulation/scenarioA_continuous.R",            # continuous outcome
  scenarioB = "simulation/scenarioB_overlap.R",               # cross-site patient overlap
  scenarioC = "simulation/scenarioC_informative_overlap.R",   # strength of informative overlap
  scenarioD = "simulation/scenarioD_binary.R",                # binary outcome, 10% events
  figures   = "figures/make_figures.R"
)

if (!file.exists("run_all.R")) stop("Run from the repository root.")
RUN_ARGS <- commandArgs(trailingOnly = TRUE)
RUN_TODO <- if (length(RUN_ARGS)) RUN_ARGS else names(PARTS)
if (length(setdiff(RUN_TODO, names(PARTS)))) {
  stop("Unknown part(s): ", paste(setdiff(RUN_TODO, names(PARTS)), collapse = ", "),
       ". Choose from: ", paste(names(PARTS), collapse = ", "))
}
RUN_TODO  <- names(PARTS)[names(PARTS) %in% RUN_TODO]          # always in this order
RUN_START <- Sys.time()
cat(sprintf("Started %s | cores: %s | replicates: %s\n", format(RUN_START),
            Sys.getenv("SIM_CORES", "all"), Sys.getenv("SIM_B", "as in the manuscript")))

for (RUN_PART in RUN_TODO) {
  cat(sprintf("\n==== %s ====\n", PARTS[[RUN_PART]]))
  RUN_T0 <- Sys.time()
  if (RUN_PART == "check") {
    ## the code checks run in their own R process
    RUN_STATUS <- system2(file.path(R.home("bin"), "Rscript"),
                          c("--no-save", "--no-restore", PARTS[[RUN_PART]]))
    if (RUN_STATUS != 0) stop(PARTS[[RUN_PART]], " failed (exit status ", RUN_STATUS, ")")
  } else {
    ## the scenarios and the figures share this session (replicates stay in memory)
    source(PARTS[[RUN_PART]], local = FALSE)
  }
  cat(sprintf("==== %s finished in %.1f min ====\n", PARTS[[RUN_PART]],
              as.numeric(difftime(Sys.time(), RUN_T0, units = "mins"))))
}

cat(sprintf("\nAll done in %.1f min.\n\n",
            as.numeric(difftime(Sys.time(), RUN_START, units = "mins"))))
print(sessionInfo())
