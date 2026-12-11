# =============================================================================
# simulation_seed_check.R
# Robustness check: reruns the full version-2 simulation with a different
# random seed, so the results (in particular the combined rule) can be shown
# not to depend on one particular set of random draws.
# Usage: put this file next to simulation_study.R, app.R and load_sjtkey.R,
# then  source("simulation_seed_check.R")
# Results are written to simulation_output_seed2/
# =============================================================================
SEED    <- 20261211
OUT_DIR <- "simulation_output_seed2"
source("simulation_study.R")
