# sjtkey – simulation study and worked example

Materials for the sjtkey manuscript (target: *Behavior Research Methods*).
All data here are **simulated**. Do not report them as empirical data.

## Files
| File | Purpose |
|---|---|
| `load_sjtkey.R` | Loads the analysis functions from `app.R` without starting Shiny |
| `simulation_study.R` | Version 2 of the Monte Carlo study: adds a nominal-response data model and compares `key_check()` with classical distractor analysis and a best-option point-biserial check. Results go to `simulation_output_v2/`. The linear-model results are identical to version 1 |
| `simulation_seed_check.R` | Reruns the version-2 simulation with a different seed (20261211); results go to `simulation_output_seed2/` |
| `simulation_study_v1.R` | Version 1 (already run; results in `simulation_output/`) |
| `illustration.R` | Step-by-step worked example on the example dataset; prints tables to the Console and saves figures to `illustration_output/` |
| `example_data/responses.csv` | 300 respondents x 12 items (chosen option 1–4) + gender, region, school_level, criterion_score |
| `example_data/key.csv` | Expert key weights per item (4 = most effective … 1 = least effective) |
| `example_data/expert_ratings.csv` | Effectiveness ratings (1–4) by 7 experts for each option, long format |
| `example_data/true_theta_simulation_only.csv` | True latent trait, available only because the data are simulated |

## Planted problem items in the example data
- **item9**: one option almost never chosen (~3%), flagged by `prop_min = 0.05`.
- **item11**: key order contradicts response behaviour (negative rho), flagged.
- **item12**: top two options behave as if swapped (rho ≈ 0.8). Not flagged at the default `rho_min = 0.5`; flagged at `rho_min = 0.9`.

## How to run
1. Put these files in the same folder as `app.R`.
2. In `simulation_study.R`, set `R_REPS <- 20` for a quick test run, then set it back to 500 for the final run.
3. `source("illustration.R")` and `source("simulation_study.R")`.
4. The simulation writes tables, a figure and `sessionInfo.txt` to `simulation_output/`.

Only base R is required (no shiny needed for these scripts).
