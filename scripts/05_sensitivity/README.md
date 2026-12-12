# Sensitivity analyses

Scripts that re-run or compare the legacy (population-cell) HIA under other
settings go here, e.g. `05_sensitivity/<name>.R`.

Conventions, as in the rest of the repo:

- Start with `source("config.R")` (all settings, including the port_elec
  scenarios, comparisons and `run_specs`).
- Read inputs from `data/processed/` and HIA results from
  `results/port_elec/{burden_analysis,impact_analysis}/`.
- Write outputs to `results/port_elec/sensitivity/` with a run timestamp in
  the file or folder name, so runs never overwrite each other.
