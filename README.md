# When to repeat a biomarker test? Decomposing sources of variation from conditionally repeated measurements

This repository accompanies the manuscript titled **When to repeat a biomarker test? Decomposing sources of variation from conditionally repeated measurements** and provides code using synthetic data. The scripts generate synthetic datasets, run model recovery and cross-validation, and create the figures used in the manuscript examples. Scripts 04–06 use synthetic data here, while the manuscript examples were based on model estimates obtained from the real dataset.

## Requirements

- R (>= 4.2)
- CmdStan + cmdstanr
- R packages: `cmdstanr`, `posterior`, `tidyverse`, `sn`, `ggplot2`, `cowplot`, `RColorBrewer`, `patchwork`, `shiny`, `shinyjs`

## Running the scripts

From the repo root:

```bash
Rscript scripts/01_generate_synthetic_data.R
Rscript scripts/04_fit_app_draws.R
Rscript scripts/05_plot_app_examples.R
Rscript scripts/06_plot_app_prior_likelihood_posterior.R
Rscript scripts/02_model_recovery.R
Rscript scripts/03_cv_folds.R
```

Or run everything in sequence:

```bash
Rscript scripts/99_run_all.R
```

Outputs are written to `output/figs` and `output/tables`.

## Scripts

- `scripts/01_generate_synthetic_data.R`: generate synthetic paired/single measurements
- `scripts/02_model_recovery.R`: parameter recovery for Models A–D
- `scripts/03_cv_folds.R`: synthetic cLPPD cross-validation
- `scripts/04_fit_app_draws.R`: fit Model B on synthetic data and save posterior draws
- `scripts/05_plot_app_examples.R`: posterior density examples
- `scripts/06_plot_app_prior_likelihood_posterior.R`: prior/likelihood/posterior panels

- You can toggle `quick_mode` inside `scripts/02_model_recovery.R` and `scripts/03_cv_folds.R` for longer/shorter runs.
