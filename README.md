# When to Repeat a Biomarker Test? A Framework for Decisions Under Measurement Error

Code for the manuscript of the same title. The simulation study runs exactly as reported. The case study used individual-level blood donor records that cannot be shared, so scripts 04 to 07 apply the same analysis to synthetic donor data generated with the case-study design. No case-study data or posterior draws are included.

## Models

| Model | Population | Measurement error |
|---|---|---|
| a | normal | normal |
| b | normal | Student-t |
| c | normal | two-component normal mixture |
| d | skew-normal | Student-t |

The Stan programs are in `stan/simulation` and `stan/application`. The simulation programs describe a single population and sample the latent values, except model c, which integrates them out analytically. The application programs have sex-specific parameters and use a counted-pattern likelihood, with Gauss-Hermite quadrature over the latent value for models b and d.

## Scripts

| Script | Manuscript |
|---|---|
| `01_normal_theory.R` | Section 2.2 and Supplementary Material S1 and S2 |
| `02_simulation.R selection` | Section 4.2 |
| `02_simulation.R retest` | Section 4.3 |
| `03_simulation_tables.R` | Table 1 and Supplementary Tables S2, S5, S6 and S7 |
| `04_application_cv.R` | Section 5.2 and Supplementary Tables S4 and S8 |
| `05_application_fit.R` | Sections 5.2 and 5.3 and Table 2 |
| `06_eligibility.R` | Section 5.4 and Figure 2 |
| `07_policies.R` | Section 5.5, Table 3 and Figure 3 |

Scripts 04 to 07 use synthetic data. Script 05 prints the true parameter values next to the estimates. Scripts 06 and 07 read the draws written by script 05.

## Running

R 4.2 or later is needed, with CmdStan and the R packages `cmdstanr`, `posterior` and `matrixStats`. Run each script from the repository root.

```sh
Rscript scripts/01_normal_theory.R
Rscript scripts/02_simulation.R selection
Rscript scripts/02_simulation.R retest
Rscript scripts/03_simulation_tables.R
Rscript scripts/04_application_cv.R
Rscript scripts/05_application_fit.R
Rscript scripts/06_eligibility.R
Rscript scripts/07_policies.R
```

Results are written to `results/`. The simulation saves one file per replicate and skips replicates that are already done, so an interrupted run can be restarted. A number after the experiment name runs only that many replicates, for example `Rscript scripts/02_simulation.R selection 2`.

With four parallel chains the selection experiment takes about three hours and the retest experiment about one hour. The application fits are slower because the likelihood of models b and d is evaluated by quadrature for every pattern. In the case study script 04 took about a day and a half and script 05 about nine hours. The other scripts take a few minutes each.

The manuscript results were produced with CmdStan 2.38.0. Other CmdStan versions can give slightly different draws for models a, b and d, which changes the simulation results within Monte Carlo error.
