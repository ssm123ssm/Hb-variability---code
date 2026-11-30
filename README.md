# When to Repeat a Biomarker Test? A Framework for Decisions Under Measurement Error

Code for the simulation part of the manuscript and for simulated donors.

## Models

| Model | Population  | Measurement error            |
| ----- | ----------- | ---------------------------- |
| a     | normal      | normal                       |
| b     | normal      | Student-t                    |
| c     | normal      | two-component normal mixture |
| d     | skew-normal | Student-t                    |

The Stan programs are in `stan/simulation` and `stan/application`.

## Scripts

| Script                      | Manuscript                                         |
| --------------------------- | -------------------------------------------------- |
| `01_normal_theory.R`        | Section 2.2 and Supplementary Material S1 and S2   |
| `02_simulation.R selection` | Section 4.2                                        |
| `02_simulation.R retest`    | Section 4.3                                        |
| `03_simulation_tables.R`    | Table 1 and Supplementary Tables S2, S5, S6 and S7 |
| `04_application_cv.R`       | Section 5.2 and Supplementary Tables S4 and S8     |
| `05_application_fit.R`      | Sections 5.2 and 5.3 and Table 2                   |
| `06_eligibility.R`          | Section 5.4 and Figure 2                           |
| `07_policies.R`             | Section 5.5, Table 3 and Figure 3                  |

(Scripts 04 to 07 use synthetic data.)
