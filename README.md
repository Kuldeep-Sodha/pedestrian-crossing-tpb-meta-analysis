# Pedestrian crossing behaviour: TPB meta-analysis and MASEM

This repository contains the R scripts used in the following study:

Sodha, K. S., Morton, C., & Theofilatos, A. (2026). Modelling pedestrian crossing behaviour through the theory of planned behaviour: Evidence from a systematic review and meta-analytic structural equation modelling approach. *Transportation Research Part F: Traffic Psychology and Behaviour*.

https://doi.org/10.1016/j.trf.2026.103928

## Repository contents

| File | Description |
| --- | --- |
| `01_Meta_Analysis.R` | Random-effects meta-analyses, subgroup analyses, moderator analyses, publication bias assessments and sensitivity analyses reported in the manuscript and supplementary material. |
| `02_MASEM.R` | One-stage meta-analytic structural equation modelling (OSMASEM) of the original Theory of Planned Behaviour (TPB) and its extensions incorporating perceived risk and descriptive norms. |

## Requirements

The analyses were conducted in R. Install the required packages before running the scripts:

```r
install.packages(c("metafor", "readxl", "dplyr", "writexl",
                   "OpenMx", "metaSEM", "semPlot", "rstudioapi"))
```

## Data requirements

Only the analytical scripts are provided in this repository. The study-level dataset is not included. To run the scripts, users will need to prepare the extracted data from the primary studies and save them as `Review.xlsx`, with a worksheet named `meta analysis`, in the same folder as the scripts.

Each row should represent an independent sample and contain its sample size (`N`) and the available correlations on the original Pearson's r scale. Leave unavailable correlations blank rather than entering zero.

The meta-analysis script uses the following columns:

- Study information: `Title`, `Year`, `Authors`, `N`.
- Moderator information: `Behaviour_Type`, `Region`, `Population`, `Age_Group_Type`, `Female_Proportion` (0–100), `Mean_Age`.
- Effect sizes: `ATT-IN`, `SN-IN`, `PBC-IN`, `PBC-BH`, `IN-BH`, `PB-IN`, `PR-IN`, `DN-IN`, `PN-IN`, `AE-IN`, `CT-IN`, `SI-IN`.
- Sensitivity analysis: `Beta_Derived` (TRUE/FALSE or 1/0).

For behaviour-specific analyses, use the categories `Alcohol`, `Distraction` and `Violation`. Use the same study title and publication year for multiple independent samples from the same publication.

The MASEM script additionally requires the available pairwise correlations among attitude (ATT), subjective norms (SN), perceived behavioural control (PBC), perceived risk (PR), descriptive norms (DN), intention (IN) and behaviour (BH). Use the same naming convention for correlation columns (e.g. `ATT-SN`).

## Running the analyses

Open the scripts in RStudio and use **Source** to run each script. Alternatively, from the repository directory, run:

```bash
Rscript 01_Meta_Analysis.R
Rscript 02_MASEM.R
```

The scripts automatically read the data and save the results in the folder in which they are located. They can be run independently.

## Outputs

- Meta-analysis: `Meta_analysis_results_R3.xlsx`, diagnostic plots and R session information.
- MASEM: `MASEM_results.xlsx`, fitted model objects, model summaries and vector PDF diagrams for Models 1, 2a, 2b and 3.

## Citation

If you use or adapt these scripts in your research, please cite the associated article using the DOI above.
