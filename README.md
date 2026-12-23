# CKM and pulmonary function as a potential systemic phenotype in KoGES

R analysis code exploring pulmonary function as a potential systemic phenotype of cardiovascular-kidney-metabolic (CKM) syndrome using longitudinal Korean Genome and Epidemiology Study (KoGES) data.

## Data availability

This repository contains downstream analysis and figure scripts only. The CKM stage assignment workflow is intentionally excluded. It does not include KoGES participant-level data, identifiers or records, intermediate datasets, fitted models, or generated output. KoGES data are restricted and must be obtained separately through the authorized data-access process. Users must comply with applicable data-use conditions. All data and outputs must be kept outside this repository. Review any aggregate output for disclosure risk before sharing it.

## Scripts

| File | Purpose |
|---|---|
| 02_CKM_CVD_Cox.R | Incident cardiovascular disease analysis |
| 03A_CKM_Lung_Trajectory_Comparison.R | Crude and smoking-adjusted trajectory models |
| 03B_CKM_Lung_Trajectory_Full_Adjusted.R | Fully adjusted primary trajectory models; Stage 0 contrasts with Holm-adjusted P values and nominal 95% CIs |
| 04_CKM_Stage2_Lung_CVD.R | Baseline lung function and incident CVD within stage 2 |
| 05_CKM_Lung_Phenotype_PRISm.R | Baseline spirometric phenotypes and exploratory observed transitions (not incidence risks) |
| 06_CKM_Incident_Airflow_Obstruction.R | Incident airflow obstruction |
| 07_CKM_Table1_Baseline_Characteristics.R | Baseline characteristics by CKM stage; UACR median [Q1-Q3] and Kruskal-Wallis test |
| 08_CKM_Additional_Analysis.R | Additional kidney analyses, sensitivity analyses, stage 1 subgroups, follow-up assessment and figures |
| 09_CKM_Stage0_vs_Stage1to3_FVC.R | Stage 0 versus combined stages 1–3 FVC analysis and sensitivity analysis excluding baseline spirometry |
| Figure_KM_CVD.R | CVD Kaplan–Meier figure |
| Figure_Lung_Trajectory_Diagnostic.R | Diagnostic trajectory and slope plots |
| Figure_Stage2_FEV1_KM_Diagnostic.R | Diagnostic stage 2 Kaplan–Meier plot |

## Requirements

R and the following packages are required. The original R/package versions must be confirmed by the analysts before release. Install the packages separately before running the scripts.

```r
install.packages(c("data.table", "openxlsx",
                   "survival", "survminer", "lme4", "lmerTest",
                   "emmeans", "ggplot2", "patchwork", "ragg",
                   "svglite", "systemfonts"))
```

The optional package `pdftools` checks PDF font embedding in script 08. Some figure scripts require locally installed fonts (including Times New Roman for script 08) and a working Cairo PDF device.

## Software environment

The analysis environment was recorded using R version 4.6.1 on Windows 11 (64-bit).

The following package versions were installed in the recorded environment:

| R package | Version |
|---|---|
| data.table | 1.18.6.1 |
| openxlsx | 4.2.9 |
| survival | 3.8.12 |
| survminer | 0.5.2 |
| lme4 | 2.1.0 |
| lmerTest | 3.2.1 |
| emmeans | 2.0.4 |
| ggplot2 | 4.0.4 |
| patchwork | 1.3.2 |
| ragg | 1.6.0 |
| svglite | 2.2.2 |
| systemfonts | 1.3.4 |
| pdftools | 3.9.1 |

## Running the analyses

An authorized, privately staged KoGES RDS is required, including the precomputed CKM stage, associated derived risk indicators and the relevant original variables. The CKM classification workflow and restricted datasets are not included in this repository. Access to KoGES raw data alone is not sufficient to run these scripts without the staged input.

Set paths outside the repository:

```r
Sys.setenv(
  CKM_STAGED_RDS = "/path/to/private/AS01_CKM_staging_complete.rds",
  CKM_OUTPUT_DIR = "/path/to/private/CKM_outputs"
)
source("03B_CKM_Lung_Trajectory_Full_Adjusted.R")
```

Run scripts 02–08 using the same path settings, preferably in separate R sessions. Script 08 uses the authorized staged RDS instead of performing CKM staging; its original staging modules and standalone classification-criteria audit are omitted. Within-stage subgroup analyses and models that use existing stage labels remain included. Figure-only scripts require objects from the corresponding analysis in the same R session (02, 03B and 04, respectively). Script 08 includes its own figures.

## Reproducibility

The study team reran the previous public-code draft locally against the authorized staged dataset and checked major outputs for the primary analyses, CVD and airflow obstruction analyses, baseline characteristics and additional analyses. This revision adds the manuscript-oriented Holm-adjusted Stage 0 comparisons, clarifies the exploratory denominator in script 05, and aligns the UACR descriptive summary and test in script 07 with the manuscript. Script 05 retains the original exploratory counts; the denominator includes participants without observed follow-up. Use script 06 for the manuscript incident-airflow-obstruction analysis. Script 07 leaves the phenotype omnibus P value unreported in the manuscript table and exports a separate exploratory chi-square diagnostic.

The revised files and the final figure-generation workflow should be checked again before archiving. Exact R and package versions should be recorded using `sessionInfo()`. Some figure scripts are diagnostic rather than final manuscript figure scripts.

## License and citation

The distributed code is provided under the MIT License (see LICENSE). The license does not apply to any KoGES data, private staging code or other materials not distributed here. Please cite the associated study and the archived software release when using the code. The citation metadata and DOI will be added when finalized.
