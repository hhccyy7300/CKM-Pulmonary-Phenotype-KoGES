# CKM and pulmonary function as a potential systemic phenotype in KoGES

R analysis code exploring pulmonary function as a potential systemic phenotype of cardiovascular-kidney-metabolic (CKM) syndrome using longitudinal Korean Genome and Epidemiology Study (KoGES) data.

## Data availability

This repository contains downstream analysis and figure scripts only. The CKM stage assignment workflow is intentionally excluded. It does not include KoGES participant-level data, identifiers or records, intermediate datasets, fitted models, or generated output. KoGES data are restricted and must be obtained separately through the authorized data-access process. Users must comply with applicable data-use conditions. All data and outputs must be kept outside this repository. Review any aggregate output for disclosure risk before sharing it.

## Scripts

| File | Purpose |
|---|---|
| 02_CKM_CVD_Cox.R | Incident cardiovascular disease analysis |
| 03A_CKM_Lung_Trajectory_Comparison.R | Crude and smoking-adjusted trajectory models |
| 03B_CKM_Lung_Trajectory_Full_Adjusted.R | Fully adjusted primary trajectory models |
| 04_CKM_Stage2_Lung_CVD.R | Baseline lung function and incident CVD within stage 2 |
| 05_CKM_Lung_Phenotype_PRISm.R | Percent-predicted lung function and spirometric phenotypes |
| 06_CKM_Incident_Airflow_Obstruction.R | Incident airflow obstruction |
| 07_CKM_Table1_Baseline_Characteristics.R | Baseline characteristics by CKM stage |
| 08_CKM_Additional_Analysis.R | Additional kidney analyses, sensitivity analyses, stage 1 subgroups, follow-up assessment and figures |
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

The optional package `pdftools` checks PDF font embedding in script 08. Some figure scripts require locally installed fonts (including Arial for script 08) and a working Cairo PDF device.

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

The cleaned scripts have not been rerun against restricted KoGES data in the review environment. The study team should verify the correct private staging variant, analytic sample counts, complete final figure code, software versions and agreement with manuscript results before creating the archived release.

## License and citation

The distributed code is provided under the MIT License (see LICENSE). The license does not apply to any KoGES data, private staging code or other materials not distributed here. Please cite the associated study and the archived software release when using the code. The citation metadata and DOI will be added when finalized.
