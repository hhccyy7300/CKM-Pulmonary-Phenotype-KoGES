# =============================================================================
# 09. Stage 0 versus stages 1-3 and follow-up-only FVC analyses
# CKM and pulmonary function as a potential systemic phenotype in KoGES
#
# Module A: FVC percent predicted, baseline and longitudinal comparison:
#           Stage 0 versus combined stages 1-3.
# Module B: Sensitivity analysis using the four original stages, excluding
#           baseline spirometry (AS01; Year = 0).
# Both use random-intercept LMMs with age, sex and smoking and their
# interactions with time; maximum-likelihood estimation (REML = FALSE).
#
# Requires an authorized privately staged KoGES RDS. The raw data import
# and CKM staging workflow (original Modules 0-8) are intentionally omitted.
# Keep all input data and generated outputs outside this public repository.
# =============================================================================

library(data.table)
library(lme4)
library(lmerTest)
library(emmeans)
library(openxlsx)

staged_file <- Sys.getenv("CKM_STAGED_RDS", unset = "")
if (!nzchar(staged_file) || !file.exists(staged_file)) {
  stop("Set CKM_STAGED_RDS to the authorized RDS produced by the private CKM staging workflow.")
}
ASAS_CKM <- as.data.table(readRDS(staged_file))

if (!all(c("DIST_ID", "CKM_stage_final") %in% names(ASAS_CKM))) {
  stop("The private staged RDS must contain DIST_ID and CKM_stage_final.")
}
stopifnot(!anyDuplicated(ASAS_CKM$DIST_ID))

path <- Sys.getenv("CKM_OUTPUT_DIR", unset = "")
if (!nzchar(path)) {
  path <- file.path(dirname(staged_file), "CKM_outputs")
}
dir.create(path, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(path)) stop("Unable to create CKM_OUTPUT_DIR.")

# ============================================================
# A. Stage 0 versus combined stages 1-3: FVC % predicted
# ============================================================

# A1. Select baseline stages 0-3 and group existing stage labels
dat_binary <- as.data.table(copy(ASAS_CKM))[
  CKM_stage_final %in% 0:3
]

dat_binary[, ID := .I]

dat_binary[, CKM_binary := factor(
  ifelse(CKM_stage_final == 0,
         "Stage 0", "Stage 1-3"),
  levels = c("Stage 0", "Stage 1-3")
)]

cat("\n[Group N]\n")
print(table(dat_binary$CKM_binary))

cat("\n[Original stage distribution]\n")
print(table(dat_binary$CKM_stage_final))


# ------------------------------------------------------------
# A2. Required FVC percent-predicted variables
# Same wave-specific variables as the primary CKM lung-function analysis
# ------------------------------------------------------------

fvc_vars <- c(
  "AS01_SPFVCPP",
  "AS02_SPFVCPP",
  "AS03_SPFVCPP",
  "AS04_SP1_3",
  "AS05_SP1_3",
  "AS06_SP1_3",
  "AS07_SP1_3"
)

required_vars <- c(
  "DIST_ID", "AS01_AGE", "AS01_SEX",
  "AS01_SMOKEA", fvc_vars
)

missing_vars <- setdiff(
  required_vars, names(dat_binary)
)

if (length(missing_vars) > 0) {
  stop(
    "Missing variables: ",
    paste(missing_vars, collapse = ", ")
  )
}


# ------------------------------------------------------------
# A3. Unadjusted baseline FVC percent predicted
# ------------------------------------------------------------

baseline_fvc <- dat_binary[
  !is.na(AS01_SPFVCPP),
  .(
    N = .N,
    Mean_FVC = mean(AS01_SPFVCPP),
    SD_FVC = sd(AS01_SPFVCPP)
  ),
  by = CKM_binary
]

cat("\n[Baseline FVC - Unadjusted]\n")
print(baseline_fvc)


# ------------------------------------------------------------
# A4. Long format: AS01-AS07
# ------------------------------------------------------------

years <- c(0, 2, 4, 6, 8, 10, 12)

lung_binary <- data.table(
  ID = rep(dat_binary$ID, each = 7),
  
  CKM_binary = rep(
    dat_binary$CKM_binary, each = 7
  ),
  
  Year = rep(
    years, times = nrow(dat_binary)
  ),
  
  FVCpp = as.vector(
    t(as.matrix(dat_binary[, ..fvc_vars]))
  ),
  
  Age = rep(
    dat_binary$AS01_AGE, each = 7
  ),
  
  Sex = factor(
    rep(dat_binary$AS01_SEX, each = 7),
    levels = c(1, 2),
    labels = c("Male", "Female")
  ),
  
  Smoking = factor(
    rep(dat_binary$AS01_SMOKEA, each = 7),
    levels = c(0, 1, 2, 3),
    labels = c(
      "Never",
      "Former",
      "Current_occasional",
      "Current_regular"
    )
  )
)

# Retain complete FVC and covariate observations, as in the primary analysis.


# ------------------------------------------------------------
# A5. Complete-case observations
# ------------------------------------------------------------

required_columns <- c(
  "ID", "CKM_binary", "Year",
  "FVCpp", "Age", "Sex", "Smoking"
)

lung_analysis <- lung_binary[
  complete.cases(
    lung_binary[, ..required_columns]
  )
]

sample_binary <- lung_analysis[
  , .(Participants = uniqueN(ID), Observations = .N),
  by = CKM_binary
]
sample_binary_total <- lung_analysis[
  , .(Participants = uniqueN(ID), Observations = .N)
]

cat("\n[LMM analysis sample]\n")
print(sample_binary)
cat("\n[Total]\n")
print(sample_binary_total)

# ------------------------------------------------------------
# A6. Main LMM: covariates and time interactions as in the primary model
# Random intercept
# ------------------------------------------------------------

model_FVC_binary <- lmer(
  FVCpp ~
    Year * CKM_binary +
    Year * Age +
    Year * Sex +
    Year * Smoking +
    (1 | ID),
  
  data = lung_analysis,
  REML = FALSE
)

cat("\n[Model summary]\n")
print(summary(model_FVC_binary))

cat("\n[Group x time interaction]\n")
print(
  anova(model_FVC_binary, type = 3)
)


# ------------------------------------------------------------
# A7. Adjusted baseline FVC (Year = 0)
# ------------------------------------------------------------

baseline_adjusted <- emmeans(
  model_FVC_binary,
  ~ CKM_binary,
  at = list(Year = 0)
)

cat("\n[Adjusted baseline FVC]\n")
print(
  summary(baseline_adjusted, infer = TRUE)
)

cat("\n[Baseline difference: Stage 1-3 minus 0]\n")
baseline_difference <- contrast(
  baseline_adjusted,
  method = list(
    "Stage 1-3 minus Stage 0" = c(-1, 1)
  )
)
print(summary(baseline_difference, infer = TRUE))


# ------------------------------------------------------------
# A8. Adjusted annual FVC slopes
# ------------------------------------------------------------

fvc_slopes <- emtrends(
  model_FVC_binary,
  ~ CKM_binary,
  var = "Year"
)

cat("\n[Annual FVC slopes]\n")
print(
  summary(fvc_slopes, infer = TRUE)
)


# ------------------------------------------------------------
# A9. Annual FVC slope difference and 95% CI
# Stage 1-3 minus Stage 0
# ------------------------------------------------------------

slope_difference <- contrast(
  fvc_slopes,
  method = list(
    "Stage 1-3 minus Stage 0" = c(-1, 1)
  )
)

cat("\n[Annual slope difference]\n")
print(
  summary(
    slope_difference,
    infer = TRUE
  )
)


# ------------------------------------------------------------
# A10. Export aggregate Excel results
# ------------------------------------------------------------

result_list <- list(
  Group_N = as.data.frame(
    table(dat_binary$CKM_binary)
  ),
  
  Sample_N = as.data.frame(sample_binary),
  Sample_Total = as.data.frame(sample_binary_total),
  Baseline_Difference = as.data.frame(summary(baseline_difference, infer = TRUE)),
  Group_Time_ANOVA = data.frame(Term = rownames(anova(model_FVC_binary, type = 3)),
                             as.data.frame(anova(model_FVC_binary, type = 3)),
                             row.names = NULL),
  Baseline_Unadjusted =
    as.data.frame(baseline_fvc),
  
  Baseline_Adjusted =
    as.data.frame(
      summary(baseline_adjusted, infer = TRUE)
    ),
  
  Annual_Slopes =
    as.data.frame(
      summary(fvc_slopes, infer = TRUE)
    ),
  
  Slope_Difference =
    as.data.frame(
      summary(slope_difference, infer = TRUE)
    )
)

output_file <- file.path(path, "CKM_Stage0_vs_Stage1to3_FVC.xlsx")

openxlsx::write.xlsx(
  result_list,
  file = output_file,
  overwrite = TRUE
)

cat("\nSaved to:\n")
print(
  normalizePath(output_file, mustWork = FALSE)
)

lung_analysis[, .(
  Participants = uniqueN(ID),
  Observations = .N
)]


# ============================================================
# B. Follow-up-only sensitivity analysis
# Sensitivity analysis: Excluding baseline spirometry (AS01)
# CKM Stage 0-3, FVC % predicted
# ============================================================

# B1. Link existing four-level CKM stage to long-format data from A

stopifnot(
  exists("dat_binary"),
  exists("lung_binary")
)

lung_sens <- copy(as.data.table(lung_binary))

lung_sens[, CKM_stage_factor := factor(
  dat_binary$CKM_stage_final[ID],
  levels = 0:3,
  labels = paste("Stage", 0:3)
)]

# B2. Exclude AS01: Year > 0
lung_sens <- lung_sens[Year > 0]

# Retain complete FVC and covariate observations
required <- c(
  "FVCpp", "Year", "CKM_stage_factor",
  "Age", "Sex", "Smoking"
)

lung_sens <- lung_sens[
  complete.cases(lung_sens[, ..required])
]

cat("\n[Follow-up only: group N]\n")
print(
  lung_sens[, .(
    Participants = uniqueN(ID),
    Observations = .N
  ), by = CKM_stage_factor]
)

cat("\n[Total]\n")
print(
  lung_sens[, .(
    Participants = uniqueN(ID),
    Observations = .N
  )]
)

cat("\n[Included years]\n")
print(sort(unique(lung_sens$Year)))


# B3. Adjusted LMM with the original covariates
# Random intercept
model_FVC_noAS01 <- lmer(
  FVCpp ~
    Year * CKM_stage_factor +
    Year * Age +
    Year * Sex +
    Year * Smoking +
    (1 | ID),
  data = lung_sens,
  REML = FALSE
)

cat("\n[Model summary]\n")
print(summary(model_FVC_noAS01))

cat("\n[Global Stage x Time]\n")
print(anova(model_FVC_noAS01, type = 3))


# B4. Annual FVC slopes by original stage
slope_noAS01 <- emtrends(
  model_FVC_noAS01,
  ~ CKM_stage_factor,
  var = "Year"
)

cat("\n[Annual slopes: AS01 excluded]\n")
print(summary(slope_noAS01, infer = TRUE))


# B5. Stage 1 minus Stage 0 from the four-stage model
contrast_noAS01 <- contrast(
  slope_noAS01,
  method = list(
    "Stage 1 minus Stage 0" =
      c(-1, 1, 0, 0)
  )
)

cat("\n[Stage 1 vs 0: AS01 excluded]\n")
print(
  summary(contrast_noAS01, infer = TRUE)
)


# B6. All three comparisons versus Stage 0
all_contrasts <- contrast(
  slope_noAS01,
  method = list(
    "Stage 1 minus Stage 0" = c(-1, 1, 0, 0),
    "Stage 2 minus Stage 0" = c(-1, 0, 1, 0),
    "Stage 3 minus Stage 0" = c(-1, 0, 0, 1)
  )
)

# Holm adjustment is applied to the P values for the three contrasts.
# emmeans may use a different simultaneous CI adjustment for this method.
cat("\n[Stage 0 contrasts: Holm adjusted]\n")
print(
  summary(
    all_contrasts,
    infer = TRUE,
    adjust = "holm"
  )
)


# B7. Export aggregate results
result_noAS01 <- list(
  Sample_N = as.data.frame(
    lung_sens[, .(
      Participants = uniqueN(ID),
      Observations = .N
    ), by = CKM_stage_factor]
  ),
  Group_Time_ANOVA = data.frame(Term = rownames(anova(model_FVC_noAS01, type = 3)),
                             as.data.frame(anova(model_FVC_noAS01, type = 3)),
                             row.names = NULL),
  Annual_Slopes = as.data.frame(
    summary(slope_noAS01, infer = TRUE)
  ),
  Stage1_vs_0 = as.data.frame(
    summary(contrast_noAS01, infer = TRUE)
  ),
  Holm_Contrasts = as.data.frame(
    summary(
      all_contrasts,
      infer = TRUE,
      adjust = "holm"
    )
  )
)

openxlsx::write.xlsx(
  result_noAS01,
  file.path(path, "CKM_FVC_Exclude_AS01_Sensitivity.xlsx"),
  overwrite = TRUE
)

cat("\nScript 09 completed.\n")

# ============================================================
# C. Aggregate model and sample quality checks
# ============================================================
sample_noAS01 <- lung_sens[
  , .(Participants = uniqueN(ID), Observations = .N),
  by = CKM_stage_factor
]
sample_noAS01_total <- lung_sens[
  , .(Participants = uniqueN(ID), Observations = .N)
]
model_diagnostics09 <- data.frame(
  Model = c("Stage 0 vs stages 1-3", "Follow-up only: stages 0-3"),
  Participants = c(
    uniqueN(lung_analysis$ID), uniqueN(lung_sens$ID)
  ),
  Observations = c(nobs(model_FVC_binary), nobs(model_FVC_noAS01)),
  Singular = c(isSingular(model_FVC_binary), isSingular(model_FVC_noAS01)),
  Convergence = c(
    if (is.null(model_FVC_binary@optinfo$conv$lme4$messages)) "OK" else
      paste(model_FVC_binary@optinfo$conv$lme4$messages, collapse = "; "),
    if (is.null(model_FVC_noAS01@optinfo$conv$lme4$messages)) "OK" else
      paste(model_FVC_noAS01@optinfo$conv$lme4$messages, collapse = "; ")
  )
)
print(model_diagnostics09)
