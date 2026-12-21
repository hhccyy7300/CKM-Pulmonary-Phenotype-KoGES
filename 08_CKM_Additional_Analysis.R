# =============================================================================
# 08. CKM additional and sensitivity analyses
# Study: CKM and pulmonary function as a potential systemic phenotype in KoGES
#
# Public analysis version. CKM staging code (original Modules 1-8) and
# the stage-classification criteria audit (Module 10) are not distributed.
# Use the authorized, privately staged KoGES RDS, as in scripts 02-07.
# Retain the existing stage labels and derived variables without re-staging.
# Keep all data and outputs outside the public repository.
# =============================================================================

library(data.table)
library(openxlsx)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)
library(patchwork)

for (pkg in c("ragg", "systemfonts", "svglite")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Required package is not installed: ", pkg)
  }
}
# pdftools is optional for PDF font checks.

staged_file <- Sys.getenv("CKM_STAGED_RDS", unset = "")
if (!nzchar(staged_file) || !file.exists(staged_file)) {
  stop("Set CKM_STAGED_RDS to the authorized RDS produced by the private CKM staging workflow.")
}
ASAS_CKM <- as.data.table(readRDS(staged_file))

# Confirm that the private staging workflow supplied the required derived fields.
required_fields <- c(
  "DIST_ID", "CKM_stage_final", "CKM_eligible", "CKM_exclude_CVD_only",
  "CKM_analysis_eligible", "AS01_eGFR", "UACR_combined", "UACR_ALBU",
  "UACR_MICALBU", "GFR_category", "Albuminuria_category", "KDIGO_risk",
  "PREVENT_CVD_10yr", "CKM_HTN", "CKM_DM", "CKM_high_TG", "CKM_MetS",
  "CKM_CKD_stage2", "CKM_PREVENT_stage3", "CKM_adiposity", "CKM_prediabetes"
)
missing_fields <- setdiff(required_fields, names(ASAS_CKM))
if (length(missing_fields)) {
  stop("Private staged RDS is missing fields: ", paste(missing_fields, collapse = ", "))
}
stopifnot(!anyDuplicated(ASAS_CKM$DIST_ID))

output_root <- Sys.getenv("CKM_OUTPUT_DIR", unset = "")
if (!nzchar(output_root)) {
  output_root <- file.path(dirname(staged_file), "CKM_outputs")
}
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output_root)) stop("Unable to create CKM_OUTPUT_DIR.")

# ======================================================
# Module 9: CKM Stage 2 - Metabolic and Kidney risk
# ======================================================

CKM_stage2 <- ASAS_CKM[
  CKM_stage_final %in% 2L,
  .(
    DIST_ID,
    KDIGO_risk,
    AS01_eGFR,
    UACR_combined,
    PREVENT_CVD_10yr,
    CKM_HTN,
    CKM_high_TG,
    CKM_MetS,
    CKM_DM,
    CKM_CKD_stage2
  )
]

# 9-1. Metabolic risk
CKM_stage2[, Metabolic_risk :=
             CKM_HTN |
             CKM_high_TG |
             CKM_MetS |
             CKM_DM
]

# 9-2. Kidney risk
CKM_stage2[, Kidney_risk := CKM_CKD_stage2 %in% TRUE]

# 9-3. Subgroup classification
CKM_stage2[, Risk_group := fcase(
  Metabolic_risk %in% TRUE &
    Kidney_risk %in% FALSE, "Metabolic only",
  
  Metabolic_risk %in% FALSE &
    Kidney_risk %in% TRUE, "Kidney only",
  
  Metabolic_risk %in% TRUE &
    Kidney_risk %in% TRUE, "Both",
  
  default = "Check"
)]

# 9-4. Sample size
cat("\n[Total CKM Stage 2]\n")
print(nrow(CKM_stage2))

cat("\n[KDIGO risk distribution]\n")
print(table(CKM_stage2$KDIGO_risk, useNA = "ifany"))

cat("\n[Metabolic x Kidney risk]\n")
print(table(
  CKM_stage2$Metabolic_risk,
  CKM_stage2$Kidney_risk,
  useNA = "ifany"
))

cat("\n[Stage 2 subgroup N]\n")
print(table(
  CKM_stage2$Risk_group,
  useNA = "ifany"
))

cat("\n[Stage 2 subgroup percentage]\n")
print(round(
  prop.table(table(CKM_stage2$Risk_group)) * 100,
  2
))

# 9-5. Detailed subgroup summary
CKM_stage2_summary <- CKM_stage2[, .(
  N = .N,
  eGFR_mean = mean(AS01_eGFR, na.rm = TRUE),
  UACR_median = median(UACR_combined, na.rm = TRUE),
  HTN_N = sum(CKM_HTN %in% TRUE),
  DM_N = sum(CKM_DM %in% TRUE),
  High_TG_N = sum(CKM_high_TG %in% TRUE),
  MetS_N = sum(CKM_MetS %in% TRUE)
), by = Risk_group]

print(CKM_stage2_summary)

# ======================================================
# Module 10: Private staging-criteria audit is not distributed.
# ======================================================

# ======================================================
# Module 11: PREVENT-CVD risk by CKM stage
# ======================================================

PREVENT_summary <- ASAS_CKM[
  CKM_stage_final %in% 0:3,
  .(
    Total_N = .N,
    Available_N = sum(!is.na(PREVENT_CVD_10yr)),
    Missing_N = sum(is.na(PREVENT_CVD_10yr)),
    
    Median = median(
      PREVENT_CVD_10yr * 100, na.rm = TRUE
    ),
    
    Q1 = quantile(
      PREVENT_CVD_10yr * 100, 0.25, na.rm = TRUE
    ),
    
    Q3 = quantile(
      PREVENT_CVD_10yr * 100, 0.75, na.rm = TRUE
    ),
    
    High_risk_N = sum(
      CKM_PREVENT_stage3 %in% TRUE
    )
  ),
  by = CKM_stage_final
]

setorder(PREVENT_summary, CKM_stage_final)
print(PREVENT_summary)

# Global group comparison
kruskal.test(
  PREVENT_CVD_10yr ~ factor(CKM_stage_final),
  data = ASAS_CKM[CKM_stage_final %in% 0:3]
)

# =====================================================
# Module 12: Stage 2 subgroup - Longitudinal FVC
# =====================================================

# 12-1. FVC % predicted variables (AS01-AS07)
fvc_cols <- c(
  "AS01_SPFVCPP",
  "AS02_SPFVCPP",
  "AS03_SPFVCPP",
  "AS04_SP1_3",
  "AS05_SP1_3",
  "AS06_SP1_3",
  "AS07_SP1_3"
)

stopifnot(all(fvc_cols %in% names(ASAS_CKM)))

years <- seq(0, 12, by = 2)

# 12-2. Stage 2 baseline data
kidney_base <- merge(
  ASAS_CKM[CKM_stage_final %in% 2L],
  CKM_stage2[, .(DIST_ID, Risk_group)],
  by = "DIST_ID"
)

stopifnot(!anyDuplicated(kidney_base$DIST_ID))

# 12-3. Convert to long format
kidney_long <- rbindlist(
  lapply(seq_along(years), function(i) {
    data.table(
      DIST_ID = kidney_base$DIST_ID,
      Risk_group = kidney_base$Risk_group,
      Year = years[i],
      Age = kidney_base$AS01_AGE,
      Sex = kidney_base$AS01_SEX,
      Smoking = kidney_base$AS01_SMOKEA,
      HTN = kidney_base$CKM_HTN,
      DM = kidney_base$CKM_DM,
      High_TG = kidney_base$CKM_high_TG,
      FVC = kidney_base[[fvc_cols[i]]]
    )
  })
)

# Check original FVC values
summary(kidney_long$FVC)
table(kidney_long$Smoking, useNA = "ifany")

# Non-positive values require QC review
cat("\n[Non-positive FVC values]\n")
print(sum(kidney_long$FVC <= 0, na.rm = TRUE))

# Apply the same spirometry QC as the original study.
# Non-positive spirometry values are excluded here.
kidney_long[
  !is.finite(FVC) | FVC <= 0,
  FVC := NA_real_
]

kidney_long[, Sex := factor(
  Sex, levels = c(1, 2)
)]

kidney_long[, Smoking := factor(
  Smoking, levels = 0:3
)]

kidney_long[, Risk_group := factor(
  Risk_group,
  levels = c(
    "Metabolic only",
    "Both",
    "Kidney only"
  )
)]

# 12-4. Available observations by year
kidney_long[, .(
  Available_N = uniqueN(DIST_ID[!is.na(FVC)])
), by = .(Risk_group, Year)]

# 12-5. Main analysis: Metabolic only vs Both
kidney_main <- droplevels(
  kidney_long[
    Risk_group %in% c("Metabolic only", "Both") &
      complete.cases(FVC, Age, Sex, Smoking)
  ]
)

# Actual analytical sample size
print(kidney_main[, .(
  Participants = uniqueN(DIST_ID),
  Observations = .N
), by = Risk_group])

# 12-6. Adjusted linear mixed-effects model
model_kidney_fvc <- lmer(
  FVC ~ Year * Risk_group +
    Year * (Age + Sex + Smoking) +
    (1 | DIST_ID),
  data = kidney_main,
  REML = FALSE
)

summary(model_kidney_fvc)
anova(model_kidney_fvc)

# 12-7. Annual FVC slopes
trend_kidney_fvc <- emtrends(
  model_kidney_fvc,
  ~ Risk_group,
  var = "Year"
)

print(
  summary(trend_kidney_fvc, infer = c(TRUE, TRUE))
)

# 12-8. Both minus Metabolic only
print(
  summary(
    contrast(
      trend_kidney_fvc,
      method = list(
        "Both vs Metabolic only" = c(-1, 1)
      )
    ),
    infer = c(TRUE, TRUE),
    adjust = "none"
  )
)

# UACR and eGFR distributions

# Module 13-1: Baseline kidney function distribution

kidney_all <- ASAS_CKM[
  CKM_stage_final %in% 0:3
]

# UACR distribution
summary(kidney_all$UACR_combined)

quantile(
  kidney_all$UACR_combined,
  probs = c(0, 0.01, 0.05, 0.25, 0.5,
            0.75, 0.95, 0.99, 1),
  na.rm = TRUE
)

# Check non-positive and non-finite UACR values
sum(kidney_all$UACR_combined <= 0,
    na.rm = TRUE)

sum(!is.finite(kidney_all$UACR_combined))

# Counts by albuminuria category
table(kidney_all$Albuminuria_category,
      useNA = "ifany")

# Counts by eGFR category
table(kidney_all$GFR_category,
      useNA = "ifany")

# Cross-tabulation of eGFR and UACR
table(
  kidney_all$GFR_category,
  kidney_all$Albuminuria_category
)

# UACR measurement source
table(
  Albumin_available =
    !is.na(kidney_all$UACR_ALBU),
  
  Microalbumin_available =
    !is.na(kidney_all$UACR_MICALBU)
)

# Module 13-2: UACR measurement source QC

kidney_all[, UACR_source := fifelse(
  !is.na(UACR_ALBU),
  "Albumin",
  "Microalbumin"
)]

kidney_all[, .(
  N = .N,
  Min = min(UACR_combined, na.rm = TRUE),
  Q1 = quantile(UACR_combined, 0.25, na.rm = TRUE),
  Median = median(UACR_combined, na.rm = TRUE),
  Q3 = quantile(UACR_combined, 0.75, na.rm = TRUE),
  P99 = quantile(UACR_combined, 0.99, na.rm = TRUE),
  Max = max(UACR_combined, na.rm = TRUE),
  Nonpositive_N = sum(UACR_combined <= 0, na.rm = TRUE),
  Nonfinite_N = sum(!is.finite(UACR_combined))
), by = UACR_source]

table(
  kidney_all$UACR_source,
  kidney_all$Albuminuria_category
)

# =====================================================
# Module 13-3: Baseline UACR and longitudinal FVC
# =====================================================

# 1. Select study population
kidney_base_all <- copy(
  ASAS_CKM[CKM_stage_final %in% 0:3]
)

stopifnot(!anyDuplicated(kidney_base_all$DIST_ID))

# 2. Kidney variables
kidney_base_all[, UACR_source := fifelse(
  !is.na(UACR_ALBU),
  "Albumin",
  "Microalbumin"
)]

kidney_base_all[, log2_UACR := log2(UACR_combined)]

kidney_base_all[, Albuminuria := factor(
  ifelse(UACR_combined >= 30, "Yes", "No"),
  levels = c("No", "Yes")
)]

# eGFR per 10 mL/min/1.73 m2 higher
kidney_base_all[, eGFR10 := AS01_eGFR / 10]

# 3. FVC variables
# Confirm these match the original manuscript analysis.

fvc_cols <- c(
  "AS01_SPFVCPP",
  "AS02_SPFVCPP",
  "AS03_SPFVCPP",
  "AS04_SP1_3",
  "AS05_SP1_3",
  "AS06_SP1_3",
  "AS07_SP1_3"
)

stopifnot(all(fvc_cols %in% names(ASAS_CKM)))

years <- seq(0, 12, by = 2)

# 4. Long-format data
kidney_long_all <- rbindlist(
  lapply(seq_along(years), function(i) {
    
    data.table(
      DIST_ID = kidney_base_all$DIST_ID,
      Year = years[i],
      CKM_stage = kidney_base_all$CKM_stage_final,
      
      FVC = kidney_base_all[[fvc_cols[i]]],
      
      UACR = kidney_base_all$UACR_combined,
      log2_UACR = kidney_base_all$log2_UACR,
      Albuminuria = kidney_base_all$Albuminuria,
      UACR_source = kidney_base_all$UACR_source,
      eGFR10 = kidney_base_all$eGFR10,
      
      Age = kidney_base_all$AS01_AGE,
      Sex = kidney_base_all$AS01_SEX,
      Smoking = kidney_base_all$AS01_SMOKEA,
      BMI = kidney_base_all$AS01_BMI,
      HTN = kidney_base_all$CKM_HTN,
      DM = kidney_base_all$CKM_DM,
      High_TG = kidney_base_all$CKM_high_TG
    )
  })
)

# 5. QC
# Apply additional spirometry QC from the original study,
# if applicable.

kidney_long_all[
  !is.finite(FVC) | FVC <= 0,
  FVC := NA_real_
]

kidney_long_all[, Sex := factor(
  Sex, levels = c(1, 2)
)]

kidney_long_all[, Smoking := factor(
  Smoking, levels = 0:3
)]

kidney_long_all[, UACR_source := factor(UACR_source)]

# Check FVC distribution by visit
print(kidney_long_all[, .(
  Available_N = sum(!is.na(FVC)),
  Mean = mean(FVC, na.rm = TRUE),
  SD = sd(FVC, na.rm = TRUE)
), by = Year])

# 6. Common analytical sample
# Use the same participants/observations in Models 1-3

required_vars <- c(
  "FVC", "log2_UACR", "Age", "Sex",
  "Smoking", "UACR_source", "eGFR10",
  "BMI", "HTN", "DM", "High_TG"
)

kidney_fvc_analysis <- kidney_long_all[
  complete.cases(kidney_long_all[, ..required_vars]) &
    is.finite(log2_UACR) &
    is.finite(eGFR10)
]

cat("\n[Actual analysis sample]\n")

print(kidney_fvc_analysis[, .(
  Participants = uniqueN(DIST_ID),
  Observations = .N
)])

# 7. Model 1
m_uacr1 <- lmer(
  FVC ~ Year * log2_UACR +
    (1 | DIST_ID),
  data = kidney_fvc_analysis,
  REML = FALSE
)

# 8. Model 2
m_uacr2 <- lmer(
  FVC ~ Year * (
    log2_UACR + Age + Sex +
      Smoking + UACR_source
  ) + (1 | DIST_ID),
  data = kidney_fvc_analysis,
  REML = FALSE
)

# 9. Model 3
m_uacr3 <- lmer(
  FVC ~ Year * (
    log2_UACR + Age + Sex +
      Smoking + UACR_source +
      eGFR10 + BMI + HTN + DM + High_TG
  ) + (1 | DIST_ID),
  data = kidney_fvc_analysis,
  REML = FALSE
)

# 10. Extract UACR x Time results

extract_interaction <- function(model, model_name, term) {
  
  co <- summary(model)$coefficients[term, ]
  
  data.table(
    Model = model_name,
    Beta = unname(co["Estimate"]),
    SE = unname(co["Std. Error"]),
    Lower_95CI = unname(
      co["Estimate"] - 1.96 * co["Std. Error"]
    ),
    Upper_95CI = unname(
      co["Estimate"] + 1.96 * co["Std. Error"]
    ),
    P_value = unname(co["Pr(>|t|)"])
  )
}

UACR_FVC_results <- rbindlist(list(
  
  extract_interaction(
    m_uacr1, "Model 1", "Year:log2_UACR"
  ),
  
  extract_interaction(
    m_uacr2, "Model 2", "Year:log2_UACR"
  ),
  
  extract_interaction(
    m_uacr3, "Model 3", "Year:log2_UACR"
  )
  
))

print(UACR_FVC_results)

# Baseline UACR and FVC association
# UACR regression coefficient at Year = 0

UACR_baseline_results <- rbindlist(list(
  
  extract_interaction(
    m_uacr1, "Model 1", "log2_UACR"
  ),
  
  extract_interaction(
    m_uacr2, "Model 2", "log2_UACR"
  ),
  
  extract_interaction(
    m_uacr3, "Model 3", "log2_UACR"
  )
  
))

print(UACR_baseline_results)

# eGFR and baseline FVC

extract_interaction(
  m_uacr3,
  "Baseline eGFR",
  "eGFR10"
)

# eGFR and annual FVC change

extract_interaction(
  m_uacr3,
  "eGFR x Time",
  "Year:eGFR10"
)

# =====================================================
# Module 14-1: Identify spirometry variables
# =====================================================

grep(
  "^AS0[1-7]_(SP|FEV|FVC)",
  names(ASAS_CKM),
  value = TRUE
)

# =====================================================
# Module 14-2: Albuminuria and FVC
# Baseline FVC and longitudinal FVC decline
# =====================================================

# 1. Prepare data
album_data <- copy(kidney_fvc_analysis)

album_data[, Albuminuria := factor(
  ifelse(UACR >= 30, "Yes", "No"),
  levels = c("No", "Yes")
)]

# 2. Actual analytical sample size
cat("\n[Sample size by Albuminuria]\n")

print(album_data[, .(
  Participants = uniqueN(DIST_ID),
  Observations = .N
), by = Albuminuria])

# 3. Model 1: Unadjusted
m_album1 <- lmer(
  FVC ~ Year * Albuminuria +
    (1 | DIST_ID),
  data = album_data,
  REML = FALSE
)

# 4. Model 2: Age, Sex, Smoking, UACR source
m_album2 <- lmer(
  FVC ~ Year * (
    Albuminuria + Age + Sex +
      Smoking + UACR_source
  ) + (1 | DIST_ID),
  data = album_data,
  REML = FALSE
)

# 5. Model 3: Fully adjusted
m_album3 <- lmer(
  FVC ~ Year * (
    Albuminuria + Age + Sex +
      Smoking + UACR_source +
      eGFR10 + BMI + HTN + DM + High_TG
  ) + (1 | DIST_ID),
  data = album_data,
  REML = FALSE
)

# 6. Baseline FVC differences
Albumin_baseline <- rbindlist(list(
  
  extract_interaction(
    m_album1, "Model 1", "AlbuminuriaYes"
  ),
  
  extract_interaction(
    m_album2, "Model 2", "AlbuminuriaYes"
  ),
  
  extract_interaction(
    m_album3, "Model 3", "AlbuminuriaYes"
  )
  
))

cat("\n[Baseline FVC difference]\n")
print(Albumin_baseline)

# 7. Annual FVC slope differences
Albumin_slope <- rbindlist(list(
  
  extract_interaction(
    m_album1, "Model 1", "Year:AlbuminuriaYes"
  ),
  
  extract_interaction(
    m_album2, "Model 2", "Year:AlbuminuriaYes"
  ),
  
  extract_interaction(
    m_album3, "Model 3", "Year:AlbuminuriaYes"
  )
  
))

cat("\n[Annual FVC slope difference]\n")
print(Albumin_slope)

# 8. Adjusted baseline FVC means
cat("\n[Adjusted baseline FVC]\n")

Albumin_baseline_means <- emmeans(
  m_album3,
  ~ Albuminuria,
  at = list(Year = 0)
)

print(Albumin_baseline_means)

# 9. Adjusted annual FVC slopes
cat("\n[Adjusted annual FVC slopes]\n")

Albumin_annual_slopes <- emtrends(
  m_album3,
  ~ Albuminuria,
  var = "Year"
)

print(summary(
  Albumin_annual_slopes,
  infer = c(TRUE, TRUE)
))

# 10. Pairwise comparison of annual slopes
cat("\n[Albuminuria Yes vs No: Slope difference]\n")

print(summary(
  contrast(
    Albumin_annual_slopes,
    method = list("Yes vs No" = c(-1, 1))
  ),
  infer = c(TRUE, TRUE),
  adjust = "none"
))

# =====================================================
# Module 14-3: UACR source sensitivity analysis
# =====================================================

album_only <- droplevels(
  kidney_fvc_analysis[
    UACR_source == "Albumin"
  ]
)

# Actual analysis sample
print(album_only[, .(
  Participants = uniqueN(DIST_ID),
  Observations = .N
)])

# Fully adjusted model
m_uacr_album_only <- lmer(
  FVC ~ Year * (
    log2_UACR + Age + Sex + Smoking +
      eGFR10 + BMI + HTN + DM + High_TG
  ) + (1 | DIST_ID),
  data = album_only,
  REML = FALSE
)

# Baseline association
cat("\n[Albumin-only: Baseline FVC]\n")

print(extract_interaction(
  m_uacr_album_only,
  "Albumin-only baseline",
  "log2_UACR"
))

# Longitudinal association
cat("\n[Albumin-only: Annual FVC change]\n")

print(extract_interaction(
  m_uacr_album_only,
  "Albumin-only slope",
  "Year:log2_UACR"
))

# Baseline FVC difference by albuminuria
print(Albumin_baseline)

# Adjusted baseline FVC means by group
print(Albumin_baseline_means)

# Number of participants included in the analysis
print(album_data[, .(
  Participants = uniqueN(DIST_ID),
  Observations = .N
), by = Albuminuria])

# Figure 5

# =====================================================
# Module 15-1: Figure settings
# =====================================================

dir.create(file.path(output_root, "CKM_Kidney_Figures"), showWarnings = FALSE)

kidney_colors <- c(
  "No" = "#0000FF",
  "Yes" = "#FF0000"
)

kidney_labels <- c(
  "No" = "UACR <30",
  "Yes" = "UACR \u226530"
)

kidney_shapes <- c("No" = 16, "Yes" = 17)

# =====================================================
# [PAPER STYLE] Shared settings for Modules 15-21
# =====================================================
FONT <- "Times New Roman"
# Register the font for the Windows screen graphics device.
if (.Platform$OS.type == "windows") {
  grDevices::windowsFonts(
    "Times New Roman" = grDevices::windowsFont("TT Times New Roman")
  )
}
COL  <- "#000000"
LW   <- 0.32
MS   <- 1.5
DPI  <- 1200

theme_paper <- theme_classic(base_size = 8, base_family = FONT) +
  theme(
    text = element_text(family = FONT, colour = COL),
    plot.title = element_text(size = 9, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 8),
    plot.tag = element_text(size = 10, face = "bold"),
    axis.title = element_text(size = 8, colour = COL),
    axis.text = element_text(size = 7, colour = COL),
    axis.line = element_blank(),
    axis.ticks = element_line(colour = COL, linewidth = LW),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 7),
    strip.text = element_text(size = 9, face = "bold"),
    panel.border = element_rect(colour = COL, fill = NA, linewidth = LW),
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(4, 7, 2, 7)
  )

# Explicit tag styling for patchwork composites.
paper_tags <- function() {
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      text = element_text(family = FONT, colour = COL),
      plot.tag = element_text(family = FONT, size = 10, face = "bold")
    )
  )
}

# Common P-value expression: italic P, decimal or scientific notation.
# All values come directly from the statistical results; no recalculation.
paper_p <- function(p, interaction = FALSE) {
  if (length(p) != 1L || is.na(p) || !is.finite(p)) {
    return(if (interaction) quote(italic(P)[interaction] == "NA")
           else quote(italic(P) == "NA"))
  }
  symbol <- if (interaction) quote(italic(P)[interaction]) else quote(italic(P))
  if (p == 0) return(bquote(.(symbol) < 0.001))
  if (p < 0.001) {
    parts <- strsplit(sprintf("%.2e", p), "e", fixed = TRUE)[[1]]
    return(bquote(.(symbol) == .(as.numeric(parts[1])) %*%
                    10^.(as.integer(parts[2]))))
  }
  bquote(.(symbol) == .(format(p, digits = 3, scientific = FALSE, trim = TRUE)))
}

# Export Excel results with the same typeface (no numerical changes).
write_paper_xlsx <- function(x, file, overwrite = TRUE) {
  wb <- openxlsx::createWorkbook()
  openxlsx::modifyBaseFont(wb, fontName = FONT, fontSize = 10,
                           fontColour = COL)
  header <- openxlsx::createStyle(fontName = FONT, fontSize = 10,
                                  fontColour = COL, textDecoration = "bold")
  for (nm in names(x)) {
    openxlsx::addWorksheet(wb, nm)
    openxlsx::writeData(wb, nm, x[[nm]], headerStyle = header)
  }
  openxlsx::saveWorkbook(wb, file, overwrite = overwrite)
}
# =====================================================
# Module 15-2: Adjusted baseline FVC
# =====================================================

# SVG export dependency (checked in Module 0)

# Create output folder
fig_dir <- file.path(output_root, "CKM_Kidney_Figures")
dir.create(fig_dir, showWarnings = FALSE)

# Use the single blue/red palette, labels and shapes from Module 15-1.
# Do not redefine kidney_colors here.

# Common figure design
# Use theme_paper from Module 15-1.

# [PAPER EXPORT] PNG, vector PDF, TIFF and SVG (internal use)
# Output folders and original file basenames are retained.
save_kidney_plot <- function(plot, filename,
                             width = 170, height = 100,
                             out_dir = fig_dir) {
  stopifnot(width %in% c(85, 170), height > 0, height <= 225)
  if (!FONT %in% systemfonts::system_fonts()$family) {
    stop(FONT, " is not available on this computer.")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  ggsave(
    file.path(out_dir, paste0(filename, ".png")), plot = plot,
    width = width, height = height, units = "mm",
    dpi = DPI, device = ragg::agg_png, bg = "white"
  )

  pdf_file <- file.path(out_dir, paste0(filename, ".pdf"))
  ggsave(
    pdf_file, plot = plot, width = width, height = height, units = "mm",
    device = grDevices::cairo_pdf, family = FONT, bg = "white"
  )

  ggsave(
    file.path(out_dir, paste0(filename, ".tiff")), plot = plot,
    width = width, height = height, units = "mm",
    dpi = DPI, device = ragg::agg_tiff, compression = "lzw", bg = "white"
  )

  ggsave(
    file.path(out_dir, paste0(filename, ".svg")), plot = plot,
    width = width, height = height, units = "mm",
    device = svglite::svglite, bg = "white"
  )

  # Validate each exported PDF; warn without interrupting statistical analysis.
  if (requireNamespace("pdftools", quietly = TRUE)) {
    fonts <- pdftools::pdf_fonts(pdf_file)
    print(fonts)
    if (nrow(fonts) == 0L || !isTRUE(all(fonts$embedded))) {
      warning("PDF font embedding requires inspection: ", pdf_file)
    }
    if (any(!grepl("Times[[:space:]_-]*New[[:space:]_-]*Roman|Symbol", fonts$name,
                   ignore.case = TRUE))) {
      warning("Unexpected PDF font; inspect: ", pdf_file)
    }
  } else {
    warning("Install pdftools to verify PDF font embedding: ", pdf_file)
  }
  if (file.info(pdf_file)$size > 10e6) {
    warning("PDF exceeds 10 MB: ", pdf_file)
  }
  invisible(pdf_file)
}

# Adjusted baseline means and 95% CI
baseline_plot_data <- as.data.table(
  confint(
    emmeans(
      m_album3,
      ~ Albuminuria,
      at = list(Year = 0),
      lmer.df = "asymptotic"
    )
  )
)

# Extract baseline differences from fitted models
base_contrast <- as.data.frame(
  summary(
    contrast(
      emmeans(
        m_album3, ~ Albuminuria,
        at = list(Year = 0),
        lmer.df = "asymptotic"
      ),
      method = list("Yes vs No" = c(-1, 1))
    ),
    infer = c(TRUE, TRUE),
    adjust = "none"
  )
)

# Figure 5A
p_baseline <- ggplot(
  baseline_plot_data,
  aes(
    x = Albuminuria,
    y = emmean,
    colour = Albuminuria
  )
) +
  geom_errorbar(
    aes(ymin = asymp.LCL, ymax = asymp.UCL),
    width = 0.12,
    linewidth = LW
  ) +
  geom_point(aes(shape = Albuminuria), size = MS) +
  scale_colour_manual(values = kidney_colors, labels = kidney_labels) +
  scale_shape_manual(values = kidney_shapes, labels = kidney_labels) +
  scale_x_discrete(labels = kidney_labels) +
  labs(
    title = "Baseline FVC",
    subtitle = bquote(
      "Difference = " * .(sprintf("%.2f", base_contrast$estimate[1])) *
        "; " * .(paper_p(base_contrast$p.value[1]))
    ),
    x = "UACR (mg/g)",
    y = "Adjusted FVC (% predicted)"
  ) +
  theme_paper +
  theme(legend.position = "bottom")

# Display plot
print(p_baseline)

# Export high-resolution figure
save_kidney_plot(
  p_baseline,
  "Figure5A_Baseline_FVC",
  width = 85,
  height = 100
)

# =====================================================
# Module 15-3: Longitudinal FVC trajectories
# =====================================================

trajectory_plot_data <- as.data.table(
  confint(
    emmeans(
      m_album3,
      ~ Albuminuria | Year,
      at = list(
        Year = seq(0, 12, by = 2)
      ),
      lmer.df = "asymptotic"
    )
  )
)

# Extract slope differences from fitted models
slope_contrast <- as.data.frame(
  summary(
    contrast(
      emtrends(
        m_album3,
        ~ Albuminuria,
        var = "Year",
        lmer.df = "asymptotic"
      ),
      method = list("Yes vs No" = c(-1, 1))
    ),
    infer = c(TRUE, TRUE),
    adjust = "none"
  )
)

# Figure 5B
p_trajectory <- ggplot(
  trajectory_plot_data,
  aes(
    x = Year,
    y = emmean,
    colour = Albuminuria,
    group = Albuminuria
  )
) +
  geom_ribbon(
    aes(
      ymin = asymp.LCL,
      ymax = asymp.UCL,
      fill = Albuminuria
    ),
    alpha = 0.15,
    colour = NA
  ) +
  geom_line(
    aes(linetype = Albuminuria),
    linewidth = LW
  ) +
  geom_point(
    aes(shape = Albuminuria),
    size = MS
  ) +
  scale_colour_manual(
    values = kidney_colors,
    labels = kidney_labels
  ) +
  scale_fill_manual(
    values = kidney_colors,
    labels = kidney_labels
  ) +
  scale_linetype_manual(
    values = c("No" = "solid", "Yes" = "dashed"),
    labels = kidney_labels
  ) +
  scale_shape_manual(
    values = kidney_shapes,
    labels = kidney_labels
  ) +
  scale_x_continuous(
    breaks = seq(0, 12, by = 2)
  ) +
  labs(
    title = "Longitudinal FVC",
    subtitle = bquote(
      "Albuminuria" %*% "Time: " *
        .(paper_p(slope_contrast$p.value[1]))
    ),
    x = "Follow-up time (years)",
    y = "Adjusted FVC (% predicted)"
  ) +
  theme_paper

# Display plot
print(p_trajectory)

# Export high-resolution figure
save_kidney_plot(
  p_trajectory,
  "Figure5B_Longitudinal_FVC",
  width = 170,
  height = 100
)

# =====================================================
# Module 15-4: Forest plot for baseline FVC
# =====================================================

forest_data <- rbindlist(list(
  
  extract_interaction(
    m_uacr1,
    "Model 1",
    "log2_UACR"
  ),
  
  extract_interaction(
    m_uacr2,
    "Model 2",
    "log2_UACR"
  ),
  
  extract_interaction(
    m_uacr3,
    "Model 3",
    "log2_UACR"
  ),
  
  extract_interaction(
    m_uacr_album_only,
    "Albumin-only",
    "log2_UACR"
  )
))

forest_data[, Model := factor(
  Model,
  levels = c(
    "Albumin-only",
    "Model 3",
    "Model 2",
    "Model 1"
  )
)]

# Figure 5C
p_forest <- ggplot(
  forest_data,
  aes(x = Beta, y = Model)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey40",
    linewidth = LW
  ) +
  geom_segment(
    aes(
      x = Lower_95CI,
      xend = Upper_95CI,
      yend = Model
    ),
    colour = "#0000FF",
    linewidth = LW
  ) +
  geom_point(
    shape = 15,
    size = MS,
    colour = "#0000FF"
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0.1, 0.15))
  ) +
  labs(
    title = "Baseline FVC association",
    subtitle = "Per doubling of UACR",
    x = "Beta coefficient (95% CI)",
    y = NULL
  ) +
  theme_paper

# Display plot
print(p_forest)

# Export high-resolution figure
save_kidney_plot(
  p_forest,
  "Figure5C_UACR_Forest",
  width = 85,
  height = 100
)

# =====================================================
# Module 15-5: Forest plot for annual FVC change
# =====================================================

forest_slope <- rbindlist(list(
  
  extract_interaction(
    m_uacr1,
    "Model 1",
    "Year:log2_UACR"
  ),
  
  extract_interaction(
    m_uacr2,
    "Model 2",
    "Year:log2_UACR"
  ),
  
  extract_interaction(
    m_uacr3,
    "Model 3",
    "Year:log2_UACR"
  ),
  
  extract_interaction(
    m_uacr_album_only,
    "Albumin-only",
    "Year:log2_UACR"
  )
))

forest_slope[, Model := factor(
  Model,
  levels = c(
    "Albumin-only",
    "Model 3",
    "Model 2",
    "Model 1"
  )
)]

# Figure 5D
p_forest_slope <- ggplot(
  forest_slope,
  aes(x = Beta, y = Model)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey40",
    linewidth = LW
  ) +
  geom_segment(
    aes(
      x = Lower_95CI,
      xend = Upper_95CI,
      yend = Model
    ),
    colour = "#0000FF",
    linewidth = LW
  ) +
  geom_point(
    shape = 15,
    size = MS,
    colour = "#0000FF"
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0.1, 0.15))
  ) +
  labs(
    title = "Annual FVC change",
    subtitle = "Per doubling of UACR",
    x = "Beta per year (95% CI)",
    y = NULL
  ) +
  theme_paper

# Display plot
print(p_forest_slope)

# Export high-resolution figure
save_kidney_plot(
  p_forest_slope,
  "Figure5D_UACR_Slope_Forest",
  width = 85,
  height = 100
)

# =====================================================
# Module 15-6: Combined Figure 5
# =====================================================

# 1. Panels A-B
Figure_5_AB <- (
  p_baseline | p_trajectory
) +
  plot_annotation(
    tag_levels = list(c("A", "B"))
  )

# 2. Panels C-D
Figure_5_CD <- (
  p_forest | p_forest_slope
) +
  plot_annotation(
    tag_levels = list(c("C", "D"))
  )

# 3. Preview
print(Figure_5_AB)
print(Figure_5_CD)

# 4. Export
save_kidney_plot(
  Figure_5_AB,
  "Figure_5_AB",
  width = 170,
  height = 95
)

save_kidney_plot(
  Figure_5_CD,
  "Figure_5_CD",
  width = 170,
  height = 90
)

# =====================================================
# Module 16-1: Spirometry variable identification
# =====================================================

spirometry_cols <- grep(
  "^AS0[1-7]_(SP|FEV|FVC)",
  names(ASAS_CKM),
  value = TRUE
)

# Check variable names by visit
for (i in 1:7) {
  
  cat("\n========== AS0", i, " ==========\n", sep = "")
  
  print(
    spirometry_cols[
      grepl(paste0("^AS0", i, "_"), spirometry_cols)
    ]
  )
}

# =====================================================
# Module 16-2: Spirometry variable QC
# =====================================================

spirometry_check <- rbindlist(
  lapply(1:7, function(i) {
    
    prefix <- sprintf("AS%02d_", i)
    
    if (i <= 3) {
      suffix <- c(
        "SPFVCP", "SPFVCB", "SPFVCPP",
        "SPFEVP", "SPFEVB", "SPFEVPP",
        "SPFEV_FVCP", "SPFEV_FVCB"
      )
    } else {
      suffix <- c(
        "SP1_1", "SP1_2", "SP1_3",
        "SP2_1", "SP2_2", "SP2_3",
        "SP3_1", "SP3_2"
      )
    }
    
    cols <- intersect(
      paste0(prefix, suffix),
      names(ASAS_CKM)
    )
    
    rbindlist(lapply(cols, function(v) {
      
      x <- ASAS_CKM[
        CKM_stage_final %in% 0:3
      ][[v]]
      
      x <- x[is.finite(x) & x > 0]
      
      data.table(
        Wave = i,
        Variable = v,
        N = length(x),
        Mean = round(mean(x), 3),
        SD = round(sd(x), 3),
        Min = round(min(x), 3),
        Median = round(median(x), 3),
        Max = round(max(x), 3)
      )
    }))
  })
)

print(spirometry_check, nrows = Inf)

# =====================================================
# Module 16-3: Integrated spirometry dataset
# =====================================================

# 1. Spirometry variable mapping

fvc_cols <- c(
  paste0("AS0", 1:3, "_SPFVCPP"),
  paste0("AS0", 4:7, "_SP1_3")
)

fev1_cols <- c(
  paste0("AS0", 1:3, "_SPFEVPP"),
  paste0("AS0", 4:7, "_SP2_3")
)

ratio_cols <- c(
  paste0("AS0", 1:3, "_SPFEV_FVCB"),
  paste0("AS0", 4:7, "_SP3_2")
)

fvc_L_cols <- c(
  paste0("AS0", 1:3, "_SPFVCB"),
  paste0("AS0", 4:7, "_SP1_2")
)

fev1_L_cols <- c(
  paste0("AS0", 1:3, "_SPFEVB"),
  paste0("AS0", 4:7, "_SP2_2")
)

years <- seq(0, 12, by = 2)

# 2. Select required variables only

needed_cols <- unique(c(
  "DIST_ID",
  "CKM_stage_final",
  "AS01_AGE",
  "AS01_SEX",
  "AS01_SMOKEA",
  "AS01_BMI",
  "AS01_eGFR",
  "UACR_combined",
  "UACR_ALBU",
  "KDIGO_risk",
  "CKM_HTN",
  "CKM_DM",
  "CKM_high_TG",
  "CKM_adiposity",
  "CKM_prediabetes",
  fvc_cols,
  fev1_cols,
  ratio_cols,
  fvc_L_cols,
  fev1_L_cols
))

stopifnot(
  all(needed_cols %in% names(ASAS_CKM))
)

lung_base <- ASAS_CKM[
  CKM_stage_final %in% 0:3,
  ..needed_cols
]

stopifnot(!anyDuplicated(lung_base$DIST_ID))

# 3. Kidney variables

lung_base[, log2_UACR :=
            log2(UACR_combined)]

lung_base[, eGFR10 :=
            AS01_eGFR / 10]

lung_base[, UACR_source := factor(
  fifelse(
    !is.na(UACR_ALBU),
    "Albumin",
    "Microalbumin"
  )
)]

lung_base[, Albuminuria := factor(
  ifelse(UACR_combined >= 30, "Yes", "No"),
  levels = c("No", "Yes")
)]

# 4. Convert to long format

lung_long <- rbindlist(
  lapply(1:7, function(i) {
    
    data.table(
      DIST_ID = lung_base$DIST_ID,
      Year = years[i],
      
      CKM_stage = lung_base$CKM_stage_final,
      
      FVC = lung_base[[fvc_cols[i]]],
      FEV1 = lung_base[[fev1_cols[i]]],
      Ratio = lung_base[[ratio_cols[i]]],
      
      FVC_mL = lung_base[[fvc_L_cols[i]]] * 1000,
      FEV1_mL = lung_base[[fev1_L_cols[i]]] * 1000,
      
      Age = lung_base$AS01_AGE,
      Sex = lung_base$AS01_SEX,
      Smoking = lung_base$AS01_SMOKEA,
      BMI = lung_base$AS01_BMI,
      
      UACR = lung_base$UACR_combined,
      log2_UACR = lung_base$log2_UACR,
      eGFR10 = lung_base$eGFR10,
      UACR_source = lung_base$UACR_source,
      Albuminuria = lung_base$Albuminuria,
      
      KDIGO_risk = lung_base$KDIGO_risk,
      
      HTN = lung_base$CKM_HTN,
      DM = lung_base$CKM_DM,
      High_TG = lung_base$CKM_high_TG,
      
      Adiposity = lung_base$CKM_adiposity,
      Prediabetes = lung_base$CKM_prediabetes
    )
  })
)

# 5. Spirometry QC

outcomes <- c(
  "FVC", "FEV1", "Ratio",
  "FVC_mL", "FEV1_mL"
)

for (v in outcomes) {
  
  invalid <- which(
    !is.finite(lung_long[[v]]) |
      lung_long[[v]] <= 0
  )
  
  set(
    lung_long,
    i = invalid,
    j = v,
    value = NA_real_
  )
}

lung_long[, Sex := factor(
  Sex, levels = c(1, 2)
)]

lung_long[, Smoking := factor(
  Smoking, levels = 0:3
)]

lung_long[, CKM_stage := factor(
  CKM_stage, levels = 0:3
)]

# 6. QC summary

cat("\n[Integrated data dimension]\n")
print(dim(lung_long))

cat("\n[Participants]\n")
print(uniqueN(lung_long$DIST_ID))

cat("\n[Spirometry available by year]\n")

print(lung_long[, .(
  FVC_N = sum(!is.na(FVC)),
  FEV1_N = sum(!is.na(FEV1)),
  Ratio_N = sum(!is.na(Ratio)),
  FVC_mL_N = sum(!is.na(FVC_mL)),
  FEV1_mL_N = sum(!is.na(FEV1_mL))
), by = Year])

# =====================================================
# Module 16-4: Kidney markers and lung function
# =====================================================

run_kidney_models <- function(outcome, exposure) {
  
  adjustment2 <- c(
    "Age", "Sex", "Smoking",
    "UACR_source"
  )
  
  other_kidney <- if (
    exposure == "log2_UACR"
  ) "eGFR10" else "log2_UACR"
  
  adjustment3 <- c(
    adjustment2,
    other_kidney,
    "BMI", "HTN", "DM", "High_TG"
  )
  
  vars <- unique(c(
    outcome,
    exposure,
    adjustment3,
    "DIST_ID",
    "Year"
  ))
  
  # Same sample for Models 1-3
  d <- lung_long[
    complete.cases(lung_long[, ..vars]) &
      is.finite(log2_UACR) &
      is.finite(eGFR10)
  ]
  
  covariates <- list(
    "Model 1" = exposure,
    
    "Model 2" = c(
      exposure,
      adjustment2
    ),
    
    "Model 3" = c(
      exposure,
      adjustment3
    )
  )
  
  result <- rbindlist(
    lapply(names(covariates), function(m) {
      
      cat(
        "\nRunning:",
        outcome,
        exposure,
        m,
        "\n"
      )
      
      f <- as.formula(
        paste0(
          outcome,
          " ~ Year * (",
          paste(
            covariates[[m]],
            collapse = " + "
          ),
          ") + (1 | DIST_ID)"
        )
      )
      
      fit <- lmer(
        f,
        data = d,
        REML = FALSE
      )
      
      rbindlist(list(
        
        extract_interaction(
          fit, m, exposure
        )[, Association := "Baseline"],
        
        extract_interaction(
          fit, m,
          paste0("Year:", exposure)
        )[, Association := "Annual slope"]
        
      ))[, `:=`(
        Outcome = outcome,
        Exposure = exposure,
        Participants = uniqueN(d$DIST_ID),
        Observations = nobs(fit)
      )]
    })
  )
  
  return(result)
}

# Run all analyses

kidney_all_results <- rbindlist(
  lapply(
    c("FVC", "FEV1", "Ratio"),
    function(y) {
      
      rbindlist(list(
        
        run_kidney_models(
          y, "log2_UACR"
        ),
        
        run_kidney_models(
          y, "eGFR10"
        )
        
      ))
    }
  )
)

# Arrange results

setcolorder(
  kidney_all_results,
  c(
    "Outcome", "Exposure",
    "Association", "Model",
    "Participants", "Observations",
    "Beta", "SE",
    "Lower_95CI", "Upper_95CI",
    "P_value"
  )
)

print(
  kidney_all_results,
  nrows = Inf
)

# Fully adjusted results only

kidney_final_results <- kidney_all_results[
  Model == "Model 3"
]

print(
  kidney_final_results,
  nrows = Inf
)

# Save all results

write_paper_xlsx(
  list(
    All_models = kidney_all_results,
    Fully_adjusted = kidney_final_results
  ),
  file = file.path(output_root, "CKM_Module16_Kidney_Results.xlsx"),
  overwrite = TRUE
)

##### Figure 6 ####################################

# =====================================================
# Module 16-6: Kidney markers - Forest plots
# =====================================================

fig_dir <- file.path(output_root, "CKM_Kidney_Figures")
dir.create(fig_dir, showWarnings = FALSE)

# Fully adjusted results
forest16 <- copy(kidney_final_results)

forest16[, Outcome_label := factor(
  Outcome,
  levels = c("Ratio", "FVC", "FEV1"),
  labels = c("FEV1/FVC", "FVC", "FEV1")
)]

forest16[, Significance := ifelse(
  P_value < 0.05,
  "Significant",
  "Not significant"
)]

# Common theme
theme16 <- theme_paper + theme(legend.position = "none")

# Forest plot function
make_forest16 <- function(exp_name,
                          assoc_name,
                          title_text,
                          subtitle_text) {
  
  d <- forest16[
    Exposure == exp_name &
      Association == assoc_name
  ]
  
  ggplot(d, aes(
    x = Beta,
    y = Outcome_label,
    colour = Significance
  )) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = "grey40",
      linewidth = LW
    ) +
    
    geom_segment(
      aes(
        x = Lower_95CI,
        xend = Upper_95CI,
        yend = Outcome_label
      ),
      linewidth = LW
    ) +
    
    geom_point(
      shape = 15,
      size = MS
    ) +
    
    scale_colour_manual(
      values = c(
        "Significant" = "#0000FF",
        "Not significant" = "#808080"
      )
    ) +
    
    scale_x_continuous(
      expand = expansion(
        mult = c(0.1, 0.1)
      )
    ) +
    
    labs(
      title = title_text,
      subtitle = subtitle_text,
      x = if (assoc_name == "Baseline") {
        "Beta coefficient (95% CI)"
      } else {
        "Beta per year (95% CI)"
      },
      y = NULL
    ) +
    
    theme16
}

# Panel A
p16A <- make_forest16(
  "log2_UACR",
  "Baseline",
  "UACR and baseline lung function",
  "Per doubling of UACR"
)

# Panel B
p16B <- make_forest16(
  "log2_UACR",
  "Annual slope",
  "UACR and annual lung function change",
  "Per doubling of UACR"
)

# Panel C
p16C <- make_forest16(
  "eGFR10",
  "Baseline",
  "eGFR and baseline lung function",
  "Per 10-unit higher eGFR"
)

# Panel D
p16D <- make_forest16(
  "eGFR10",
  "Annual slope",
  "eGFR and annual lung function change",
  "Per 10-unit higher eGFR"
)

# Combine
Figure6 <- (
  (p16A | p16B) /
    (p16C | p16D)
) +
  paper_tags()

print(Figure6)

# =====================================================
# High-resolution export
# =====================================================

# PNG - 1200 dpi
save_kidney_plot(
  Figure6, "Figure6_Kidney_Markers_Forest",
  width = 170, height = 185
)

# Check saved files
print(list.files(
  fig_dir,
  pattern = "Figure6",
  full.names = TRUE
))

# =====================================================
# Module 16-7: Figure 6 final revision
# =====================================================

# Shorten panel titles

p16A <- p16A +
  labs(
    title = "UACR: Baseline",
    subtitle = "Per doubling of UACR",
    x = "Beta (95% CI)"
  )

p16B <- p16B +
  labs(
    title = "UACR: Annual change",
    subtitle = "Per doubling of UACR",
    x = "Beta/year (95% CI)"
  )

p16C <- p16C +
  labs(
    title = "eGFR: Baseline",
    subtitle = "Per 10-unit higher eGFR",
    x = "Beta (95% CI)"
  )

p16D <- p16D +
  labs(
    title = "eGFR: Annual change",
    subtitle = "Per 10-unit higher eGFR",
    x = "Beta/year (95% CI)"
  )

# Combine four panels

Figure6 <- (
  (p16A | p16B) /
    (p16C | p16D)
) +
  paper_tags()

# Common title and margin settings

# Common title, subtitle and margin settings are inherited from theme_paper.

print(Figure6)

# =====================================================
# Save: PNG 1200 dpi + PDF + SVG
# =====================================================

save_kidney_plot(
  Figure6,
  "Figure6_Kidney_Markers_Forest_Final",
  width = 170,
  height = 185
)

# Check saved files

print(list.files(
  fig_dir,
  pattern = "Figure6.*Final",
  full.names = TRUE
))

# =====================================================
# Module 17-1: Baseline lung function validation
# =====================================================

# 1. Baseline data only
baseline_lung <- copy(
  lung_long[Year == 0]
)

stopifnot(!anyDuplicated(baseline_lung$DIST_ID))

print(dim(baseline_lung))

# 2. Regression function
run_baseline17 <- function(outcome, exposure) {
  
  cov2 <- c(
    "Age", "Sex", "Smoking",
    "UACR_source"
  )
  
  other_kidney <- if (
    exposure == "log2_UACR"
  ) "eGFR10" else "log2_UACR"
  
  cov3 <- c(
    cov2, other_kidney,
    "BMI", "HTN", "DM", "High_TG"
  )
  
  required <- unique(c(
    outcome, exposure, cov3
  ))
  
  # Same analytical sample for Models 1-3
  d <- baseline_lung[
    complete.cases(baseline_lung[, ..required]) &
      is.finite(log2_UACR) &
      is.finite(eGFR10)
  ]
  
  model_vars <- list(
    "Model 1" = exposure,
    "Model 2" = c(exposure, cov2),
    "Model 3" = c(exposure, cov3)
  )
  
  rbindlist(lapply(names(model_vars), function(m) {
    
    f <- reformulate(
      model_vars[[m]],
      response = outcome
    )
    
    fit <- lm(f, data = d)
    
    co <- summary(fit)$coefficients
    ci <- confint(fit, parm = exposure)
    
    data.table(
      Outcome = outcome,
      Exposure = exposure,
      Model = m,
      N = nobs(fit),
      Beta = co[exposure, "Estimate"],
      SE = co[exposure, "Std. Error"],
      Lower_95CI = ci[1, 1],
      Upper_95CI = ci[1, 2],
      P_value = co[exposure, "Pr(>|t|)"]
    )
  }))
}

# 3. Run all baseline models
baseline_results17 <- rbindlist(
  lapply(c("FEV1", "FVC", "Ratio"), function(y) {
    
    rbindlist(list(
      run_baseline17(y, "log2_UACR"),
      run_baseline17(y, "eGFR10")
    ))
    
  })
)

# 4. Fully adjusted results
baseline_final17 <- baseline_results17[
  Model == "Model 3"
]

cat("\n[All baseline results]\n")
print(baseline_results17, nrows = Inf)

cat("\n[Fully adjusted baseline results]\n")
print(baseline_final17)

# =====================================================
# Module 17-2: Compare LMM and baseline regression
# =====================================================

lmm_baseline <- copy(
  kidney_final_results[
    Association == "Baseline",
    .(
      Outcome,
      Exposure,
      N = Participants,
      Beta,
      Lower_95CI,
      Upper_95CI,
      P_value
    )
  ]
)

lmm_baseline[, Method := "Longitudinal LMM"]

lm_baseline <- baseline_final17[, .(
  Outcome,
  Exposure,
  N,
  Beta,
  Lower_95CI,
  Upper_95CI,
  P_value
)]

lm_baseline[, Method := "Baseline regression"]

comparison17 <- rbindlist(list(
  lmm_baseline,
  lm_baseline
))

setorder(comparison17, Exposure, Outcome, Method)

print(comparison17, nrows = Inf)

# =====================================================
# Module 17-3: Validation forest plots
# =====================================================

plot17 <- copy(comparison17)

plot17[, Outcome_label := factor(
  Outcome,
  levels = c("Ratio", "FVC", "FEV1"),
  labels = c("FEV1/FVC", "FVC", "FEV1")
)]

plot17[, Method := factor(
  Method,
  levels = c(
    "Longitudinal LMM",
    "Baseline regression"
  )
)]

pd17 <- position_dodge(width = 0.45)

theme17 <- theme_paper

make_forest17 <- function(exposure, title, subtitle) {
  
  ggplot(
    plot17[Exposure == exposure],
    aes(
      x = Beta,
      y = Outcome_label,
      colour = Method,
      shape = Method,
      group = Method
    )
  ) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = "grey40", linewidth = LW
    ) +
    
    geom_errorbar(
      aes(
        xmin = Lower_95CI,
        xmax = Upper_95CI
      ),
      orientation = "y",
      width = 0.12,
      linewidth = LW,
      position = pd17
    ) +
    
    geom_point(
      size = MS,
      position = pd17
    ) +
    
    scale_colour_manual(values = c(
      "Longitudinal LMM" = "#0000FF",
      "Baseline regression" = "#FF0000"
    )) +
    
    scale_shape_manual(values = c(
      "Longitudinal LMM" = 15,
      "Baseline regression" = 16
    )) +
    
    labs(
      title = title,
      subtitle = subtitle,
      x = "Beta (95% CI)",
      y = NULL
    ) +
    
    theme17
}

# Panel A
p17A <- make_forest17(
  "log2_UACR",
  "UACR: Baseline validation",
  "Per doubling of UACR"
)

# Panel B
p17B <- make_forest17(
  "eGFR10",
  "eGFR: Baseline validation",
  "Per 10-unit higher eGFR"
)

# Combined figure
Figure17 <- (
  p17A | p17B
) +
  plot_layout(guides = "collect") +
  paper_tags()

Figure17 <- Figure17 & theme(legend.position = "bottom")

print(Figure17)

# =====================================================
# High-resolution export
# =====================================================

save_kidney_plot(
  Figure17,
  "Supplementary_Baseline_Validation",
  width = 170,
  height = 125
)

save_kidney_plot(
  p17A,
  "Baseline_Validation_UACR",
  width = 85,
  height = 125
)

save_kidney_plot(
  p17B,
  "Baseline_Validation_eGFR",
  width = 85,
  height = 125
)

# =====================================================
# Module 17-4: Export results
# =====================================================

write_paper_xlsx(
  list(
    All_models = baseline_results17,
    Fully_adjusted = baseline_final17,
    LMM_vs_Baseline = comparison17
  ),
  file = file.path(output_root, "CKM_Module17_Baseline_Validation.xlsx"),
  overwrite = TRUE
)

# Saved figures
print(list.files(
  fig_dir,
  pattern = "Validation",
  full.names = TRUE
))

# Open output folder

# =====================================================
# Module 18-1: Random slope sensitivity analysis
# =====================================================

stopifnot(exists("lung_long"))

# Output folder
dir.create(file.path(output_root, "CKM_Module18"), showWarnings = FALSE)

# Analysis function
run_random_slope18 <- function(outcome) {
  
  cat("\n==========", outcome, "==========\n")
  
  vars <- c(
    outcome, "DIST_ID", "Year",
    "CKM_stage", "Age", "Sex", "Smoking"
  )
  
  # Use identical participants and observations
  d <- copy(
    lung_long[
      complete.cases(lung_long[, ..vars]),
      ..vars
    ]
  )
  
  d[, CKM_stage := factor(CKM_stage, levels = 0:3)]
  
  # Random intercept model
  f_RI <- as.formula(paste0(
    outcome,
    " ~ Year * (CKM_stage + Age + Sex + Smoking)",
    " + (1 | DIST_ID)"
  ))
  
  # Random intercept + slope model
  f_RS <- as.formula(paste0(
    outcome,
    " ~ Year * (CKM_stage + Age + Sex + Smoking)",
    " + (1 + Year | DIST_ID)"
  ))
  
  cat("Running random intercept model...\n")
  
  fit_RI <- lmer(
    f_RI,
    data = d,
    REML = FALSE
  )
  
  cat("Running random slope model...\n")
  
  fit_RS <- lmer(
    f_RS,
    data = d,
    REML = FALSE,
    control = lmerControl(
      optimizer = "bobyqa",
      optCtrl = list(maxfun = 100000)
    )
  )
  
  fits <- list(
    "Random intercept" = fit_RI,
    "Random slope" = fit_RS
  )
  
  # Annual decline by CKM stage
  slopes <- rbindlist(
    lapply(names(fits), function(m) {
      
      tr <- emtrends(
        fits[[m]],
        ~ CKM_stage,
        var = "Year",
        lmer.df = "asymptotic"
      )
      
      res <- as.data.table(
        summary(tr, infer = c(TRUE, TRUE))
      )
      
      res[, `:=`(
        Outcome = outcome,
        Model = m,
        Participants = uniqueN(d$DIST_ID),
        Observations = nobs(fits[[m]])
      )]
      
      res
    })
  )
  
  # Differences in decline versus Stage 0
  contrasts <- rbindlist(
    lapply(names(fits), function(m) {
      
      tr <- emtrends(
        fits[[m]],
        ~ CKM_stage,
        var = "Year",
        lmer.df = "asymptotic"
      )
      
      res <- as.data.table(
        summary(
          contrast(
            tr,
            method = list(
              "Stage 1 vs 0" = c(-1, 1, 0, 0),
              "Stage 2 vs 0" = c(-1, 0, 1, 0),
              "Stage 3 vs 0" = c(-1, 0, 0, 1)
            )
          ),
          infer = c(TRUE, TRUE),
          adjust = "none"
        )
      )
      
      res[, P_Holm := p.adjust(
        p.value, method = "holm"
      )]
      
      res[, `:=`(
        Outcome = outcome,
        Model = m
      )]
      
      res
    })
  )
  
  # Global stage-by-time interaction
  interactions <- rbindlist(
    lapply(names(fits), function(m) {
      
      a <- as.data.frame(
        anova(
          fits[[m]],
          type = 3,
          ddf = "Satterthwaite"
        )
      )
      
      term <- grep(
        "Year:CKM_stage|CKM_stage:Year",
        rownames(a),
        value = TRUE
      )
      
      data.table(
        Outcome = outcome,
        Model = m,
        P_interaction = a[term, "Pr(>F)"]
      )
    })
  )
  
  # Model fit and convergence checks
  diagnostics <- rbindlist(
    lapply(names(fits), function(m) {
      
      fit <- fits[[m]]
      
      msg <- fit@optinfo$conv$lme4$messages
      
      data.table(
        Outcome = outcome,
        Model = m,
        AIC = AIC(fit),
        BIC = BIC(fit),
        Singular = isSingular(fit),
        Convergence = if (is.null(msg)) {
          "OK"
        } else {
          paste(msg, collapse = "; ")
        }
      )
    })
  )
  
  list(
    slopes = slopes,
    contrasts = contrasts,
    interactions = interactions,
    diagnostics = diagnostics,
    fits = fits
  )
}

# =====================================================
# Analyze the three pulmonary function outcomes
# =====================================================

results18 <- lapply(
  c("FVC", "FEV1", "Ratio"),
  run_random_slope18
)

names(results18) <- c("FVC", "FEV1", "Ratio")

slopes18 <- rbindlist(
  lapply(results18, function(x) x$slopes)
)

contrasts18 <- rbindlist(
  lapply(results18, function(x) x$contrasts)
)

interactions18 <- rbindlist(
  lapply(results18, function(x) x$interactions)
)

diagnostics18 <- rbindlist(
  lapply(results18, function(x) x$diagnostics)
)

# Print key results
cat("\n[Stage x Time interactions]\n")
print(interactions18)

cat("\n[Stage 1 vs Stage 0]\n")
print(contrasts18[contrast == "Stage 1 vs 0"])

cat("\n[Model diagnostics]\n")
print(diagnostics18)

cat("\n[All annual slopes]\n")
print(slopes18)

# =====================================================
# Module 18-3: Sensitivity forest plot
# =====================================================

plot18 <- copy(contrasts18)

plot18[, Outcome_label := factor(
  Outcome,
  levels = c("FEV1", "FVC", "Ratio"),
  labels = c("FEV1", "FVC", "FEV1/FVC")
)]

plot18[, contrast := factor(
  contrast,
  levels = c(
    "Stage 3 vs 0",
    "Stage 2 vs 0",
    "Stage 1 vs 0"
  )
)]

plot18[, Model := factor(
  Model,
  levels = c(
    "Random intercept",
    "Random slope"
  )
)]

pd18 <- position_dodge(width = 0.5)

p18 <- ggplot(
  plot18,
  aes(
    x = estimate,
    y = contrast,
    colour = Model,
    shape = Model,
    group = Model
  )
) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey40", linewidth = LW
  ) +
  
  geom_errorbar(
    aes(
      xmin = asymp.LCL,
      xmax = asymp.UCL
    ),
    orientation = "y",
    width = 0.12,
    position = pd18,
    linewidth = LW
  ) +
  
  geom_point(
    position = pd18,
    size = MS
  ) +
  
  facet_wrap(
    ~ Outcome_label,
    scales = "free_x",
    nrow = 1
  ) +
  
  scale_colour_manual(
    values = c(
      "Random intercept" = "#0000FF",
      "Random slope" = "#FF0000"
    )
  ) +
  
  scale_shape_manual(
    values = c(
      "Random intercept" = 15,
      "Random slope" = 16
    )
  ) +
  
  labs(
    title = "Sensitivity analysis: Random slope models",
    x = "Annual slope difference (95% CI)",
    y = NULL
  ) +
  
  theme_paper + theme(strip.background = element_blank())

print(p18)

# PNG 1200 dpi
save_kidney_plot(
  p18, "Random_Slope_Sensitivity",
  width = 170, height = 115,
  out_dir = file.path(output_root, "CKM_Module18")
)

# =====================================================
# Module 18-4: Save results
# =====================================================

write_paper_xlsx(
  list(
    Annual_slopes = slopes18,
    Pairwise_comparisons = contrasts18,
    Interactions = interactions18,
    Model_diagnostics = diagnostics18
  ),
  file = file.path(output_root, "CKM_Module18/Random_Slope_Results.xlsx"),
  overwrite = TRUE
)

print(
  contrasts18[Model == "Random slope"],
  nrows = Inf
)

# Module 19-1: Height variable check

grep(
  "^AS01_.*(HEIGHT|HT$)",
  names(ASAS_CKM),
  value = TRUE
)

summary(ASAS_CKM$AS01_HEIGHT)

# =====================================================
# Module 19-2: Absolute lung function decline (mL/year)
# =====================================================

dir.create(file.path(output_root, "CKM_Module19"), showWarnings = FALSE)

# 1. Add baseline height
height_data <- ASAS_CKM[
  CKM_stage_final %in% 0:3,
  .(
    DIST_ID,
    Height = AS01_HEIGHT
  )
]

stopifnot(!anyDuplicated(height_data$DIST_ID))

lung19 <- merge(
  lung_long,
  height_data,
  by = "DIST_ID"
)

# Check height distribution and unit
summary(lung19$Height)

# Exclude nonfinite or nonpositive values
lung19[
  !is.finite(Height) | Height <= 0,
  Height := NA_real_
]

# 2. Analysis function
run_absolute19 <- function(outcome) {
  
  cat("\n==========", outcome, "==========\n")
  
  vars <- c(
    outcome, "Year", "DIST_ID",
    "CKM_stage", "Age", "Sex",
    "Smoking", "Height"
  )
  
  d <- lung19[
    complete.cases(lung19[, ..vars]),
    ..vars
  ]
  
  f_RI <- as.formula(paste0(
    outcome,
    " ~ Year * (CKM_stage + Age + Sex + ",
    "Smoking + Height) + (1 | DIST_ID)"
  ))
  
  f_RS <- as.formula(paste0(
    outcome,
    " ~ Year * (CKM_stage + Age + Sex + ",
    "Smoking + Height) + (1 + Year | DIST_ID)"
  ))
  
  cat("Running random intercept...\n")
  
  fit_RI <- lmer(
    f_RI,
    data = d,
    REML = FALSE
  )
  
  cat("Running random slope...\n")
  
  fit_RS <- lmer(
    f_RS,
    data = d,
    REML = FALSE,
    control = lmerControl(
      optimizer = "bobyqa",
      optCtrl = list(maxfun = 100000)
    )
  )
  
  fits <- list(
    "Random intercept" = fit_RI,
    "Random slope" = fit_RS
  )
  
  # 3. Annual slopes
  slopes <- rbindlist(
    lapply(names(fits), function(m) {
      
      tr <- emtrends(
        fits[[m]],
        ~ CKM_stage,
        var = "Year",
        lmer.df = "asymptotic"
      )
      
      res <- as.data.table(
        summary(tr, infer = c(TRUE, TRUE))
      )
      
      res[, `:=`(
        Outcome = outcome,
        Model = m,
        Participants = uniqueN(d$DIST_ID),
        Observations = nobs(fits[[m]])
      )]
      
      res
    })
  )
  
  # 4. Stage 0 reference comparisons
  contrasts <- rbindlist(
    lapply(names(fits), function(m) {
      
      tr <- emtrends(
        fits[[m]],
        ~ CKM_stage,
        var = "Year",
        lmer.df = "asymptotic"
      )
      
      res <- as.data.table(
        summary(
          contrast(
            tr,
            method = list(
              "Stage 1 vs 0" = c(-1, 1, 0, 0),
              "Stage 2 vs 0" = c(-1, 0, 1, 0),
              "Stage 3 vs 0" = c(-1, 0, 0, 1)
            )
          ),
          infer = c(TRUE, TRUE),
          adjust = "none"
        )
      )
      
      res[, P_Holm := p.adjust(
        p.value,
        method = "holm"
      )]
      
      res[, `:=`(
        Outcome = outcome,
        Model = m
      )]
      
      res
    })
  )
  
  # 5. Global interaction
  interactions <- rbindlist(
    lapply(names(fits), function(m) {
      
      a <- as.data.frame(
        anova(
          fits[[m]],
          type = 3,
          ddf = "Satterthwaite"
        )
      )
      
      term <- grep(
        "Year:CKM_stage|CKM_stage:Year",
        rownames(a),
        value = TRUE
      )
      
      data.table(
        Outcome = outcome,
        Model = m,
        P_interaction = a[term, "Pr(>F)"]
      )
    })
  )
  
  # 6. Diagnostics
  diagnostics <- rbindlist(
    lapply(names(fits), function(m) {
      
      fit <- fits[[m]]
      msg <- fit@optinfo$conv$lme4$messages
      
      data.table(
        Outcome = outcome,
        Model = m,
        AIC = AIC(fit),
        BIC = BIC(fit),
        Singular = isSingular(fit),
        Convergence = if (is.null(msg)) {
          "OK"
        } else {
          paste(msg, collapse = "; ")
        }
      )
    })
  )
  
  list(
    slopes = slopes,
    contrasts = contrasts,
    interactions = interactions,
    diagnostics = diagnostics,
    fits = fits
  )
}

# =====================================================
# Run FEV1 and FVC models
# =====================================================

results19 <- lapply(
  c("FEV1_mL", "FVC_mL"),
  run_absolute19
)

names(results19) <- c("FEV1_mL", "FVC_mL")

slopes19 <- rbindlist(
  lapply(results19, function(x) x$slopes)
)

contrasts19 <- rbindlist(
  lapply(results19, function(x) x$contrasts)
)

interactions19 <- rbindlist(
  lapply(results19, function(x) x$interactions)
)

diagnostics19 <- rbindlist(
  lapply(results19, function(x) x$diagnostics)
)

# Results
print(interactions19)
print(diagnostics19)

print(
  slopes19[Model == "Random slope"]
)

print(
  contrasts19[
    contrast == "Stage 1 vs 0"
  ]
)

# =====================================================
# Module 19-3: Annual decline figure
# =====================================================

plot19 <- copy(
  slopes19[Model == "Random slope"]
)

plot19[, Outcome_label := factor(
  Outcome,
  levels = c("FEV1_mL", "FVC_mL"),
  labels = c("FEV1", "FVC")
)]

stage_colors <- c(
  "0" = "#0000FF",
  "1" = "#FF8C00",
  "2" = "#00A000",
  "3" = "#FF0000"
)

make_plot19 <- function(outcome_name, title_text) {
  
  d <- plot19[Outcome == outcome_name]
  
  pval <- interactions19[
    Outcome == outcome_name &
      Model == "Random slope",
    P_interaction
  ]
  
  ggplot(
    d,
    aes(
      x = CKM_stage,
      y = Year.trend,
      fill = CKM_stage
    )
  ) +
    
    geom_col(width = 0.55) +
    
    geom_errorbar(
      aes(
        ymin = asymp.LCL,
        ymax = asymp.UCL
      ),
      width = 0.13,
      linewidth = LW
    ) +
    
    geom_hline(
      yintercept = 0,
      colour = "grey40", linewidth = LW
    ) +
    
    scale_fill_manual(values = stage_colors) +
    
    scale_x_discrete(labels = paste(
      "Stage", 0:3
    )) +
    
    labs(
      title = title_text,
      subtitle = paper_p(pval, interaction = TRUE),
      x = "CKM stage",
      y = "Annual change (mL/year)"
    ) +
    
    theme_paper + theme(legend.position = "none")
}

p19A <- make_plot19(
  "FEV1_mL",
  "Annual FEV1 change"
)

p19B <- make_plot19(
  "FVC_mL",
  "Annual FVC change"
)

Figure19 <- (
  p19A | p19B
) +
  paper_tags()

print(Figure19)

# =====================================================
# High-resolution export
# =====================================================

save_kidney_plot(
  Figure19, "Absolute_Lung_Decline",
  width = 170, height = 120,
  out_dir = file.path(output_root, "CKM_Module19")
)

# =====================================================
# Module 19-4: Export results
# =====================================================

write_paper_xlsx(
  list(
    Annual_slopes = slopes19,
    Pairwise_comparisons = contrasts19,
    Interactions = interactions19,
    Model_diagnostics = diagnostics19
  ),
  file = file.path(output_root, "CKM_Module19/Absolute_Decline_Results.xlsx"),
  overwrite = TRUE
)

# =====================================================
# Module 20-1: Stage 1 subgroup classification
# =====================================================

stage1_base <- copy(
  lung_base[CKM_stage_final %in% c(0, 1)]
)

stage1_base[, Stage1_group := fcase(
  
  CKM_stage_final == 0,
  "Stage 0",
  
  CKM_stage_final == 1 &
    CKM_adiposity %in% TRUE &
    CKM_prediabetes %in% FALSE,
  "Adiposity only",
  
  CKM_stage_final == 1 &
    CKM_adiposity %in% FALSE &
    CKM_prediabetes %in% TRUE,
  "Prediabetes only",
  
  CKM_stage_final == 1 &
    CKM_adiposity %in% TRUE &
    CKM_prediabetes %in% TRUE,
  "Both",
  
  default = "Check"
)]

# Group sample size

cat("\n[Stage 1 subgroup N]\n")

print(table(
  stage1_base$Stage1_group,
  useNA = "ifany"
))

# Stage 1 subgroup percentages

cat("\n[Stage 1 subgroup percentages]\n")

print(round(
  prop.table(
    table(
      stage1_base[
        CKM_stage_final == 1,
        Stage1_group
      ]
    )
  ) * 100,
  2
))

# Baseline characteristics

stage1_summary <- stage1_base[, .(
  
  N = .N,
  
  Age_mean = mean(
    AS01_AGE, na.rm = TRUE
  ),
  
  Male_pct = mean(
    AS01_SEX == 1, na.rm = TRUE
  ) * 100,
  
  BMI_mean = mean(
    AS01_BMI, na.rm = TRUE
  ),
  
  eGFR_mean = mean(
    AS01_eGFR, na.rm = TRUE
  ),
  
  UACR_median = median(
    UACR_combined, na.rm = TRUE
  ),
  
  FEV1_mean = mean(
    AS01_SPFEVPP, na.rm = TRUE
  ),
  
  FVC_mean = mean(
    AS01_SPFVCPP, na.rm = TRUE
  ),
  
  Ratio_mean = mean(
    AS01_SPFEV_FVCB, na.rm = TRUE
  )
  
), by = Stage1_group]

print(stage1_summary)

# =====================================================
# Module 20-2: Longitudinal subgroup analysis
# =====================================================

dir.create(file.path(output_root, "CKM_Module20"), showWarnings = FALSE)

# Prepare subgroup data

lung20 <- merge(
  
  lung_long[
    CKM_stage %in% c("0", "1")
  ],
  
  stage1_base[, .(
    DIST_ID,
    Stage1_group
  )],
  
  by = "DIST_ID"
)

lung20 <- lung20[
  Stage1_group != "Check"
]

lung20[, Stage1_group := factor(
  Stage1_group,
  levels = c(
    "Stage 0",
    "Adiposity only",
    "Prediabetes only",
    "Both"
  )
)]

# Add baseline height

height20 <- ASAS_CKM[
  CKM_stage_final %in% c(0, 1),
  .(
    DIST_ID,
    Height = AS01_HEIGHT
  )
]

lung20 <- merge(
  lung20,
  height20,
  by = "DIST_ID"
)

# Analysis function

run_stage1_20 <- function(outcome) {
  
  cat("\n==========", outcome, "==========\n")
  
  covariates <- c(
    "Age", "Sex", "Smoking"
  )
  
  # Additional height adjustment for mL outcomes
  
  if (outcome %in% c("FVC_mL", "FEV1_mL")) {
    
    covariates <- c(
      covariates, "Height"
    )
  }
  
  vars <- c(
    outcome,
    "Year",
    "DIST_ID",
    "Stage1_group",
    covariates
  )
  
  d <- lung20[
    complete.cases(lung20[, ..vars]),
    ..vars
  ]
  
  d <- droplevels(d)
  
  f <- as.formula(paste0(
    
    outcome,
    
    " ~ Year * (Stage1_group + ",
    
    paste(
      covariates,
      collapse = " + "
    ),
    
    ") + (1 + Year | DIST_ID)"
  ))
  
  fit <- lmer(
    f,
    data = d,
    REML = FALSE,
    control = lmerControl(
      optimizer = "bobyqa",
      optCtrl = list(maxfun = 100000)
    )
  )
  
  # Annual slopes
  
  tr <- emtrends(
    fit,
    ~ Stage1_group,
    var = "Year",
    lmer.df = "asymptotic"
  )
  
  slopes <- as.data.table(
    summary(tr, infer = c(TRUE, TRUE))
  )
  
  slopes[, Outcome := outcome]
  
  # All groups compared against Stage 0
  
  comparisons <- as.data.table(
    summary(
      contrast(
        tr,
        method = "trt.vs.ctrl",
        ref = 1
      ),
      infer = c(TRUE, TRUE),
      adjust = "none"
    )
  )
  
  comparisons[, P_Holm := p.adjust(
    p.value,
    method = "holm"
  )]
  
  comparisons[, Outcome := outcome]
  
  # Comparisons among Stage 1 subgroups
  
  within_stage1 <- as.data.table(
    summary(
      pairs(tr, adjust = "none"),
      infer = c(TRUE, TRUE)
    )
  )
  
  within_stage1 <- within_stage1[
    !grepl("Stage 0", contrast)
  ]
  
  within_stage1[, P_Holm := p.adjust(
    p.value,
    method = "holm"
  )]
  
  within_stage1[, Outcome := outcome]
  
  # Global interaction
  
  a <- as.data.frame(
    anova(
      fit,
      type = 3,
      ddf = "Satterthwaite"
    )
  )
  
  term <- grep(
    "Year:Stage1_group|Stage1_group:Year",
    rownames(a),
    value = TRUE
  )
  
  interaction <- data.table(
    Outcome = outcome,
    P_interaction = a[term, "Pr(>F)"]
  )
  
  # Diagnostics
  
  msg <- fit@optinfo$conv$lme4$messages
  
  diagnostics <- data.table(
    
    Outcome = outcome,
    
    Participants = uniqueN(d$DIST_ID),
    
    Observations = nobs(fit),
    
    Singular = isSingular(fit),
    
    Convergence = if (is.null(msg)) {
      "OK"
    } else {
      paste(msg, collapse = "; ")
    }
  )
  
  sample_size <- d[, .(
    Participants = uniqueN(DIST_ID),
    Observations = .N
  ), by = Stage1_group]
  
  sample_size[, Outcome := outcome]
  
  list(
    fit = fit,
    slopes = slopes,
    comparisons = comparisons,
    within_stage1 = within_stage1,
    interaction = interaction,
    diagnostics = diagnostics,
    sample_size = sample_size
  )
}

# Run all outcomes

outcomes20 <- c(
  "FVC",
  "FVC_mL",
  "FEV1",
  "FEV1_mL",
  "Ratio"
)

results20 <- lapply(
  outcomes20,
  run_stage1_20
)

names(results20) <- outcomes20

# Combine results

slopes20 <- rbindlist(
  lapply(results20, function(x) x$slopes)
)

contrasts20 <- rbindlist(
  lapply(results20, function(x) x$comparisons)
)

within20 <- rbindlist(
  lapply(results20, function(x) x$within_stage1)
)

interactions20 <- rbindlist(
  lapply(results20, function(x) x$interaction)
)

diagnostics20 <- rbindlist(
  lapply(results20, function(x) x$diagnostics)
)

sample20 <- rbindlist(
  lapply(results20, function(x) x$sample_size)
)

# Main results

print(interactions20)

print(
  slopes20[Outcome %in% c("FVC", "FVC_mL")]
)

print(
  contrasts20[Outcome %in% c("FVC", "FVC_mL")]
)

print(
  within20[Outcome %in% c("FVC", "FVC_mL")]
)

print(diagnostics20)
print(sample20)

# =====================================================
# Module 20-3: Figures and high-resolution export
# =====================================================

stage1_colors <- c(
  "Stage 0" = "#0000FF",
  "Adiposity only" = "#D2691E",
  "Prediabetes only" = "#A0522D",
  "Both" = "#8B4513"
)

stage1_labels <- c(
  "Stage 0" = "Stage 0",
  "Adiposity only" = "Adiposity\nonly",
  "Prediabetes only" = "Prediabetes\nonly",
  "Both" = "Both"
)

make_plot20 <- function(outcome, title, y_title) {
  
  d <- slopes20[Outcome == outcome]
  
  pval <- interactions20[
    Outcome == outcome,
    P_interaction
  ]
  
  p_label <- paper_p(pval, interaction = TRUE)
  
  ggplot(
    d,
    aes(
      x = Stage1_group,
      y = Year.trend,
      fill = Stage1_group
    )
  ) +
    
    geom_col(width = 0.55) +
    
    geom_errorbar(
      aes(
        ymin = asymp.LCL,
        ymax = asymp.UCL
      ),
      width = 0.13,
      linewidth = LW
    ) +
    
    geom_hline(
      yintercept = 0,
      colour = "grey40", linewidth = LW
    ) +
    
    scale_fill_manual(
      values = stage1_colors
    ) +
    
    scale_x_discrete(
      labels = stage1_labels
    ) +
    
    labs(
      title = title,
      subtitle = p_label,
      x = "Baseline risk group",
      y = y_title
    ) +
    
    theme_paper + theme(legend.position = "none")
}

# FVC % predicted

p20A <- make_plot20(
  "FVC",
  "Annual FVC change",
  "Change (% predicted points/year)"
)

# FVC absolute volume

p20B <- make_plot20(
  "FVC_mL",
  "Absolute FVC change",
  "Change (mL/year)"
)

Figure20 <- (
  p20A | p20B
) +
  paper_tags()

print(Figure20)

# PNG 1200 dpi

save_kidney_plot(
  Figure20, "Stage1_FVC_Subgroups",
  width = 170, height = 130,
  out_dir = file.path(output_root, "CKM_Module20")
)

# =====================================================
# Module 20-4: Export results
# =====================================================

write_paper_xlsx(
  list(
    Baseline_characteristics = stage1_summary,
    Annual_slopes = slopes20,
    Comparisons_vs_Stage0 = contrasts20,
    Within_Stage1 = within20,
    Global_interaction = interactions20,
    Model_diagnostics = diagnostics20,
    Sample_size = sample20
  ),
  file = file.path(output_root, "CKM_Module20/Stage1_Subgroup_Results.xlsx"),
  overwrite = TRUE
)

# =====================================================
# Module 21-1: Participant selection
# =====================================================

dir.create(file.path(output_root, "CKM_Module21"), showWarnings = FALSE)

selection21 <- data.table(
  
  Category = c(
    "Original cohort",
    "Missing eGFR or UACR",
    "Clinical CVD without CKM risk",
    "Final CKM staged population",
    "Stage 4 excluded",
    "Primary Stage 0-3 population"
  ),
  
  N = c(
    nrow(ASAS_CKM),
    
    sum(!ASAS_CKM$CKM_eligible),
    
    sum(
      ASAS_CKM$CKM_eligible %in% TRUE &
        ASAS_CKM$CKM_exclude_CVD_only %in% TRUE
    ),
    
    sum(!is.na(ASAS_CKM$CKM_stage_final)),
    
    sum(ASAS_CKM$CKM_stage_final %in% 4L),
    
    sum(ASAS_CKM$CKM_stage_final %in% 0:3)
  )
)

print(selection21)

# =====================================================
# Module 21-2: Included vs excluded participants
# =====================================================

# Select required variables only
bias_cols <- c(
  "DIST_ID",
  "CKM_eligible",
  "AS01_AGE",
  "AS01_SEX",
  "AS01_BMI",
  "AS01_SMOKEA",
  "AS01_HEIGHT",
  "AS01_SPFEVPP",
  "AS01_SPFVCPP",
  "AS01_SPFEV_FVCB"
)

bias21 <- copy(
  ASAS_CKM[, ..bias_cols]
)

bias21[, Group := ifelse(
  CKM_eligible,
  "Included",
  "Excluded"
)]

# Smoking: current smoker
bias21[, Current_smoker := fifelse(
  AS01_SMOKEA %in% c(2, 3), 1,
  fifelse(
    AS01_SMOKEA %in% c(0, 1), 0,
    NA_real_
  )
)]

bias21[, Male := fifelse(
  AS01_SEX == 1, 1,
  fifelse(
    AS01_SEX == 2, 0, NA_real_
  )
)]

# Basic QC
for (v in c(
  "AS01_SPFEVPP",
  "AS01_SPFVCPP",
  "AS01_SPFEV_FVCB",
  "AS01_BMI",
  "AS01_HEIGHT"
)) {
  
  x <- as.numeric(bias21[[v]])
  x[!is.finite(x) | x <= 0] <- NA_real_
  
  set(bias21, j = v, value = x)
}

# Continuous variable comparison
continuous21 <- function(var, label) {
  
  a <- bias21[Group == "Included"][[var]]
  b <- bias21[Group == "Excluded"][[var]]
  
  a <- a[is.finite(a)]
  b <- b[is.finite(b)]
  
  pooled_sd <- sqrt(
    (var(a) + var(b)) / 2
  )
  
  data.table(
    Variable = label,
    Included_N = length(a),
    Excluded_N = length(b),
    
    Included = sprintf(
      "%.2f (%.2f)",
      mean(a), sd(a)
    ),
    
    Excluded = sprintf(
      "%.2f (%.2f)",
      mean(b), sd(b)
    ),
    
    SMD = (mean(a) - mean(b)) / pooled_sd,
    
    P_value = t.test(a, b)$p.value
  )
}

# Binary variable comparison
binary21 <- function(var, label) {
  
  a <- bias21[Group == "Included"][[var]]
  b <- bias21[Group == "Excluded"][[var]]
  
  a <- a[!is.na(a)]
  b <- b[!is.na(b)]
  
  p1 <- mean(a)
  p2 <- mean(b)
  
  pooled_sd <- sqrt(
    (p1 * (1 - p1) +
       p2 * (1 - p2)) / 2
  )
  
  tb <- rbind(
    c(sum(a == 1), sum(a == 0)),
    c(sum(b == 1), sum(b == 0))
  )
  
  data.table(
    Variable = label,
    Included_N = length(a),
    Excluded_N = length(b),
    
    Included = sprintf(
      "%d (%.1f%%)",
      sum(a == 1), p1 * 100
    ),
    
    Excluded = sprintf(
      "%d (%.1f%%)",
      sum(b == 1), p2 * 100
    ),
    
    SMD = (p1 - p2) / pooled_sd,
    
    P_value = chisq.test(
      tb, correct = FALSE
    )$p.value
  )
}

# Final comparison table
bias_results21 <- rbindlist(list(
  
  continuous21(
    "AS01_AGE", "Age, years"
  ),
  
  binary21(
    "Male", "Male, n (%)"
  ),
  
  continuous21(
    "AS01_BMI", "BMI, kg/m2"
  ),
  
  continuous21(
    "AS01_HEIGHT", "Height, cm"
  ),
  
  binary21(
    "Current_smoker", "Current smoking, n (%)"
  ),
  
  continuous21(
    "AS01_SPFEVPP", "FEV1, % predicted"
  ),
  
  continuous21(
    "AS01_SPFVCPP", "FVC, % predicted"
  ),
  
  continuous21(
    "AS01_SPFEV_FVCB", "FEV1/FVC, %"
  )
))

bias_results21[, Absolute_SMD := abs(SMD)]

print(bias_results21)

# =====================================================
# Module 21-3: Spirometry availability by visit
# =====================================================

followup21 <- lung_long[, .(
  
  Total_N = uniqueN(DIST_ID),
  
  FEV1_N = sum(!is.na(FEV1)),
  
  FVC_N = sum(!is.na(FVC)),
  
  Ratio_N = sum(!is.na(Ratio)),
  
  All_spirometry_N = sum(
    complete.cases(FEV1, FVC, Ratio)
  )
  
), by = .(CKM_stage, Year)]

followup21[, FVC_pct :=
             FVC_N / Total_N * 100
]

followup21[, FEV1_pct :=
             FEV1_N / Total_N * 100
]

setorder(followup21, CKM_stage, Year)

print(followup21, nrows = Inf)

# Supplementary table: FVC availability
followup_wide21 <- dcast(
  followup21,
  Year ~ CKM_stage,
  value.var = "FVC_N"
)

print(followup_wide21)

# =====================================================
# Module 21-3: Available visits summary (Corrected)
# =====================================================

visits21 <- lung_long[, .(
  Available_visits = sum(!is.na(FVC))
), by = .(DIST_ID, CKM_stage)]

visit_summary21 <- visits21[, .(
  
  Total_N = .N,
  
  Mean_visits = as.numeric(
    mean(Available_visits)
  ),
  
  Median_visits = as.numeric(
    median(Available_visits)
  ),
  
  Zero_visits = sum(Available_visits == 0),
  
  One_visit = sum(Available_visits == 1),
  
  Two_or_more = sum(Available_visits >= 2),
  
  All_7_visits = sum(Available_visits == 7)
  
), by = CKM_stage]

setorder(visit_summary21, CKM_stage)

print(visit_summary21)

# =====================================================
# Module 21-4: Follow-up availability figure
# =====================================================

stage_colors <- c(
  "0" = "#0000FF",
  "1" = "#FF8C00",
  "2" = "#00A000",
  "3" = "#FF0000"
)

p21A <- ggplot(
  followup21,
  aes(
    x = Year,
    y = FVC_pct,
    colour = CKM_stage,
    group = CKM_stage,
    shape = CKM_stage
  )
) +
  
  geom_line(linewidth = LW) +
  geom_point(size = MS) +
  
  scale_colour_manual(
    values = stage_colors,
    labels = paste("Stage", 0:3)
  ) +
  
  scale_shape_manual(
    values = c(16, 17, 15, 18),
    labels = paste("Stage", 0:3)
  ) +
  
  scale_x_continuous(
    breaks = seq(0, 12, 2)
  ) +
  
  scale_y_continuous(
    limits = c(0, 100)
  ) +
  
  labs(
    title = "Spirometry availability",
    x = "Follow-up time (years)",
    y = "Participants with FVC data (%)",
    colour = NULL,
    shape = NULL
  ) +
  
  theme_paper

# SMD plot
p21B <- ggplot(
  bias_results21,
  aes(
    x = Absolute_SMD,
    y = reorder(Variable, Absolute_SMD)
  )
) +
  
  geom_vline(
    xintercept = 0.1,
    linetype = "dashed",
    colour = "grey50", linewidth = LW
  ) +
  
  geom_point(
    size = MS,
    colour = "#0000FF"
  ) +
  
  labs(
    title = "Selection characteristics",
    x = "Absolute standardized mean difference",
    y = NULL
  ) +
  
  theme_paper + theme(legend.position = "none")

Figure21 <- (p21A | p21B) +
  paper_tags()

print(Figure21)

# PNG 1200 dpi
save_kidney_plot(
  Figure21, "Selection_and_Followup",
  width = 170, height = 130,
  out_dir = file.path(output_root, "CKM_Module21")
)

# =====================================================
# Module 21-5: Save all results
# =====================================================

write_paper_xlsx(
  list(
    Participant_selection = selection21,
    Included_vs_excluded = bias_results21,
    Followup_availability = followup21,
    Followup_wide = followup_wide21,
    Available_visits = visit_summary21
  ),
  file = file.path(output_root, "CKM_Module21/Selection_Followup_Results.xlsx"),
  overwrite = TRUE
)

# ============================================================
# Module 22: Final Figure - Kidney markers (A-F)
# ============================================================
# A-B: Module 15-2/15-3 adjusted FVC (binary albuminuria)
# C-F: Module 16-7 continuous UACR and eGFR associations
# Run this section after the six plot objects have been created.

final_fig_dir <- file.path(output_root, "Final_Figures")

Figure_Kidney_AB <- (p_baseline | p_trajectory) +
  plot_annotation(tag_levels = list(c("A", "B")))

Figure_Kidney_CD <- (p16A | p16B) +
  plot_annotation(tag_levels = list(c("C", "D")))

Figure_Kidney_EF <- (p16C | p16D) +
  plot_annotation(tag_levels = list(c("E", "F")))

# Compose the six original ggplot objects, not raster images.
# Keep the labels A-F and do not add a duplicate overall title.
Figure_Kidney <- (
  (p_baseline | p_trajectory) /
  (p16A | p16B) /
  (p16C | p16D)
) +
  plot_layout(heights = c(70, 65, 65)) +
  paper_tags()

print(Figure_Kidney)

# 170 mm full-width, 1200 dpi raster, embedded-font vector PDF.
# Uses the existing common export function; SVG is also saved for editing.
save_kidney_plot(
  Figure_Kidney, "Figure_Kidney_Final",
  width = 170, height = 200, out_dir = final_fig_dir
)

# Separate rows for editing or checking individual sections.
save_kidney_plot(
  Figure_Kidney_AB, "Figure_Kidney_AB",
  width = 170, height = 70, out_dir = final_fig_dir
)
save_kidney_plot(
  Figure_Kidney_CD, "Figure_Kidney_CD",
  width = 170, height = 65, out_dir = final_fig_dir
)
save_kidney_plot(
  Figure_Kidney_EF, "Figure_Kidney_EF",
  width = 170, height = 65, out_dir = final_fig_dir
)

# Check actual model-derived P-values in the Console.
print(base_contrast[, c("estimate", "p.value")])
print(slope_contrast[, c("estimate", "p.value")])
