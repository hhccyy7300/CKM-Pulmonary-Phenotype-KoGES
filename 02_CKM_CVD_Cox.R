# =============================================================================
# 02. Incident cardiovascular disease (CVD) analysis
# Baseline CKM stages 0-3 and incident CVD in KoGES
#
# Requires the restricted RDS produced by the private CKM staging workflow.
# Set CKM_STAGED_RDS to its authorized local path before execution.
# CKM_OUTPUT_DIR is optional; by default, outputs are written next to the
# restricted RDS, in a dedicated directory. Keep all outputs private until
# disclosure review. Do not commit participant-level data or generated results.
# =============================================================================

library(data.table)
library(survival)
library(openxlsx)

staged_file <- Sys.getenv("CKM_STAGED_RDS", unset = "")
if (!nzchar(staged_file) || !file.exists(staged_file)) {
  stop("Set CKM_STAGED_RDS to the authorized RDS produced by the private CKM staging workflow.")
}

dat <- readRDS(staged_file)
path <- Sys.getenv("CKM_OUTPUT_DIR", unset = "")
if (!nzchar(path)) {
  path <- file.path(dirname(staged_file), "CKM_outputs")
}
dir.create(path, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(path)) stop("Unable to create CKM_OUTPUT_DIR.")

table(dat$CKM_stage_final)

# ============================================================
# 1. AS02-AS10 CVD variables
# ============================================================

cvd_vars <- list(
  
  AS02 = c(
    "AS02_PDFMI",
    "AS02_PDFCD",
    "AS02_PDFCH",
    "AS02_PDFCV"
  ),
  
  AS03 = c(
    "AS03_PDFMI",
    "AS03_PDFCD",
    "AS03_PDFCH",
    "AS03_PDFCV"
  ),
  
  AS04 = c(
    "AS04_MI",
    "AS04_CAD",
    "AS04_CHF",
    "AS04_CEVA"
  ),
  
  AS05 = c(
    "AS05_MI",
    "AS05_CAD",
    "AS05_CHF",
    "AS05_CEVA"
  ),
  
  AS06 = c(
    "AS06_MI",
    "AS06_CAD",
    "AS06_CHF",
    "AS06_CEVA"
  ),
  
  AS07 = c(
    "AS07_MI",
    "AS07_CAD",
    "AS07_CHF",
    "AS07_CEVA"
  ),
  
  AS08 = c(
    "AS08_MI",
    "AS08_CAD",
    "AS08_CHF",
    "AS08_CEVA"
  ),
  
  AS09 = c(
    "AS09_MI",
    "AS09_CAD",
    "AS09_CHF",
    "AS09_CEVA"
  ),
  
  AS10 = c(
    "AS10_MI",
    "AS10_CAD",
    "AS10_CHF",
    "AS10_CEVA"
  )
)


# ============================================================
# 2. Wave-specific composite CVD
# 1=yes / 0=no / NA=no information
# ============================================================

for (i in seq_along(cvd_vars)) {
  
  wave <- names(cvd_vars)[i]
  
  v <- intersect(
    cvd_vars[[i]],
    names(dat)
  )
  
  if (length(v) > 0) {
    
    x <- as.data.frame(
      dat[, ..v]
    )
    
    any_info <-
      rowSums(!is.na(x)) > 0
    
    any_CVD <-
      rowSums(
        x == 2,
        na.rm = TRUE
      ) > 0
    
    dat[[paste0(wave, "_CVD")]] <-
      ifelse(
        any_info,
        ifelse(any_CVD, 1, 0),
        NA
      )
  }
}


# ============================================================
# 3. Stage 0-3 only
# ============================================================

cox_dat <- dat[
  CKM_stage_final %in% 0:3
]

table(cox_dat$CKM_stage_final)


# ============================================================
# 4. CVD matrix
# ============================================================

CVD_cols <- c(
  "AS02_CVD",
  "AS03_CVD",
  "AS04_CVD",
  "AS05_CVD",
  "AS06_CVD",
  "AS07_CVD",
  "AS08_CVD",
  "AS09_CVD",
  "AS10_CVD"
)

wave_years <- c(
  2, 4, 6, 8, 10, 12, 14, 16, 18
)

CVD_matrix <- as.matrix(
  cox_dat[, ..CVD_cols]
)


# ============================================================
# 5. Incident CVD
# ============================================================

event_mat <- CVD_matrix == 1
event_mat[is.na(event_mat)] <- FALSE

any_event <-
  rowSums(event_mat) > 0

cox_dat$incident_CVD <-
  as.integer(any_event)


# ============================================================
# 6. First CVD event year
# FAST VERSION - no slow for-loop
# ============================================================

first_event_pos <- max.col(
  event_mat,
  ties.method = "first"
)

cox_dat$event_year <- NA_real_

cox_dat$event_year[any_event] <-
  wave_years[
    first_event_pos[any_event]
  ]


# ============================================================
# 7. Last observed follow-up year
# ============================================================

obs_mat <- !is.na(CVD_matrix)

any_observed <-
  rowSums(obs_mat) > 0

reverse_pos <- max.col(
  obs_mat[
    ,
    ncol(obs_mat):1,
    drop = FALSE
  ],
  ties.method = "first"
)

last_obs_pos <-
  ncol(obs_mat) -
  reverse_pos + 1

cox_dat$last_followup_year <- NA_real_

cox_dat$last_followup_year[
  any_observed
] <-
  wave_years[
    last_obs_pos[
      any_observed
    ]
  ]


# ============================================================
# 8. Follow-up
# ============================================================

cox_dat$followup_years <- ifelse(
  cox_dat$incident_CVD == 1,
  cox_dat$event_year,
  cox_dat$last_followup_year
)


# Validation
table(cox_dat$incident_CVD)

sum(
  cox_dat$incident_CVD == 1 &
    !is.na(cox_dat$followup_years)
)

# Compare the event count with the approved analysis results.


# ============================================================
# 9. Cox analysis dataset
# ============================================================

cox_analysis <- cox_dat[
  !is.na(followup_years) &
    followup_years > 0
]

cox_analysis$CKM_stage_factor <- factor(
  cox_analysis$CKM_stage_final,
  levels = c(0, 1, 2, 3)
)

table(
  cox_analysis$CKM_stage_factor,
  cox_analysis$incident_CVD
)


# ============================================================
# 10. MODEL 1 - CRUDE
# ============================================================

cox_m1 <- coxph(
  Surv(
    followup_years,
    incident_CVD
  ) ~
    CKM_stage_factor,
  data = cox_analysis
)

summary(cox_m1)


# ============================================================
# 11. MODEL 2 - AGE + SEX ADJUSTED
# ============================================================

cox_m2 <- coxph(
  Surv(
    followup_years,
    incident_CVD
  ) ~
    CKM_stage_factor +
    AS01_AGE +
    factor(AS01_SEX),
  data = cox_analysis
)

summary(cox_m2)


# ============================================================
# 12. TREND - CRUDE
# ============================================================

cox_trend_m1 <- coxph(
  Surv(
    followup_years,
    incident_CVD
  ) ~
    CKM_stage_final,
  data = cox_analysis
)

summary(cox_trend_m1)


# ============================================================
# 13. TREND - AGE + SEX
# ============================================================

cox_trend_m2 <- coxph(
  Surv(
    followup_years,
    incident_CVD
  ) ~
    CKM_stage_final +
    AS01_AGE +
    factor(AS01_SEX),
  data = cox_analysis
)

summary(cox_trend_m2)


# ============================================================
# 14. Event summary by CKM stage
# ============================================================

CVD_stage_summary <- data.frame(
  Stage = 0:3,
  N = NA_integer_,
  Event = NA_integer_,
  Event_percent = NA_real_
)

for (s in 0:3) {
  
  idx <-
    cox_analysis$CKM_stage_final == s
  
  CVD_stage_summary$N[s + 1] <-
    sum(idx)
  
  CVD_stage_summary$Event[s + 1] <-
    sum(
      cox_analysis$incident_CVD[idx] == 1
    )
  
  CVD_stage_summary$Event_percent[s + 1] <-
    round(
      CVD_stage_summary$Event[s + 1] /
        CVD_stage_summary$N[s + 1] *
        100,
      1
    )
}

CVD_stage_summary


# ============================================================
# 15. HR TABLE FUNCTION
# ============================================================

m1 <- summary(cox_m1)
m2 <- summary(cox_m2)

Cox_crude <- data.frame(
  Stage = c(
    "Stage 1 vs 0",
    "Stage 2 vs 0",
    "Stage 3 vs 0"
  ),
  
  HR = round(
    m1$conf.int[
      1:3,
      "exp(coef)"
    ],
    3
  ),
  
  Lower95 = round(
    m1$conf.int[
      1:3,
      "lower .95"
    ],
    3
  ),
  
  Upper95 = round(
    m1$conf.int[
      1:3,
      "upper .95"
    ],
    3
  ),
  
  P = signif(
    m1$coefficients[
      1:3,
      "Pr(>|z|)"
    ],
    3
  )
)


Cox_age_sex <- data.frame(
  Stage = c(
    "Stage 1 vs 0",
    "Stage 2 vs 0",
    "Stage 3 vs 0"
  ),
  
  HR = round(
    m2$conf.int[
      1:3,
      "exp(coef)"
    ],
    3
  ),
  
  Lower95 = round(
    m2$conf.int[
      1:3,
      "lower .95"
    ],
    3
  ),
  
  Upper95 = round(
    m2$conf.int[
      1:3,
      "upper .95"
    ],
    3
  ),
  
  P = signif(
    m2$coefficients[
      1:3,
      "Pr(>|z|)"
    ],
    3
  )
)


# Trend table
t1 <- summary(cox_trend_m1)
t2 <- summary(cox_trend_m2)

Cox_trend <- data.frame(
  Model = c(
    "Crude",
    "Age + Sex adjusted"
  ),
  
  HR_per_stage = c(
    t1$conf.int[1, "exp(coef)"],
    t2$conf.int[
      "CKM_stage_final",
      "exp(coef)"
    ]
  ),
  
  Lower95 = c(
    t1$conf.int[1, "lower .95"],
    t2$conf.int[
      "CKM_stage_final",
      "lower .95"
    ]
  ),
  
  Upper95 = c(
    t1$conf.int[1, "upper .95"],
    t2$conf.int[
      "CKM_stage_final",
      "upper .95"
    ]
  ),
  
  P = c(
    t1$coefficients[1, "Pr(>|z|)"],
    t2$coefficients[
      "CKM_stage_final",
      "Pr(>|z|)"
    ]
  )
)

Cox_trend[, 2:4] <-
  round(
    Cox_trend[, 2:4],
    3
  )

Cox_trend$P <-
  signif(
    Cox_trend$P,
    3
  )


# ============================================================
# 16. Excel
# ============================================================

openxlsx::write.xlsx(
  list(
    "Stage_event" =
      CVD_stage_summary,
    
    "Cox_crude" =
      Cox_crude,
    
    "Cox_age_sex" =
      Cox_age_sex,
    
    "Trend" =
      Cox_trend
  ),
  
  file = file.path(
    path,
    "CKM_CVD_Cox_FINAL.xlsx"
  ),
  
  overwrite = TRUE
)


# ============================================================
# 17. Kaplan-Meier estimation and log-rank test
# ============================================================

# Kaplan-Meier estimation
KM_fit <- survfit(
  Surv(followup_years, incident_CVD) ~ CKM_stage_factor,
  data = cox_analysis
)

# Log-rank test
logrank <- survdiff(
  Surv(followup_years, incident_CVD) ~ CKM_stage_factor,
  data = cox_analysis
)

logrank_p <- pchisq(
  logrank$chisq,
  df = length(logrank$n) - 1,
  lower.tail = FALSE
)

# ============================================================
# CHECK 1. Follow-up duration by stage
# ============================================================

aggregate(
  followup_years ~ CKM_stage_final,
  data = cox_analysis,
  FUN = function(x) c(
    N = length(x),
    Mean = mean(x),
    Median = median(x),
    Min = min(x),
    Max = max(x)
  )
)

# ============================================================
# CHECK 2. Stage 3 classification criteria
# ============================================================

stage3_dat <- dat[
  CKM_stage_final == 3
]

Stage3_reason <- data.frame(
  Item = c(
    "Total Stage 3",
    "Very-high-risk CKD",
    "PREVENT >=20%",
    "Both CKD + PREVENT"
  ),
  
  N = c(
    nrow(stage3_dat),
    
    sum(
      stage3_dat$CKM_CKD_stage3,
      na.rm = TRUE
    ),
    
    sum(
      stage3_dat$CKM_PREVENT_stage3,
      na.rm = TRUE
    ),
    
    sum(
      stage3_dat$CKM_CKD_stage3 &
        stage3_dat$CKM_PREVENT_stage3,
      na.rm = TRUE
    )
  )
)

Stage3_reason

# ============================================================
# Follow-up and event rates by stage
# ============================================================

Stage_followup_check <- aggregate(
  cbind(
    followup_years,
    incident_CVD
  ) ~ CKM_stage_final,
  data = cox_analysis,
  FUN = mean
)

names(Stage_followup_check) <- c(
  "CKM_stage",
  "Mean_followup_years",
  "Event_rate"
)

Stage_followup_check$Event_percent <-
  round(Stage_followup_check$Event_rate * 100, 1)

Stage_followup_check


# Median follow-up by stage
aggregate(
  followup_years ~ CKM_stage_final,
  data = cox_analysis,
  FUN = median
)


# CVD events by Stage 3 classification criteria
table(
  PREVENT_20 =
    cox_analysis$CKM_PREVENT_stage3[
      cox_analysis$CKM_stage_final == 3
    ],
  Incident_CVD =
    cox_analysis$incident_CVD[
      cox_analysis$CKM_stage_final == 3
    ]
)

table(
  Very_high_CKD =
    cox_analysis$CKM_CKD_stage3[
      cox_analysis$CKM_stage_final == 3
    ],
  Incident_CVD =
    cox_analysis$incident_CVD[
      cox_analysis$CKM_stage_final == 3
    ]
)
