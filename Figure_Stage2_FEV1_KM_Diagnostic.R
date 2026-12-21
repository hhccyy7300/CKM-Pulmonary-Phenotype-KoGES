# =============================================================================
# Diagnostic Kaplan-Meier plot by baseline FEV1 tertile within CKM stage 2.
# Run 04_CKM_Stage2_Lung_CVD.R in the same R session first.
# This is the original exploratory plot, not a final publication figure.
# =============================================================================

if (!exists("KM_FEV1") || !exists("stage2_cox")) {
  stop("Run 04_CKM_Stage2_Lung_CVD.R in this R session first.")
}

plot(
  KM_FEV1,
  lwd = 2,
  xlab = "Follow-up (years)",
  ylab = "CVD-free survival probability",
  main = "CVD-free Survival by Baseline FEV1 in CKM Stage 2",
  mark.time = FALSE,
  ylim = c(0.85, 1.00)
)

legend(
  "bottomleft",
  legend = levels(
    stage2_cox$FEV1_tertile
  ),
  lwd = 2,
  bty = "n"
)
