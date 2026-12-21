# =============================================================================
# Fully adjusted lung-function trajectory and annual slope diagnostic plots
# Original 300 dpi analysis plots; final publication figures are separate.
# Run 03B_CKM_Lung_Trajectory_Full_Adjusted.R in the same R session first.
# These figures should remain private pending disclosure review.
# =============================================================================

library(ggplot2)

required_objects <- c("FEV1pp_pred_df", "FVCpp_pred_df", "RATIO_pred_df",
                      "Slope_all_full", "years_plot", "path")
if (!all(vapply(required_objects, exists, logical(1), inherits = TRUE))) {
  stop("Run 03B_CKM_Lung_Trajectory_Full_Adjusted.R in this R session first.")
}

# ============================================================
# 10. Plot settings
# ============================================================

stage_cols <- c(
  "Stage 0" = "#1F77B4",
  "Stage 1" = "#FF7F0E",
  "Stage 2" = "#2CA02C",
  "Stage 3" = "#D62728"
)

base_theme <- theme_classic(
  base_size = 14
) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 16
    ),
    axis.title = element_text(
      size = 14
    ),
    axis.text = element_text(
      size = 11
    ),
    legend.position = "bottom",
    legend.title = element_blank()
  )

# ============================================================
# 11. FEV1 % predicted trajectory plot
# ============================================================

FEV1pp_plot_full <- ggplot(
  FEV1pp_pred_df,
  aes(
    x = Year,
    y = emmean,
    color = CKM_stage_factor,
    fill = CKM_stage_factor,
    group = CKM_stage_factor
  )
) +
  geom_ribbon(
    aes(
      ymin = Lower,
      ymax = Upper
    ),
    alpha = 0.10,
    color = NA
  ) +
  geom_line(
    linewidth = 1.2
  ) +
  geom_point(
    size = 2.7
  ) +
  scale_color_manual(
    values = stage_cols
  ) +
  scale_fill_manual(
    values = stage_cols
  ) +
  scale_x_continuous(
    breaks = years_plot
  ) +
  labs(
    title = "FEV1 % Predicted Trajectory by Baseline CKM Stage",
    subtitle = "Adjusted for age, sex, and smoking",
    x = "Follow-up (years)",
    y = "Adjusted FEV1 (% predicted)"
  ) +
  base_theme

FEV1pp_plot_full

ggsave(
  filename = file.path(
    path,
    "Figure_FEV1_PercentPred_Trajectory_FULLADJ.png"
  ),
  plot = FEV1pp_plot_full,
  width = 8,
  height = 6,
  dpi = 300
)

# ============================================================
# 12. FVC % predicted trajectory plot
# ============================================================

FVCpp_plot_full <- ggplot(
  FVCpp_pred_df,
  aes(
    x = Year,
    y = emmean,
    color = CKM_stage_factor,
    fill = CKM_stage_factor,
    group = CKM_stage_factor
  )
) +
  geom_ribbon(
    aes(
      ymin = Lower,
      ymax = Upper
    ),
    alpha = 0.10,
    color = NA
  ) +
  geom_line(
    linewidth = 1.2
  ) +
  geom_point(
    size = 2.7
  ) +
  scale_color_manual(
    values = stage_cols
  ) +
  scale_fill_manual(
    values = stage_cols
  ) +
  scale_x_continuous(
    breaks = years_plot
  ) +
  labs(
    title = "FVC % Predicted Trajectory by Baseline CKM Stage",
    subtitle = "Adjusted for age, sex, and smoking",
    x = "Follow-up (years)",
    y = "Adjusted FVC (% predicted)"
  ) +
  base_theme

FVCpp_plot_full

ggsave(
  filename = file.path(
    path,
    "Figure_FVC_PercentPred_Trajectory_FULLADJ.png"
  ),
  plot = FVCpp_plot_full,
  width = 8,
  height = 6,
  dpi = 300
)

# ============================================================
# 13. FEV1/FVC trajectory plot
# ============================================================

RATIO_plot_full <- ggplot(
  RATIO_pred_df,
  aes(
    x = Year,
    y = emmean,
    color = CKM_stage_factor,
    fill = CKM_stage_factor,
    group = CKM_stage_factor
  )
) +
  geom_ribbon(
    aes(
      ymin = Lower,
      ymax = Upper
    ),
    alpha = 0.10,
    color = NA
  ) +
  geom_line(
    linewidth = 1.2
  ) +
  geom_point(
    size = 2.7
  ) +
  scale_color_manual(
    values = stage_cols
  ) +
  scale_fill_manual(
    values = stage_cols
  ) +
  scale_x_continuous(
    breaks = years_plot
  ) +
  labs(
    title = "FEV1/FVC Trajectory by Baseline CKM Stage",
    subtitle = "Adjusted for age, sex, and smoking",
    x = "Follow-up (years)",
    y = "Adjusted FEV1/FVC (%)"
  ) +
  base_theme

RATIO_plot_full

ggsave(
  filename = file.path(
    path,
    "Figure_FEV1_FVC_Trajectory_FULLADJ.png"
  ),
  plot = RATIO_plot_full,
  width = 8,
  height = 6,
  dpi = 300
)

# ============================================================
# 14. Annual slope plot
# ============================================================

Slope_figure_full <- ggplot(
  Slope_all_full,
  aes(
    x = Stage,
    y = Estimate,
    color = Stage
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_errorbar(
    aes(
      ymin = Lower,
      ymax = Upper
    ),
    width = 0.12,
    linewidth = 0.8
  ) +
  geom_point(
    size = 3.4
  ) +
  scale_color_manual(
    values = stage_cols
  ) +
  facet_wrap(
    ~ Outcome,
    nrow = 1,
    scales = "free_y",
    labeller = as_labeller(
      c(
        "FEV1" = "FEV1\n(% predicted/year)",
        "FVC" = "FVC\n(% predicted/year)",
        "FEV1/FVC" = "FEV1/FVC\n(%-point/year)"
      )
    )
  ) +
  labs(
    title = "Adjusted Annual Lung Function Change by Baseline CKM Stage",
    subtitle = "Adjusted for age, sex, and smoking",
    x = "Baseline CKM Stage",
    y = "Adjusted annual change"
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 16
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 11
    ),
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    legend.position = "none"
  )

Slope_figure_full

ggsave(
  filename = file.path(
    path,
    "Figure_Annual_Slope_FULLADJ.png"
  ),
  plot = Slope_figure_full,
  width = 11,
  height = 5,
  dpi = 300
)
