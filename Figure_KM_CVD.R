# =============================================================================
# Publication-ready Kaplan-Meier figure: incident CVD
# Run 02_CKM_CVD_Cox.R in the same R session before running this script.
# Requires its KM_fit, logrank_p, cox_analysis and path objects.
# Keep generated figures private until disclosure review.
# =============================================================================

library(survival)
library(survminer)
library(ggplot2)
library(patchwork)
library(ragg)
library(svglite)

if (!all(vapply(c("KM_fit", "logrank_p", "cox_analysis", "path"),
                exists, logical(1), inherits = TRUE))) {
  stop("Run 02_CKM_CVD_Cox.R in this R session first.")
}

stage_cols <- c(
  "#1F77B4",   # Stage 0
  "#FF7F0E",   # Stage 1
  "#2CA02C",   # Stage 2
  "#D62728"    # Stage 3
)

p_label <- if (logrank_p < 0.001) {
  '"Log-rank "*italic(P)*" < 0.001"'
} else {
  sprintf('"Log-rank "*italic(P)*" = %.3f"', logrank_p)
}

# Figure theme
km_theme <- theme_classic(base_size = 9, base_family = "serif") +
  theme(
    text = element_text(colour = "#1A1D21"),
    axis.line = element_line(linewidth = 0.4, colour = "#1A1D21"),
    axis.ticks = element_line(linewidth = 0.4, colour = "#1A1D21"),
    axis.text = element_text(colour = "#1A1D21"),
    axis.title = element_text(colour = "#1A1D21"),
    legend.key.width = grid::unit(6, "mm")
  )

# Kaplan-Meier plot
km_plot <- ggsurvplot(
  KM_fit,
  data = cox_analysis,
  
  palette = stage_cols,
  size = 0.562,
  conf.int = FALSE,
  censor = FALSE,
  
  xlim = c(0, 18),
  ylim = c(0.88, 1.00),
  break.time.by = 2,
  break.y.by = 0.02,
  
  xlab = "Follow-up (years)",
  ylab = "CVD-free survival probability",
  
  legend = "top",
  legend.title = "",
  legend.labs = paste("Stage", 0:3),
  
  risk.table = TRUE,
  risk.table.title = "Number at risk",
  risk.table.height = 0.27,
  risk.table.y.text = TRUE,
  risk.table.y.text.col = FALSE,
  risk.table.fontsize = 9 / ggplot2::.pt,
  
  ggtheme = km_theme,
  tables.theme = theme_cleantable(
    base_size = 9,
    base_family = "serif"
  ),
  font.family = "serif"
)

# Log-rank P-value
km_plot$plot <- km_plot$plot +
  annotate(
    "text",
    x = 0.3, y = 0.886,
    label = p_label,
    parse = TRUE,
    hjust = 0,
    family = "serif",
    size = 9 / ggplot2::.pt,
    colour = "#1A1D21"
  )

# Combine plot and risk table
km_final <- wrap_plots(
  km_plot$plot,
  km_plot$table + theme(legend.position = "none"),
  ncol = 1,
  heights = c(0.73, 0.27)
)

print(km_final)

# Save publication-ready figures
for (ext in c("png", "tiff", "pdf", "svg")) {
  ggsave(
    filename = file.path(
      path,
      paste0("Figure_KM_CKM_CVD_publication.", ext)
    ),
    plot = km_final,
    width = 180,
    height = 160,
    units = "mm",
    dpi = 1200,
    bg = "white"
  )
}
