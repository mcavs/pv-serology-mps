# ==============================================================================
# Fix RF Alluvial Plot Out-Of-Bounds (Grey50) Fill Bug
# Uses exact unrounded limits with oob = scales::squish
# ==============================================================================

library(ggplot2)
library(ggalluvial)
library(dplyr)
library(readr)
library(patchwork)
library(scales)

cv_rf_results <- if (file.exists("output/csv/brazil_rf_cv_results.csv")) {
  read_csv("output/csv/brazil_rf_cv_results.csv", show_col_types = FALSE)
} else {
  read_csv("output/csv/rf_cv_results.csv", show_col_types = FALSE)
}
plot_df <- cv_rf_results
plot_df$freq <- 1

build_panel <- function(df, fill_var, fill_name, low_col, high_col, title_str) {
  vals <- df[[fill_var]]
  v_min <- min(vals, na.rm = TRUE)
  v_max <- max(vals, na.rm = TRUE)
  
  # 5 clean breaks strictly between true min and true max
  breaks_seq <- if (abs(v_max - v_min) < 1e-4) v_min else seq(v_min, v_max, length.out = 5)
  labels_seq <- sprintf("%.3f", breaks_seq)
  
  ggplot(df, aes(axis1 = Step_1, axis2 = Step_2, axis3 = Step_3, y = freq)) +
    geom_alluvium(aes(fill = .data[[fill_var]]), width = 1/6, color = "white", alpha = 0.90) +
    geom_stratum(width = 1/4, fill = "gray95", color = "gray40", linewidth = 0.6) +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3.3, fontface = "bold") +
    scale_x_discrete(limits = c("Step 1", "Step 2", "Step 3"), expand = c(0.12, 0.12)) +
    scale_fill_gradient(
      low = low_col, high = high_col,
      name = fill_name,
      limits = c(v_min, v_max),
      oob = scales::squish,      # Prevents any value from being converted to NA / grey50!
      breaks = breaks_seq,
      labels = labels_seq,
      guide = guide_colorbar(
        title.position = "top", title.hjust = 0.5,
        barwidth = unit(12, "cm"), barheight = unit(0.55, "cm"),
        ticks = TRUE, ticks.colour = "white", frame.colour = "gray40",
        label.theme = element_text(size = 9, face = "bold")
      )
    ) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks = element_blank(),
      axis.title.x = element_text(size = 11, face = "bold", margin = margin(t = 6)),
      plot.title = element_text(face = "bold", size = 13, hjust = 0),
      legend.position = "bottom",
      legend.title = element_text(size = 10, face = "plain"),
      legend.margin = margin(t = 8, b = 5),
      plot.margin = margin(t = 12, r = 15, b = 12, l = 15)
    ) +
    labs(x = "Selection Step", y = "Model Paths", title = title_str)
}

p_auc <- build_panel(
  df = plot_df, fill_var = "auc", fill_name = "10-fold CV AUC",
  low_col = "#9ecae1", high_col = "#08306b",
  title_str = "A  Random Forest Performance (AUC)"
)

p_sens <- build_panel(
  df = plot_df, fill_var = "sensitivity", fill_name = "10-fold CV Sensitivity",
  low_col = "#fee8c8", high_col = "#b30000",
  title_str = "B  Sensitivity Profile"
)

p_spec <- build_panel(
  df = plot_df, fill_var = "specificity", fill_name = "10-fold CV Specificity",
  low_col = "#e5f5f9", high_col = "#006d2c",
  title_str = "C  Specificity Profile"
)

combined_rf_plot <- (p_auc / p_sens / p_spec) +
  plot_annotation(
    title = "Random Forest Model Path Selection (MPS) for Plasmodium vivax Exposure",
    subtitle = paste0(nrow(plot_df), " Counterfactual 3-Antibody Ensembles Evaluated on Brazil Cohort (condense = TRUE, P* = 0.50)"),
    theme = theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(t = 10, b = 5)),
      plot.subtitle = element_text(size = 12, hjust = 0.5, color = "gray30", margin = margin(b = 15))
    )
  )

output_rf_path <- "output/figures/brazil_rf_alluvial_plot.png"
ggsave(output_rf_path, plot = combined_rf_plot, width = 11, height = 18, dpi = 300)
message("Fixed Random Forest Combined Alluvial plot successfully saved to '", output_rf_path, "'")
write_csv(plot_df %>% select(Step_1, Step_2, Step_3, auc, sensitivity, specificity), "output/csv/brazil_rf_cv_results.csv")
message("Saved 'output/csv/brazil_rf_cv_results.csv'")
