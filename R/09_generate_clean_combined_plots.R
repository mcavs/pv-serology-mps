# ==============================================================================
# Generate Clean, Non-redundant 3x3 Unified Plots for Brazil, Solomon, and Thailand
# Columns: Logistic Regression | Decision Tree | Random Forest
# Rows: AUC | Sensitivity | Specificity
# Features:
#   - No "Selection Step" on x-axis
#   - Model names ONLY at top of Column 1, 2, 3
#   - Performance metric name placed on y-axis of leftmost column (replacing "Paths")
#   - No y-axis title on middle/right columns
#   - Longer colorbar legends (barwidth = unit(9, "cm"))
#   - Pure numeric labels on legend (no parentheses)
# ==============================================================================

library(ggplot2)
library(ggalluvial)
library(dplyr)
library(readr)
library(patchwork)
library(scales)

# Helper function to build a single cell in the 3x3 grid
build_clean_cell <- function(df, fill_var, low_col, high_col, 
                             is_top_row = FALSE, model_name = "", 
                             is_left_col = FALSE, metric_label = "",
                             legend_title = "10-fold CV AUC") {
  vals <- df[[fill_var]]
  v_min <- min(vals, na.rm = TRUE)
  v_max <- max(vals, na.rm = TRUE)
  breaks_seq <- if (abs(v_max - v_min) < 1e-4) v_min else seq(v_min, v_max, length.out = 5)
  labels_seq <- sprintf("%.3f", breaks_seq)
  
  y_lab <- if (is_left_col) metric_label else NULL
  col_title <- if (is_top_row) model_name else NULL
  
  p <- ggplot(df, aes(axis1 = Step_1, axis2 = Step_2, axis3 = Step_3, y = freq)) +
    geom_alluvium(aes(fill = .data[[fill_var]]), width = 1/6, color = "white", alpha = 0.90) +
    geom_stratum(width = 1/4, fill = "gray95", color = "gray40", linewidth = 0.5) +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3.0, fontface = "bold") +
    scale_x_discrete(limits = c("Step 1", "Step 2", "Step 3"), expand = c(0.12, 0.12)) +
    scale_fill_gradient(
      low = low_col, high = high_col,
      name = legend_title,
      limits = c(v_min, v_max),
      oob = scales::squish,
      breaks = breaks_seq,
      labels = labels_seq,
      guide = guide_colorbar(
        title.position = "top", title.hjust = 0.5,
        barwidth = unit(8.5, "cm"), barheight = unit(0.45, "cm"),
        ticks = TRUE, ticks.colour = "white", frame.colour = "gray40",
        label.theme = element_text(size = 8.5, face = "bold")
      )
    ) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks = element_blank(),
      axis.title.x = element_blank(),
      axis.text.x = element_text(size = 9.5, face = "bold", color = "gray20"),
      axis.title.y = if (is_left_col) element_text(size = 13, face = "bold", margin = margin(r = 8)) else element_blank(),
      plot.title = if (is_top_row) element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 6)) else element_blank(),
      legend.position = "bottom",
      legend.title = element_text(size = 9.5, face = "plain"), # non-bold legend title
      legend.margin = margin(t = 4, b = 5),
      plot.margin = margin(t = 6, r = 8, b = 6, l = 8)
    ) +
    labs(x = NULL, y = y_lab, title = col_title)
  
  return(p)
}

# Function to generate unified 3x3 plot for any cohort
generate_cohort_grid <- function(cohort_key, cohort_display_name, out_filename) {
  message("Processing ", cohort_display_name, "...")
  
  lr_file   <- paste0("output/", cohort_key, "_lr_cv_results.csv")
  tree_file <- paste0("output/", cohort_key, "_tree_cv_results.csv")
  rf_file   <- paste0("output/", cohort_key, "_rf_cv_results.csv")
  
  df_lr   <- read_csv(lr_file, show_col_types = FALSE) %>% mutate(freq = 1)
  df_tree <- read_csv(tree_file, show_col_types = FALSE) %>% mutate(freq = 1)
  df_rf   <- read_csv(rf_file, show_col_types = FALSE) %>% mutate(freq = 1)
  
  # Row 1: AUC (Blues)
  r1_c1 <- build_clean_cell(df_lr, "auc", "#9ecae1", "#08306b", is_top_row = TRUE, model_name = "Logistic Regression", is_left_col = TRUE, metric_label = "AUC", legend_title = "10-fold CV AUC")
  r1_c2 <- build_clean_cell(df_tree, "auc", "#9ecae1", "#08306b", is_top_row = TRUE, model_name = "Decision Tree", is_left_col = FALSE, legend_title = "10-fold CV AUC")
  r1_c3 <- build_clean_cell(df_rf, "auc", "#9ecae1", "#08306b", is_top_row = TRUE, model_name = "Random Forest", is_left_col = FALSE, legend_title = "10-fold CV AUC")
  
  # Row 2: Sensitivity (Oranges/Reds)
  r2_c1 <- build_clean_cell(df_lr, "sensitivity", "#fee8c8", "#b30000", is_top_row = FALSE, is_left_col = TRUE, metric_label = "Sensitivity", legend_title = "10-fold CV Sensitivity")
  r2_c2 <- build_clean_cell(df_tree, "sensitivity", "#fee8c8", "#b30000", is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Sensitivity")
  r2_c3 <- build_clean_cell(df_rf, "sensitivity", "#fee8c8", "#b30000", is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Sensitivity")
  
  # Row 3: Specificity (Greens)
  r3_c1 <- build_clean_cell(df_lr, "specificity", "#e5f5f9", "#006d2c", is_top_row = FALSE, is_left_col = TRUE, metric_label = "Specificity", legend_title = "10-fold CV Specificity")
  r3_c2 <- build_clean_cell(df_tree, "specificity", "#e5f5f9", "#006d2c", is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Specificity")
  r3_c3 <- build_clean_cell(df_rf, "specificity", "#e5f5f9", "#006d2c", is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Specificity")
  
  combined_plot <- (
    (r1_c1 | r1_c2 | r1_c3) /
    (r2_c1 | r2_c2 | r2_c3) /
    (r3_c1 | r3_c2 | r3_c3)
  ) +
    plot_annotation(
      title = paste0(cohort_display_name, " Cohort: Model Path Selection (MPS) Comparison"),
      subtitle = "Columns: Model Paradigms | Rows: Cross-Validation Performance Profiles",
      theme = theme(
        plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(t = 10, b = 4)),
        plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray30", margin = margin(b = 12))
      )
    )
  
  ggsave(out_filename, plot = combined_plot, width = 19, height = 18, dpi = 300)
  message("Saved: ", out_filename)
}

# Generate clean combined plots for all 3 countries
generate_cohort_grid("brazil", "Brazil (Amazon)", "output/figures/brazil_combined_models_alluvial_plot.png")
generate_cohort_grid("solomon", "Solomon Islands", "output/figures/solomon_combined_models_alluvial_plot.png")
generate_cohort_grid("thailand", "Thailand", "output/figures/thailand_combined_models_alluvial_plot.png")
message("All clean combined plots generated successfully!")
