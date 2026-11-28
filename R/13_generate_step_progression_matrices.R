# ==============================================================================
# 13_generate_step_progression_matrices.R
# Generates 3x3 Step-Progression Matrices:
#   For each (Cohort x Model) combination:
#     Columns: Step 3 | Step 4 | Step 5
#     Rows:    AUC    | Sensitivity | Specificity
#
# Design Rules:
#   - Column titles (Step 3, Step 4, Step 5) ONLY at top row
#   - Row titles (AUC, Sensitivity, Specificity) ONLY at leftmost column y-axis
#   - No "Selection Step" on x-axis
#   - Step labels: "Step 1" .. "Step K"
#   - Colorbar legends: elongated, plain non-bold title, pure numeric breaks
# ==============================================================================

library(ggplot2)
library(ggalluvial)
library(dplyr)
library(readr)
library(patchwork)
library(scales)

# Helper function to generate an alluvial cell for variable depth K (3, 4, or 5)
build_progression_cell <- function(df, fill_var, low_col, high_col, depth_k,
                                   is_top_row = FALSE, col_title = "",
                                   is_left_col = FALSE, metric_label = "",
                                   legend_title = "10-fold CV AUC") {
  vals <- df[[fill_var]]
  v_min <- min(vals, na.rm = TRUE)
  v_max <- max(vals, na.rm = TRUE)
  breaks_seq <- if (abs(v_max - v_min) < 1e-4) v_min else seq(v_min, v_max, length.out = 5)
  labels_seq <- sprintf("%.3f", breaks_seq)
  
  y_lab <- if (is_left_col) metric_label else NULL
  top_title <- if (is_top_row) col_title else NULL
  
  step_cols <- paste0("Step_", 1:depth_k)
  step_labels <- paste("Step", 1:depth_k)
  
  aes_args <- list(y = quote(freq))
  for (k in 1:depth_k) {
    aes_args[[paste0("axis", k)]] <- as.name(step_cols[k])
  }
  
  p <- ggplot(df, do.call(aes, aes_args)) +
    geom_alluvium(aes(fill = .data[[fill_var]]), width = 1/(depth_k * 2), color = "white", alpha = 0.90) +
    geom_stratum(width = 1/(depth_k + 1), fill = "gray95", color = "gray40", linewidth = 0.5) +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = if (depth_k >= 5) 2.6 else 2.9, fontface = "bold") +
    scale_x_discrete(limits = step_labels, expand = c(0.10, 0.10)) +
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
      legend.title = element_text(size = 9.5, face = "plain"),
      legend.margin = margin(t = 4, b = 5),
      plot.margin = margin(t = 6, r = 8, b = 6, l = 8)
    ) +
    labs(x = NULL, y = y_lab, title = top_title)
  
  return(p)
}

# Generate 3x3 step progression matrix for a single cohort & model
generate_step_progression_grid <- function(cohort_key, cohort_name, model_key, model_display_name) {
  message(sprintf("Generating Step Progression Matrix: %s - %s...", cohort_name, model_display_name))
  
  # File paths for Step 3, 4, 5
  f_s3 <- sprintf("output/csv/%s_%s_cv_results.csv", cohort_key, model_key)
  f_s4 <- sprintf("output/csv/%s_step4_%s_cv_results.csv", cohort_key, model_key)
  f_s5 <- sprintf("output/csv/%s_step5_%s_cv_results.csv", cohort_key, model_key)
  
  df_s3 <- read_csv(f_s3, show_col_types = FALSE) %>% mutate(freq = 1)
  df_s4 <- read_csv(f_s4, show_col_types = FALSE) %>% mutate(freq = 1)
  df_s5 <- read_csv(f_s5, show_col_types = FALSE) %>% mutate(freq = 1)
  
  # Row 1: AUC (Blues)
  r1_c1 <- build_progression_cell(df_s3, "auc", "#9ecae1", "#08306b", 3, is_top_row = TRUE, col_title = "3 Antibodies", is_left_col = TRUE, metric_label = "AUC", legend_title = "10-fold CV AUC")
  r1_c2 <- build_progression_cell(df_s4, "auc", "#9ecae1", "#08306b", 4, is_top_row = TRUE, col_title = "4 Antibodies", is_left_col = FALSE, legend_title = "10-fold CV AUC")
  r1_c3 <- build_progression_cell(df_s5, "auc", "#9ecae1", "#08306b", 5, is_top_row = TRUE, col_title = "5 Antibodies", is_left_col = FALSE, legend_title = "10-fold CV AUC")
  
  # Row 2: Sensitivity (Oranges/Reds)
  r2_c1 <- build_progression_cell(df_s3, "sensitivity", "#fee8c8", "#b30000", 3, is_top_row = FALSE, is_left_col = TRUE, metric_label = "Sensitivity", legend_title = "10-fold CV Sensitivity")
  r2_c2 <- build_progression_cell(df_s4, "sensitivity", "#fee8c8", "#b30000", 4, is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Sensitivity")
  r2_c3 <- build_progression_cell(df_s5, "sensitivity", "#fee8c8", "#b30000", 5, is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Sensitivity")
  
  # Row 3: Specificity (Greens)
  r3_c1 <- build_progression_cell(df_s3, "specificity", "#e5f5f9", "#006d2c", 3, is_top_row = FALSE, is_left_col = TRUE, metric_label = "Specificity", legend_title = "10-fold CV Specificity")
  r3_c2 <- build_progression_cell(df_s4, "specificity", "#e5f5f9", "#006d2c", 4, is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Specificity")
  r3_c3 <- build_progression_cell(df_s5, "specificity", "#e5f5f9", "#006d2c", 5, is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Specificity")
  
  combined_plot <- (
    (r1_c1 | r1_c2 | r1_c3) /
    (r2_c1 | r2_c2 | r2_c3) /
    (r3_c1 | r3_c2 | r3_c3)
  ) +
    plot_annotation(
      title = sprintf("%s Cohort: %s (Step 3 vs Step 4 vs Step 5 Progression)", cohort_name, model_display_name),
      subtitle = "Columns: Model Depths (Step 3, 4, 5) | Rows: 10-fold Cross-Validation Performance Profiles",
      theme = theme(
        plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(t = 10, b = 4)),
        plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray30", margin = margin(b = 12))
      )
    )
  
  out_fig <- sprintf("output/figures/%s_%s_step_progression_alluvial_plot.png", cohort_key, model_key)
  ggsave(out_fig, plot = combined_plot, width = 19, height = 18, dpi = 300)
  message("Saved: ", out_fig)
}

# Iterate over all cohorts and models
cohort_list <- list(
  brazil   = "Brazil (Amazon)",
  solomon  = "Solomon Islands",
  thailand = "Thailand"
)

model_list <- list(
  lr   = "Logistic Regression",
  tree = "Decision Tree",
  rf   = "Random Forest"
)

for (ck in names(cohort_list)) {
  for (mk in names(model_list)) {
    generate_step_progression_grid(ck, cohort_list[[ck]], mk, model_list[[mk]])
  }
}

message("All Step Progression 3x3 Matrices successfully generated!")
