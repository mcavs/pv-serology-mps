# ==============================================================================
# Update Tree Alluvial Plot: Clean Legend Titles (Remove Parenthetical Notes)
# ==============================================================================

library(ggplot2)
library(ggalluvial)
library(dplyr)
library(readr)
library(patchwork)

cv_tree_results <- if (file.exists("output/csv/brazil_tree_cv_results.csv")) {
  read_csv("output/csv/brazil_tree_cv_results.csv", show_col_types = FALSE)
} else {
  read_csv("output/csv/tree_cv_results.csv", show_col_types = FALSE)
}
plot_df <- cv_tree_results
plot_df$freq <- 1

build_panel <- function(df, fill_var, fill_name, low_col, high_col, breaks_seq, labels_seq, title_str) {
  limits_vec <- c(min(breaks_seq), max(breaks_seq))
  
  ggplot(df, aes(axis1 = Step_1, axis2 = Step_2, axis3 = Step_3, y = freq)) +
    geom_alluvium(aes(fill = .data[[fill_var]]), width = 1/6, color = "white", alpha = 0.85) +
    geom_stratum(width = 1/4, fill = "gray95", color = "gray40", linewidth = 0.6) +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3.3, fontface = "bold") +
    scale_x_discrete(limits = c("Step 1", "Step 2", "Step 3"), expand = c(0.12, 0.12)) +
    scale_fill_gradient(
      low = low_col, high = high_col,
      name = fill_name,
      limits = limits_vec,
      breaks = breaks_seq,
      labels = labels_seq,
      guide = guide_colorbar(
        title.position = "top", title.hjust = 0.5,
        barwidth = unit(12, "cm"), barheight = unit(0.55, "cm"),
        ticks = TRUE, ticks.colour = "white", frame.colour = "gray40",
        label.theme = element_text(size = 9.5, face = "bold")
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

# Explicit Min and Max
auc_min <- min(plot_df$auc)
auc_max <- max(plot_df$auc)
auc_breaks <- c(auc_min, 0.705, 0.730, 0.755, auc_max)
auc_labels <- sprintf("%.3f", auc_breaks)

sens_min <- min(plot_df$sensitivity)
sens_max <- max(plot_df$sensitivity)
sens_breaks <- c(sens_min, 0.630, 0.700, 0.770, sens_max)
sens_labels <- sprintf("%.3f", sens_breaks)

spec_min <- min(plot_df$specificity)
spec_max <- max(plot_df$specificity)
spec_breaks <- c(spec_min, 0.650, 0.715, 0.780, spec_max)
spec_labels <- sprintf("%.3f", spec_breaks)

# Clean legend titles (No parentheses)
p_auc <- build_panel(
  df = plot_df, fill_var = "auc", fill_name = "10-fold CV AUC",
  low_col = "#9ecae1", high_col = "#08306b",
  breaks_seq = auc_breaks, labels_seq = auc_labels,
  title_str = "A  Decision Tree Performance (AUC)"
)

p_sens <- build_panel(
  df = plot_df, fill_var = "sensitivity", fill_name = "10-fold CV Sensitivity",
  low_col = "#fee8c8", high_col = "#b30000",
  breaks_seq = sens_breaks, labels_seq = sens_labels,
  title_str = "B  Sensitivity Profile"
)

p_spec <- build_panel(
  df = plot_df, fill_var = "specificity", fill_name = "10-fold CV Specificity",
  low_col = "#e5f5f9", high_col = "#006d2c",
  breaks_seq = spec_breaks, labels_seq = spec_labels,
  title_str = "C  Specificity Profile"
)

combined_tree_plot <- (p_auc / p_sens / p_spec) +
  plot_annotation(
    title = "Decision Tree Model Path Selection (MPS) for Plasmodium vivax Exposure",
    subtitle = paste0(nrow(plot_df), " Counterfactual 3-Antibody Decision Trees Evaluated on Brazil Cohort (condense = TRUE, P* = 0.50)"),
    theme = theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(t = 10, b = 5)),
      plot.subtitle = element_text(size = 12, hjust = 0.5, color = "gray30", margin = margin(b = 15))
    )
  )

output_tree_path <- "output/figures/brazil_tree_alluvial_plot.png"
ggsave(output_tree_path, plot = combined_tree_plot, width = 11, height = 18, dpi = 300)
message("Updated Decision Tree Combined Alluvial plot saved to '", output_tree_path, "'")
write_csv(plot_df %>% select(Step_1, Step_2, Step_3, auc, sensitivity, specificity), "output/csv/brazil_tree_cv_results.csv")
message("Saved 'output/csv/brazil_tree_cv_results.csv'")
