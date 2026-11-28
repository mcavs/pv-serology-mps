# ==============================================================================
# 02_run_mps_logistic_regression.R
# Model Path Selection (MPS) for Logistic Regression
# Collaborators: Mustafa Cavus & Nuno Sepulveda
# ==============================================================================

library(dplyr)
library(pROC)
library(readr)
library(ggplot2)
library(ggalluvial)
library(patchwork)
library(scales)

message("Loading clean Brazil cohort...")
data_combined <- readRDS("data_clean/data_combined.rds")
w_feats       <- readRDS("data_clean/w_features.rds")

df_brazil <- as.data.frame(data_combined %>%
  filter(cohort == "brazil") %>%
  select(all_of(c("target", w_feats))))
df_brazil$target <- as.numeric(as.character(df_brazil$target))
n <- nrow(df_brazil)

eval_lr_auc <- function(data, target_col, features) {
  formula_str <- paste(target_col, "~", paste(features, collapse = " + "))
  fit <- suppressWarnings(glm(as.formula(formula_str), data = data, family = binomial(link = "logit")))
  pred_prob <- suppressWarnings(predict(fit, newdata = data, type = "response"))
  y_num <- as.numeric(data[[target_col]])
  if (length(unique(y_num)) < 2) return(0.5)
  roc_o <- suppressMessages(pROC::roc(response = y_num, predictor = as.numeric(pred_prob), quiet = TRUE))
  as.numeric(pROC::auc(roc_o))
}

run_lr_mps <- function(data, target_col, candidate_feats, max_depth = 3, B = 25, Pstar = 0.50, max_branch = 3) {
  queue <- list(list(features = character(0), depth = 0))
  finished_paths <- list()
  
  while (length(queue) > 0) {
    node <- queue[[1]]
    queue <- queue[-1]
    cur_feats <- node$features
    cur_depth <- node$depth
    
    if (cur_depth == max_depth) {
      finished_paths[[length(finished_paths) + 1]] <- cur_feats
      next
    }
    rem_feats <- setdiff(candidate_feats, cur_feats)
    if (length(rem_feats) == 0) {
      finished_paths[[length(finished_paths) + 1]] <- cur_feats
      next
    }
    
    counts <- setNames(rep(0, length(rem_feats)), rem_feats)
    for (b in seq_len(B)) {
      samp_idx <- sample(n, floor(0.7 * n), replace = TRUE)
      boot_d <- data[samp_idx, , drop = FALSE]
      if (length(unique(boot_d[[target_col]])) < 2) next
      
      best_auc <- -Inf
      best_f <- NULL
      for (f in rem_feats) {
        test_f <- c(cur_feats, f)
        auc_v <- eval_lr_auc(boot_d, target_col, test_f)
        if (auc_v > best_auc) {
          best_auc <- auc_v
          best_f <- f
        }
      }
      if (!is.null(best_f)) counts[best_f] <- counts[best_f] + 1
    }
    
    freqs <- sort(counts / B, decreasing = TRUE)
    cum_freqs <- cumsum(freqs)
    idx_selected <- which(cum_freqs <= Pstar)
    if (length(idx_selected) < length(cum_freqs)) idx_selected <- c(idx_selected, length(idx_selected) + 1)
    selected_feats <- names(freqs)[idx_selected]
    if (length(selected_feats) > max_branch) selected_feats <- selected_feats[1:max_branch]
    
    for (sf in selected_feats) {
      queue[[length(queue) + 1]] <- list(features = c(cur_feats, sf), depth = cur_depth + 1)
    }
  }
  
  sorted_paths <- lapply(finished_paths, sort)
  keep_idx <- logical(length(sorted_paths))
  seen <- character(0)
  for (i in seq_along(sorted_paths)) {
    k_str <- paste(sorted_paths[[i]], collapse = "_")
    if (!(k_str %in% seen)) {
      seen <- c(seen, k_str)
      keep_idx[i] <- TRUE
    }
  }
  finished_paths[keep_idx]
}

set.seed(42)
lr_paths <- run_lr_mps(df_brazil, "target", w_feats, max_depth = 3, B = 25, Pstar = 0.50)

# 10-fold CV
set.seed(42)
folds <- sample(rep(1:10, length.out = n))
cv_results <- list()

for (i in seq_along(lr_paths)) {
  path_feats <- lr_paths[[i]]
  oof_preds <- numeric(n)
  
  for (f in 1:10) {
    tr <- df_brazil[folds != f, , drop = FALSE]
    te <- df_brazil[folds == f, , drop = FALSE]
    fit <- suppressWarnings(glm(as.formula(paste("target ~", paste(path_feats, collapse = " + "))),
                                data = tr, family = binomial(link = "logit")))
    oof_preds[folds == f] <- suppressWarnings(predict(fit, newdata = te, type = "response"))
  }
  
  roc_obj <- suppressMessages(pROC::roc(df_brazil$target, oof_preds, quiet = TRUE))
  auc_val <- as.numeric(pROC::auc(roc_obj))
  coords_best <- suppressWarnings(pROC::coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE))
  
  cv_results[[i]] <- data.frame(
    path_id = i, depth = length(path_feats),
    Step_1 = path_feats[1], Step_2 = path_feats[2], Step_3 = path_feats[3],
    features = paste(path_feats, collapse = " + "),
    auc = round(auc_val, 4),
    sensitivity = round(coords_best$sensitivity[1], 4),
    specificity = round(coords_best$specificity[1], 4),
    stringsAsFactors = FALSE
  )
}

cv_df <- do.call(rbind, cv_results)
cv_df <- cv_df[order(-cv_df$auc), ]
write_csv(cv_df, "output/csv/lr_cv_results.csv")

# Plotting
plot_df <- cv_df
plot_df$freq <- 1

build_panel <- function(fill_var, fill_name, low_col, high_col, panel_title) {
  vals <- plot_df[[fill_var]]
  v_min <- min(vals, na.rm = TRUE)
  v_max <- max(vals, na.rm = TRUE)
  breaks_seq <- if (abs(v_max - v_min) < 1e-4) v_min else seq(v_min, v_max, length.out = 5)
  labels_seq <- sprintf("%.3f", breaks_seq)
  
  ggplot(plot_df, aes(axis1 = Step_1, axis2 = Step_2, axis3 = Step_3, y = freq)) +
    geom_alluvium(aes(fill = .data[[fill_var]]), width = 1/6, color = "white", alpha = 0.90) +
    geom_stratum(width = 1/4, fill = "gray95", color = "gray40", linewidth = 0.6) +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3.3, fontface = "bold") +
    scale_x_discrete(limits = c("Step 1", "Step 2", "Step 3"), expand = c(0.12, 0.12)) +
    scale_fill_gradient(
      low = low_col, high = high_col, name = fill_name,
      limits = c(v_min, v_max), oob = scales::squish,
      breaks = breaks_seq, labels = labels_seq,
      guide = guide_colorbar(
        title.position = "top", title.hjust = 0.5,
        barwidth = unit(12, "cm"), barheight = unit(0.55, "cm"),
        ticks = TRUE, ticks.colour = "white", frame.colour = "gray40",
        label.theme = element_text(size = 9, face = "bold")
      )
    ) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid = element_blank(), axis.text.y = element_blank(), axis.ticks = element_blank(),
      axis.title.x = element_text(size = 11, face = "bold", margin = margin(t = 6)),
      plot.title = element_text(face = "bold", size = 13, hjust = 0),
      legend.position = "bottom", legend.title = element_text(size = 10, face = "plain"),
      legend.margin = margin(t = 8, b = 5), plot.margin = margin(t = 12, r = 15, b = 12, l = 15)
    ) +
    labs(x = "Selection Step", y = "Model Paths", title = panel_title)
}

p1 <- build_panel("auc", "10-fold CV AUC", "#9ecae1", "#08306b", "A  Performance Profile (AUC)")
p2 <- build_panel("sensitivity", "10-fold CV Sensitivity", "#fee8c8", "#b30000", "B  Sensitivity Profile")
p3 <- build_panel("specificity", "10-fold CV Specificity", "#e5f5f9", "#006d2c", "C  Specificity Profile")

combined <- (p1 / p2 / p3) +
  plot_annotation(
    title = "Logistic Regression Model Path Selection (MPS)",
    subtitle = paste0(nrow(plot_df), " Counterfactual 3-Antibody Models Evaluated on Brazil Cohort (condense = TRUE, P* = 0.50)"),
    theme = theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(t = 10, b = 5)),
      plot.subtitle = element_text(size = 12, hjust = 0.5, color = "gray30", margin = margin(b = 15))
    )
  )

output_lr_path <- "output/figures/brazil_lr_alluvial_plot.png"
ggsave(output_lr_path, plot = combined, width = 11, height = 18, dpi = 300)
message("Saved '", output_lr_path, "'")
write_csv(plot_df %>% select(Step_1, Step_2, Step_3, auc, sensitivity, specificity), "output/csv/brazil_lr_cv_results.csv")
message("Saved 'output/csv/brazil_lr_cv_results.csv'")
