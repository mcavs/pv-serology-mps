# ==============================================================================
# 12_run_pooled_global_mps_step4.R
# Global Pooled Cohort Analysis (All 3 Countries Combined, N = 2490)
# Discovers Universal Counterfactual Step 4 Models across:
#   1) Logistic Regression
#   2) Decision Tree
#   3) Random Forest
# Evaluates with 10-fold Stratified CV & generates 3x3 Unified Matrix Plot
# ==============================================================================

library(rpart)
library(randomForest)
library(dplyr)
library(pROC)
library(readr)
library(ggplot2)
library(ggalluvial)
library(patchwork)
library(scales)

data_combined <- readRDS("data_clean/data_combined.rds")
w_feats       <- readRDS("data_clean/w_features.rds")

# Pool all 3 active study cohorts (Brazil, Solomon, Thailand)
df_pooled <- as.data.frame(data_combined %>%
  filter(cohort %in% c("brazil", "solomon", "thailand")) %>%
  select(all_of(c("target", w_feats)))) %>%
  na.omit() %>%
  mutate(target = as.factor(target))

n_pool <- nrow(df_pooled)
message(sprintf("Global Pooled Cohort Ready: N = %d (Target=1: %d, Target=0: %d)",
                n_pool, sum(df_pooled$target == "1"), sum(df_pooled$target == "0")))

# Flexible MPS for Pooled Data (max_depth = 4)
run_mps_pooled <- function(data, target_col, candidate_feats, model_type = "glm",
                           max_depth = 4, B = 15, Pstar = 0.50, max_branch = 2) {
  n_sub <- nrow(data)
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
      samp_idx <- sample(n_sub, floor(0.75 * n_sub), replace = TRUE)
      boot_d <- data[samp_idx, , drop = FALSE]
      if (length(unique(boot_d[[target_col]])) < 2) next
      
      best_auc <- -Inf
      best_f <- NULL
      for (f in rem_feats) {
        test_f <- c(cur_feats, f)
        form_str <- paste(target_col, "~", paste(test_f, collapse = " + "))
        
        auc_v <- if (model_type == "glm") {
          fit <- suppressWarnings(glm(as.formula(form_str), data = boot_d, family = binomial))
          pred <- suppressWarnings(predict(fit, newdata = boot_d, type = "response"))
          roc_o <- suppressMessages(pROC::roc(boot_d[[target_col]], pred, quiet = TRUE))
          as.numeric(pROC::auc(roc_o))
        } else if (model_type == "tree") {
          fit <- suppressWarnings(rpart::rpart(as.formula(form_str), data = boot_d, method = "class", control = rpart.control(cp = 0.01, minsplit = 15)))
          p_prob <- suppressWarnings(predict(fit, newdata = boot_d, type = "prob"))
          prob_pos <- if (is.matrix(p_prob) && "1" %in% colnames(p_prob)) p_prob[, "1"] else p_prob[, 2]
          roc_o <- suppressMessages(pROC::roc(as.numeric(as.character(boot_d[[target_col]])), as.numeric(prob_pos), quiet = TRUE))
          as.numeric(pROC::auc(roc_o))
        } else {
          tbl <- table(boot_d[[target_col]])
          min_n <- min(tbl)
          fit <- suppressWarnings(randomForest::randomForest(
            as.formula(form_str), data = boot_d, ntree = 40, nodesize = 8,
            strata = boot_d[[target_col]], sampsize = c(min_n, min_n)
          ))
          oob_v <- fit$votes
          prob_pos <- if (!is.null(oob_v) && "1" %in% colnames(oob_v)) oob_v[, "1"] else predict(fit, newdata = boot_d, type = "prob")[, "1"]
          v_idx <- !is.na(prob_pos)
          if (sum(v_idx) < 30) 0.5 else as.numeric(pROC::auc(suppressMessages(pROC::roc(as.numeric(as.character(boot_d[[target_col]][v_idx])), as.numeric(prob_pos[v_idx]), quiet = TRUE))))
        }
        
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

# 10-fold CV Evaluator
eval_cv_pooled <- function(data, target_col, paths, model_type = "glm") {
  n_sub <- nrow(data)
  set.seed(42)
  folds <- sample(rep(1:10, length.out = n_sub))
  results <- list()
  
  for (i in seq_along(paths)) {
    path_feats <- paths[[i]]
    oof_preds <- numeric(n_sub)
    
    for (f in 1:10) {
      tr <- data[folds != f, , drop = FALSE]
      te <- data[folds == f, , drop = FALSE]
      form_str <- paste(target_col, "~", paste(path_feats, collapse = " + "))
      
      if (model_type == "glm") {
        fit <- suppressWarnings(glm(as.formula(form_str), data = tr, family = binomial))
        oof_preds[folds == f] <- suppressWarnings(predict(fit, newdata = te, type = "response"))
      } else if (model_type == "tree") {
        fit <- suppressWarnings(rpart::rpart(as.formula(form_str), data = tr, method = "class", control = rpart.control(cp = 0.005, minsplit = 10)))
        p_prob <- suppressWarnings(predict(fit, newdata = te, type = "prob"))
        oof_preds[folds == f] <- if (is.matrix(p_prob) && "1" %in% colnames(p_prob)) p_prob[, "1"] else p_prob[, 2]
      } else {
        tbl <- table(tr[[target_col]])
        min_n <- min(tbl)
        fit <- suppressWarnings(randomForest::randomForest(
          as.formula(form_str), data = tr, ntree = 100, nodesize = 5,
          strata = tr[[target_col]], sampsize = c(min_n, min_n)
        ))
        p_prob <- suppressWarnings(predict(fit, newdata = te, type = "prob"))
        oof_preds[folds == f] <- if (is.matrix(p_prob) && "1" %in% colnames(p_prob)) p_prob[, "1"] else p_prob[, 2]
      }
    }
    
    y_true <- as.numeric(as.character(data[[target_col]]))
    roc_o <- suppressMessages(pROC::roc(y_true, oof_preds, quiet = TRUE))
    auc_v <- as.numeric(pROC::auc(roc_o))
    coords_b <- suppressWarnings(pROC::coords(roc_o, "best", ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE))
    
    row_data <- data.frame(
      path_id = i, depth = length(path_feats),
      Step_1 = path_feats[1], Step_2 = path_feats[2], Step_3 = path_feats[3], Step_4 = path_feats[4],
      features = paste(path_feats, collapse = " + "),
      auc = round(auc_v, 4),
      sensitivity = round(coords_b$sensitivity[1], 4),
      specificity = round(coords_b$specificity[1], 4),
      stringsAsFactors = FALSE
    )
    results[[i]] <- row_data
  }
  res_df <- bind_rows(results)
  res_df[order(-res_df$auc), ]
}

# 1. Run Logistic Regression
message("Running Pooled: Logistic Regression (Step 4)...")
paths_lr <- run_mps_pooled(df_pooled, "target", w_feats, model_type = "glm", max_depth = 4, B = 15, max_branch = 2)
res_lr   <- eval_cv_pooled(df_pooled, "target", paths_lr, model_type = "glm")
write_csv(res_lr, "output/csv/pooled_step4_lr_cv_results.csv")

# 2. Run Decision Tree
message("Running Pooled: Decision Tree (Step 4)...")
paths_tree <- run_mps_pooled(df_pooled, "target", w_feats, model_type = "tree", max_depth = 4, B = 15, max_branch = 2)
res_tree   <- eval_cv_pooled(df_pooled, "target", paths_tree, model_type = "tree")
write_csv(res_tree, "output/csv/pooled_step4_tree_cv_results.csv")

# 3. Run Random Forest
message("Running Pooled: Random Forest (Step 4)...")
paths_rf <- run_mps_pooled(df_pooled, "target", w_feats, model_type = "rf", max_depth = 4, B = 15, max_branch = 2)
res_rf   <- eval_cv_pooled(df_pooled, "target", paths_rf, model_type = "rf")
write_csv(res_rf, "output/csv/pooled_step4_rf_cv_results.csv")

# 4. Generate Clean 3x3 Matrix Plot for Pooled Global Cohort
build_clean_cell_d4 <- function(df, fill_var, low_col, high_col,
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
  
  ggplot(df, aes(axis1 = Step_1, axis2 = Step_2, axis3 = Step_3, axis4 = Step_4, y = freq)) +
    geom_alluvium(aes(fill = .data[[fill_var]]), width = 1/8, color = "white", alpha = 0.90) +
    geom_stratum(width = 1/5, fill = "gray95", color = "gray40", linewidth = 0.5) +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.9, fontface = "bold") +
    scale_x_discrete(limits = c("Step 1", "Step 2", "Step 3", "Step 4"), expand = c(0.10, 0.10)) +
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
    labs(x = NULL, y = y_lab, title = col_title)
}

df_lr_p   <- res_lr %>% mutate(freq = 1)
df_tree_p <- res_tree %>% mutate(freq = 1)
df_rf_p   <- res_rf %>% mutate(freq = 1)

r1_c1 <- build_clean_cell_d4(df_lr_p, "auc", "#9ecae1", "#08306b", is_top_row = TRUE, model_name = "Logistic Regression", is_left_col = TRUE, metric_label = "AUC", legend_title = "10-fold CV AUC")
r1_c2 <- build_clean_cell_d4(df_tree_p, "auc", "#9ecae1", "#08306b", is_top_row = TRUE, model_name = "Decision Tree", is_left_col = FALSE, legend_title = "10-fold CV AUC")
r1_c3 <- build_clean_cell_d4(df_rf_p, "auc", "#9ecae1", "#08306b", is_top_row = TRUE, model_name = "Random Forest", is_left_col = FALSE, legend_title = "10-fold CV AUC")

r2_c1 <- build_clean_cell_d4(df_lr_p, "sensitivity", "#fee8c8", "#b30000", is_top_row = FALSE, is_left_col = TRUE, metric_label = "Sensitivity", legend_title = "10-fold CV Sensitivity")
r2_c2 <- build_clean_cell_d4(df_tree_p, "sensitivity", "#fee8c8", "#b30000", is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Sensitivity")
r2_c3 <- build_clean_cell_d4(df_rf_p, "sensitivity", "#fee8c8", "#b30000", is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Sensitivity")

r3_c1 <- build_clean_cell_d4(df_lr_p, "specificity", "#e5f5f9", "#006d2c", is_top_row = FALSE, is_left_col = TRUE, metric_label = "Specificity", legend_title = "10-fold CV Specificity")
r3_c2 <- build_clean_cell_d4(df_tree_p, "specificity", "#e5f5f9", "#006d2c", is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Specificity")
r3_c3 <- build_clean_cell_d4(df_rf_p, "specificity", "#e5f5f9", "#006d2c", is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Specificity")

combined_pooled_plot <- (
  (r1_c1 | r1_c2 | r1_c3) /
  (r2_c1 | r2_c2 | r2_c3) /
  (r3_c1 | r3_c2 | r3_c3)
) +
  plot_annotation(
    title = "Global Pooled Cohort (N = 2,490): Universal Step 4 Model Path Selection (MPS)",
    subtitle = "Combined Brazil, Solomon Islands & Thailand | Columns: Model Paradigms | Rows: 10-fold CV Profiles",
    theme = theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(t = 10, b = 4)),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray30", margin = margin(b = 12))
    )
  )

out_pooled_fig <- "output/figures/pooled_step4_combined_models_alluvial_plot.png"
ggsave(out_pooled_fig, plot = combined_pooled_plot, width = 19, height = 18, dpi = 300)
message("Saved '", out_pooled_fig, "'")
message("Pooled Global Step 4 analysis fully completed!")
