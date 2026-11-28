# ==============================================================================
# 10_run_mps_step4_and_step5.R
# Comprehensive Analysis for Step 4 (depth=4) and Step 5 (depth=5)
# Cohorts: Brazil, Solomon Islands, Thailand
# Models: Logistic Regression, Decision Tree, Random Forest
# Generates:
#   - Individual CSV result tables for Depth 4 and Depth 5
#   - Clean 3x3 Unified Matrix Plots for Depth 4 and Depth 5 (Pure numeric, Step 1..Step 4/5, plain legend)
#   - Cross-cohort external validation & control specificity evaluations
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

# Prepare datasets with factor target for classification
df_brazil   <- as.data.frame(data_combined %>% filter(cohort == "brazil") %>% select(all_of(c("target", w_feats)))) %>% na.omit() %>% mutate(target = as.factor(target))
df_solomon  <- as.data.frame(data_combined %>% filter(cohort == "solomon") %>% select(all_of(c("target", w_feats)))) %>% na.omit() %>% mutate(target = as.factor(target))
df_thailand <- as.data.frame(data_combined %>% filter(cohort == "thailand") %>% select(all_of(c("target", w_feats)))) %>% na.omit() %>% mutate(target = as.factor(target))
df_control  <- as.data.frame(data_combined %>% filter(cohort == "control") %>% select(all_of(c("target", w_feats)))) %>% na.omit() %>% mutate(target = as.factor(target))

# ------------------------------------------------------------------------------
# Generic MPS Engine supporting variable max_depth
# ------------------------------------------------------------------------------
run_mps_flexible <- function(data, target_col, candidate_feats, model_type = "glm",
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
          fit <- suppressWarnings(rpart::rpart(as.formula(form_str), data = boot_d, method = "class", control = rpart.control(cp = 0.01, minsplit = 12)))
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

# ------------------------------------------------------------------------------
# 10-Fold CV Evaluator for Arbitrary Depth
# ------------------------------------------------------------------------------
eval_cv_flexible <- function(data, target_col, paths, model_type = "glm") {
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
      features = paste(path_feats, collapse = " + "),
      auc = round(auc_v, 4),
      sensitivity = round(coords_b$sensitivity[1], 4),
      specificity = round(coords_b$specificity[1], 4),
      stringsAsFactors = FALSE
    )
    for (d in seq_along(path_feats)) {
      row_data[[paste0("Step_", d)]] <- path_feats[d]
    }
    results[[i]] <- row_data
  }
  res_df <- bind_rows(results)
  res_df[order(-res_df$auc), ]
}

# ------------------------------------------------------------------------------
# 3x3 Plot Generator Supporting Any Depth (Step 1..Step D)
# ------------------------------------------------------------------------------
build_clean_cell_d <- function(df, fill_var, low_col, high_col, depth_k,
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
  
  step_cols <- paste0("Step_", 1:depth_k)
  step_labels <- paste("Step", 1:depth_k)
  
  # Set aesthetics dynamically based on depth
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
    labs(x = NULL, y = y_lab, title = col_title)
  
  return(p)
}

generate_cohort_grid_d <- function(cohort_key, cohort_display_name, depth_k) {
  lr_file   <- sprintf("output/csv/%s_step%d_lr_cv_results.csv", cohort_key, depth_k)
  tree_file <- sprintf("output/csv/%s_step%d_tree_cv_results.csv", cohort_key, depth_k)
  rf_file   <- sprintf("output/csv/%s_step%d_rf_cv_results.csv", cohort_key, depth_k)
  out_file  <- sprintf("output/figures/%s_step%d_combined_models_alluvial_plot.png", cohort_key, depth_k)
  
  df_lr   <- read_csv(lr_file, show_col_types = FALSE) %>% mutate(freq = 1)
  df_tree <- read_csv(tree_file, show_col_types = FALSE) %>% mutate(freq = 1)
  df_rf   <- read_csv(rf_file, show_col_types = FALSE) %>% mutate(freq = 1)
  
  # Row 1: AUC
  r1_c1 <- build_clean_cell_d(df_lr, "auc", "#9ecae1", "#08306b", depth_k, is_top_row = TRUE, model_name = "Logistic Regression", is_left_col = TRUE, metric_label = "AUC", legend_title = "10-fold CV AUC")
  r1_c2 <- build_clean_cell_d(df_tree, "auc", "#9ecae1", "#08306b", depth_k, is_top_row = TRUE, model_name = "Decision Tree", is_left_col = FALSE, legend_title = "10-fold CV AUC")
  r1_c3 <- build_clean_cell_d(df_rf, "auc", "#9ecae1", "#08306b", depth_k, is_top_row = TRUE, model_name = "Random Forest", is_left_col = FALSE, legend_title = "10-fold CV AUC")
  
  # Row 2: Sensitivity
  r2_c1 <- build_clean_cell_d(df_lr, "sensitivity", "#fee8c8", "#b30000", depth_k, is_top_row = FALSE, is_left_col = TRUE, metric_label = "Sensitivity", legend_title = "10-fold CV Sensitivity")
  r2_c2 <- build_clean_cell_d(df_tree, "sensitivity", "#fee8c8", "#b30000", depth_k, is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Sensitivity")
  r2_c3 <- build_clean_cell_d(df_rf, "sensitivity", "#fee8c8", "#b30000", depth_k, is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Sensitivity")
  
  # Row 3: Specificity
  r3_c1 <- build_clean_cell_d(df_lr, "specificity", "#e5f5f9", "#006d2c", depth_k, is_top_row = FALSE, is_left_col = TRUE, metric_label = "Specificity", legend_title = "10-fold CV Specificity")
  r3_c2 <- build_clean_cell_d(df_tree, "specificity", "#e5f5f9", "#006d2c", depth_k, is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Specificity")
  r3_c3 <- build_clean_cell_d(df_rf, "specificity", "#e5f5f9", "#006d2c", depth_k, is_top_row = FALSE, is_left_col = FALSE, legend_title = "10-fold CV Specificity")
  
  combined_plot <- (
    (r1_c1 | r1_c2 | r1_c3) /
    (r2_c1 | r2_c2 | r2_c3) /
    (r3_c1 | r3_c2 | r3_c3)
  ) +
    plot_annotation(
      title = sprintf("%s Cohort: Model Path Selection (MPS) Comparison - Step %d", cohort_display_name, depth_k),
      subtitle = sprintf("Columns: Model Paradigms | Rows: Cross-Validation Profiles (max_depth = %d, P* = 0.50)", depth_k),
      theme = theme(
        plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(t = 10, b = 4)),
        plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray30", margin = margin(b = 12))
      )
    )
  
  ggsave(out_file, plot = combined_plot, width = 19, height = 18, dpi = 300)
  message("Saved combined plot: ", out_file)
}

# ------------------------------------------------------------------------------
# Transfer / External Evaluation Function
# ------------------------------------------------------------------------------
eval_external <- function(train_d, test_d, feats, model_type = "glm") {
  form_str <- paste("target ~", paste(feats, collapse = " + "))
  if (model_type == "glm") {
    fit <- suppressWarnings(glm(as.formula(form_str), data = train_d, family = binomial))
    pred_prob <- suppressWarnings(predict(fit, newdata = test_d, type = "response"))
  } else if (model_type == "tree") {
    fit <- suppressWarnings(rpart::rpart(as.formula(form_str), data = train_d, method = "class", control = rpart.control(cp = 0.005, minsplit = 10)))
    p_prob <- suppressWarnings(predict(fit, newdata = test_d, type = "prob"))
    pred_prob <- if (is.matrix(p_prob) && "1" %in% colnames(p_prob)) p_prob[, "1"] else p_prob[, 2]
  } else {
    tbl <- table(train_d$target)
    min_n <- min(tbl)
    fit <- suppressWarnings(randomForest::randomForest(
      as.formula(form_str), data = train_d, ntree = 120, nodesize = 5,
      strata = train_d$target, sampsize = c(min_n, min_n)
    ))
    p_prob <- suppressWarnings(predict(fit, newdata = test_d, type = "prob"))
    pred_prob <- if (is.matrix(p_prob) && "1" %in% colnames(p_prob)) p_prob[, "1"] else p_prob[, 2]
  }
  
  y_test <- as.numeric(as.character(test_d$target))
  if (length(unique(y_test)) > 1) {
    roc_obj <- suppressMessages(pROC::roc(y_test, pred_prob, quiet = TRUE))
    auc_v <- as.numeric(pROC::auc(roc_obj))
    coords_b <- suppressWarnings(pROC::coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE))
    list(auc = round(auc_v, 4), sens = round(coords_b$sensitivity[1], 4), spec = round(coords_b$specificity[1], 4))
  } else {
    fp_rate <- mean(pred_prob >= 0.50)
    list(auc = NA, sens = NA, spec = round(1 - fp_rate, 4))
  }
}

# ==============================================================================
# MAIN EXECUTION LOOP FOR DEPTH 4 AND DEPTH 5
# ==============================================================================
cohorts <- list(
  brazil   = list(name = "Brazil (Amazon)", df = df_brazil),
  solomon  = list(name = "Solomon Islands", df = df_solomon),
  thailand = list(name = "Thailand", df = df_thailand)
)

for (depth_k in c(4, 5)) {
  message(sprintf("\n=======================================================\nSTARTING STEP %d ANALYSIS\n=======================================================", depth_k))
  
  for (ck in names(cohorts)) {
    c_info <- cohorts[[ck]]
    c_df   <- c_info$df
    message(sprintf("\n--- Cohort: %s (Depth %d) ---", c_info$name, depth_k))
    
    # 1. Logistic Regression
    message("Running Logistic Regression...")
    paths_lr <- run_mps_flexible(c_df, "target", w_feats, model_type = "glm", max_depth = depth_k, B = 15, max_branch = 2)
    res_lr   <- eval_cv_flexible(c_df, "target", paths_lr, model_type = "glm")
    write_csv(res_lr, sprintf("output/csv/%s_step%d_lr_cv_results.csv", ck, depth_k))
    
    # 2. Decision Tree
    message("Running Decision Tree...")
    paths_tree <- run_mps_flexible(c_df, "target", w_feats, model_type = "tree", max_depth = depth_k, B = 15, max_branch = 2)
    res_tree   <- eval_cv_flexible(c_df, "target", paths_tree, model_type = "tree")
    write_csv(res_tree, sprintf("output/csv/%s_step%d_tree_cv_results.csv", ck, depth_k))
    
    # 3. Random Forest
    message("Running Random Forest...")
    paths_rf <- run_mps_flexible(c_df, "target", w_feats, model_type = "rf", max_depth = depth_k, B = 15, max_branch = 2)
    res_rf   <- eval_cv_flexible(c_df, "target", paths_rf, model_type = "rf")
    write_csv(res_rf, sprintf("output/csv/%s_step%d_rf_cv_results.csv", ck, depth_k))
    
    # 4. Generate 3x3 Plot
    generate_cohort_grid_d(ck, c_info$name, depth_k)
  }
  
  # ----------------------------------------------------------------------------
  # Cross-Cohort External Validation for Step K (Trained on Brazil Top Paths)
  # ----------------------------------------------------------------------------
  message(sprintf("\nComputing Cross-Cohort External Transfer for Step %d...", depth_k))
  top_br_lr   <- read_csv(sprintf("output/brazil_step%d_lr_cv_results.csv", depth_k), show_col_types = FALSE)[1, ]
  top_br_tree <- read_csv(sprintf("output/brazil_step%d_tree_cv_results.csv", depth_k), show_col_types = FALSE)[1, ]
  top_br_rf   <- read_csv(sprintf("output/brazil_step%d_rf_cv_results.csv", depth_k), show_col_types = FALSE)[1, ]
  
  feats_lr   <- strsplit(top_br_lr$features, " \\+ ")[[1]]
  feats_tree <- strsplit(top_br_tree$features, " \\+ ")[[1]]
  feats_rf   <- strsplit(top_br_rf$features, " \\+ ")[[1]]
  
  # Transfer to Solomon
  sol_lr   <- eval_external(df_brazil, df_solomon, feats_lr, "glm")
  sol_tree <- eval_external(df_brazil, df_solomon, feats_tree, "tree")
  sol_rf   <- eval_external(df_brazil, df_solomon, feats_rf, "rf")
  
  # Transfer to Thailand
  thai_lr   <- eval_external(df_brazil, df_thailand, feats_lr, "glm")
  thai_tree <- eval_external(df_brazil, df_thailand, feats_tree, "tree")
  thai_rf   <- eval_external(df_brazil, df_thailand, feats_rf, "rf")
  
  matrix_step <- data.frame(
    Step = depth_k,
    Train = "Brazil",
    Test = c(rep("Solomon Islands", 3), rep("Thailand", 3)),
    Model = rep(c("Logistic Regression", "Decision Tree", "Random Forest"), 2),
    Path = c(top_br_lr$features, top_br_tree$features, top_br_rf$features,
             top_br_lr$features, top_br_tree$features, top_br_rf$features),
    AUC = c(sol_lr$auc, sol_tree$auc, sol_rf$auc, thai_lr$auc, thai_tree$auc, thai_rf$auc),
    Sensitivity = c(sol_lr$sens, sol_tree$sens, sol_rf$sens, thai_lr$sens, thai_tree$sens, thai_rf$sens),
    Specificity = c(sol_lr$spec, sol_tree$spec, sol_rf$spec, thai_lr$spec, thai_tree$spec, thai_rf$spec)
  )
  write_csv(matrix_step, sprintf("output/cross_cohort_validation_matrix_step%d.csv", depth_k))
  
  # Specificity on French Controls (N=370)
  ctrl_lr   <- eval_external(df_brazil, df_control, feats_lr, "glm")
  ctrl_tree <- eval_external(df_brazil, df_control, feats_tree, "tree")
  ctrl_rf   <- eval_external(df_brazil, df_control, feats_rf, "rf")
  
  ctrl_step <- data.frame(
    Step = depth_k,
    Test_Cohort = "French Non-exposed Controls (N = 370)",
    Model = c("Logistic Regression", "Decision Tree", "Random Forest"),
    Path = c(top_br_lr$features, top_br_tree$features, top_br_rf$features),
    Observed_Specificity = c(ctrl_lr$spec, ctrl_tree$spec, ctrl_rf$spec),
    False_Positive_Rate = c(1 - ctrl_lr$spec, 1 - ctrl_tree$spec, 1 - ctrl_rf$spec)
  )
  write_csv(ctrl_step, sprintf("output/control_specificity_summary_step%d.csv", depth_k))
  message(sprintf("Step %d completed successfully!", depth_k))
}
message("\nALL STEP 4 AND STEP 5 ANALYSES FULLY COMPLETED!")
