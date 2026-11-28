# ==============================================================================
# 05_run_solomon_mps.R
# Runs Harmonized MPS (P* = 0.50, depth = 3, condense = TRUE) for Solomon Islands
# Models: 1) Logistic Regression, 2) Decision Tree, 3) Optimized Random Forest
# Generates 3-panel Alluvial plots & CSV result tables
# Collaborators: Mustafa Cavus & Nuno Sepulveda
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

message("Loading clean Solomon Islands cohort...")
data_combined <- readRDS("data_clean/data_combined.rds")
w_feats       <- readRDS("data_clean/w_features.rds")

df_solomon <- as.data.frame(data_combined %>%
  filter(cohort == "solomon") %>%
  select(all_of(c("target", w_feats))))
df_solomon <- na.omit(df_solomon)
n <- nrow(df_solomon)
message(sprintf("Solomon cohort ready: N = %d (Target=1: %d, Target=0: %d)", 
                n, sum(df_solomon$target == 1), sum(df_solomon$target == 0)))

# ------------------------------------------------------------------------------
# Alluvial Plotter Function
# ------------------------------------------------------------------------------
build_annotated_plot <- function(cv_df, model_title, file_out) {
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
        low = low_col, high = high_col,
        name = fill_name,
        limits = c(v_min, v_max),
        oob = scales::squish,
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
      labs(x = "Selection Step", y = "Model Paths", title = panel_title)
  }
  
  p1 <- build_panel("auc", "10-fold CV AUC", "#9ecae1", "#08306b", "A  Performance Profile (AUC)")
  p2 <- build_panel("sensitivity", "10-fold CV Sensitivity", "#fee8c8", "#b30000", "B  Sensitivity Profile")
  p3 <- build_panel("specificity", "10-fold CV Specificity", "#e5f5f9", "#006d2c", "C  Specificity Profile")
  
  combined <- (p1 / p2 / p3) +
    plot_annotation(
      title = paste0(model_title, " - Solomon Islands Cohort"),
      subtitle = paste0(nrow(plot_df), " Counterfactual 3-Antibody Models (condense = TRUE, P* = 0.50)"),
      theme = theme(
        plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(t = 10, b = 5)),
        plot.subtitle = element_text(size = 12, hjust = 0.5, color = "gray30", margin = margin(b = 15))
      )
    )
  
  ggsave(file_out, plot = combined, width = 11, height = 18, dpi = 300)
  message("Saved: ", file_out)
}

# ------------------------------------------------------------------------------
# Cumulative MPS Engine (Harmonized)
# ------------------------------------------------------------------------------
run_mps_generic <- function(data, target_col, candidate_feats, model_type = "glm",
                            max_depth = 3, B = 20, Pstar = 0.50, max_branch = 3) {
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
      samp_idx <- sample(n, floor(0.75 * n), replace = TRUE)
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
          fit <- suppressWarnings(rpart::rpart(as.formula(form_str), data = boot_d, method = "class", control = rpart.control(cp = 0.005, minsplit = 10)))
          p_prob <- suppressWarnings(predict(fit, newdata = boot_d, type = "prob"))
          prob_pos <- if (is.matrix(p_prob) && "1" %in% colnames(p_prob)) p_prob[, "1"] else p_prob[, 2]
          roc_o <- suppressMessages(pROC::roc(as.numeric(as.character(boot_d[[target_col]])), as.numeric(prob_pos), quiet = TRUE))
          as.numeric(pROC::auc(roc_o))
        } else {
          tbl <- table(boot_d[[target_col]])
          min_n <- min(tbl)
          fit <- suppressWarnings(randomForest::randomForest(
            as.formula(form_str), data = boot_d, ntree = 50, nodesize = 10,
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
eval_cv_generic <- function(data, target_col, paths, model_type = "glm") {
  set.seed(42)
  folds <- sample(rep(1:10, length.out = n))
  results <- list()
  
  for (i in seq_along(paths)) {
    path_feats <- paths[[i]]
    oof_preds <- numeric(n)
    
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
          as.formula(form_str), data = tr, ntree = 120, nodesize = 5,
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
    
    results[[i]] <- data.frame(
      path_id = i, depth = length(path_feats),
      Step_1 = path_feats[1], Step_2 = path_feats[2], Step_3 = path_feats[3],
      features = paste(path_feats, collapse = " + "),
      auc = round(auc_v, 4),
      sensitivity = round(coords_b$sensitivity[1], 4),
      specificity = round(coords_b$specificity[1], 4),
      stringsAsFactors = FALSE
    )
  }
  res_df <- do.call(rbind, results)
  res_df[order(-res_df$auc), ]
}

# ------------------------------------------------------------------------------
# 1. SOLOMON LOGISTIC REGRESSION
# ------------------------------------------------------------------------------
message("Running Solomon: Logistic Regression...")
df_solomon_lr <- df_solomon
df_solomon_lr$target <- as.numeric(as.character(df_solomon_lr$target))

set.seed(42)
solomon_lr_paths <- run_mps_generic(df_solomon_lr, "target", w_feats, model_type = "glm")
cv_solomon_lr <- eval_cv_generic(df_solomon_lr, "target", solomon_lr_paths, model_type = "glm")
write_csv(cv_solomon_lr, "output/csv/solomon_lr_cv_results.csv")
build_annotated_plot(cv_solomon_lr, "Logistic Regression MPS", "output/figures/solomon_lr_alluvial_plot.png")

# ------------------------------------------------------------------------------
# 2. SOLOMON DECISION TREE
# ------------------------------------------------------------------------------
message("Running Solomon: Decision Tree...")
df_solomon_tree <- df_solomon
df_solomon_tree$target <- as.factor(df_solomon_tree$target)

set.seed(42)
solomon_tree_paths <- run_mps_generic(df_solomon_tree, "target", w_feats, model_type = "tree")
cv_solomon_tree <- eval_cv_generic(df_solomon_tree, "target", solomon_tree_paths, model_type = "tree")
write_csv(cv_solomon_tree, "output/csv/solomon_tree_cv_results.csv")
build_annotated_plot(cv_solomon_tree, "Decision Tree MPS", "output/figures/solomon_tree_alluvial_plot.png")

# ------------------------------------------------------------------------------
# 3. SOLOMON RANDOM FOREST
# ------------------------------------------------------------------------------
message("Running Solomon: Random Forest...")
set.seed(42)
solomon_rf_paths <- run_mps_generic(df_solomon_tree, "target", w_feats, model_type = "rf")
cv_solomon_rf <- eval_cv_generic(df_solomon_tree, "target", solomon_rf_paths, model_type = "rf")
write_csv(cv_solomon_rf, "output/csv/solomon_rf_cv_results.csv")
build_annotated_plot(cv_solomon_rf, "Random Forest MPS", "output/figures/solomon_rf_alluvial_plot.png")

message("All Solomon Islands MPS models completed successfully!")
