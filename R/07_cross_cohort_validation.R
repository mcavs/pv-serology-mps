# ==============================================================================
# 07_cross_cohort_validation.R
# Yaklasim 2: Capraz Ulke Gecerliligi (Cross-Cohort / External Validation)
# Evaluates models trained on one country (e.g. Brazil) on unseen countries:
# - Test on Solomon Islands (Out-of-domain Pacific)
# - Test on Thailand (Out-of-domain SE Asia)
# - Test on French Controls (Zero exposure specificity test, target = 0)
# Collaborators: Mustafa Cavus & Nuno Sepulveda
# ==============================================================================

library(randomForest)
library(rpart)
library(dplyr)
library(pROC)
library(readr)
library(ggplot2)
library(patchwork)

message("Loading all cleaned cohorts for cross-validation...")
data_combined <- readRDS("data_clean/data_combined.rds")
w_feats       <- readRDS("data_clean/w_features.rds")

# Prepare distinct country dataframes
df_brazil  <- as.data.frame(data_combined %>% filter(cohort == "brazil") %>% select(all_of(c("target", w_feats))))
df_solomon <- as.data.frame(data_combined %>% filter(cohort == "solomon") %>% select(all_of(c("target", w_feats))))
df_thai    <- as.data.frame(data_combined %>% filter(cohort == "thailand") %>% select(all_of(c("target", w_feats))))
df_control <- as.data.frame(data_combined %>% filter(cohort == "control") %>% select(all_of(c("target", w_feats))))

# Clean NAs
df_brazil  <- na.omit(df_brazil)
df_solomon <- na.omit(df_solomon)
df_thai    <- na.omit(df_thai)
df_control <- na.omit(df_control)

# Load discovered top paths from each country (Yaklasim 1)
lr_br_top   <- read_csv("output/csv/lr_cv_results.csv", show_col_types = FALSE)$features[1]
tree_br_top <- read_csv("output/csv/tree_cv_results.csv", show_col_types = FALSE)$features[1]
rf_br_top   <- read_csv("output/csv/rf_cv_results.csv", show_col_types = FALSE)$features[1]

lr_feats   <- unlist(strsplit(lr_br_top, " \\+ "))
tree_feats <- unlist(strsplit(tree_br_top, " \\+ "))
rf_feats   <- unlist(strsplit(rf_br_top, " \\+ "))

message(sprintf("Evaluating Brazil Discovery Models:\n- LR Path: %s\n- Tree Path: %s\n- RF Path: %s",
                lr_br_top, tree_br_top, rf_br_top))

# Helper to train on Train Cohort and predict on Test Cohort
eval_external_transfer <- function(train_df, test_df, feats, model_type = "glm") {
  formula_str <- paste("target ~", paste(feats, collapse = " + "))
  
  if (model_type == "glm") {
    tr <- train_df; tr$target <- as.numeric(as.character(tr$target))
    te <- test_df;  te$target <- as.numeric(as.character(te$target))
    fit <- suppressWarnings(glm(as.formula(formula_str), data = tr, family = binomial))
    pred_prob <- suppressWarnings(predict(fit, newdata = te, type = "response"))
    y_test <- te$target
  } else if (model_type == "tree") {
    tr <- train_df; tr$target <- as.factor(tr$target)
    te <- test_df;  te$target <- as.factor(te$target)
    fit <- suppressWarnings(rpart::rpart(as.formula(formula_str), data = tr, method = "class", control = rpart.control(cp = 0.005, minsplit = 10)))
    p <- suppressWarnings(predict(fit, newdata = te, type = "prob"))
    pred_prob <- if ("1" %in% colnames(p)) p[, "1"] else p[, 2]
    y_test <- as.numeric(as.character(te$target))
  } else {
    tr <- train_df; tr$target <- as.factor(tr$target)
    te <- test_df;  te$target <- as.factor(te$target)
    tbl <- table(tr$target); min_n <- min(tbl)
    fit <- suppressWarnings(randomForest::randomForest(
      as.formula(formula_str), data = tr, ntree = 150, nodesize = 5,
      strata = tr$target, sampsize = c(min_n, min_n)
    ))
    p <- suppressWarnings(predict(fit, newdata = te, type = "prob"))
    pred_prob <- if ("1" %in% colnames(p)) p[, "1"] else p[, 2]
    y_test <- as.numeric(as.character(te$target))
  }
  
  # If test cohort has variation (Solomon, Thailand)
  if (length(unique(y_test)) > 1) {
    roc_o <- suppressMessages(pROC::roc(y_test, pred_prob, quiet = TRUE))
    auc_v <- as.numeric(pROC::auc(roc_o))
    coords_b <- suppressWarnings(pROC::coords(roc_o, "best", ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE))
    list(auc = round(auc_v, 4), sens = round(coords_b$sensitivity[1], 4), spec = round(coords_b$specificity[1], 4), roc = roc_o, preds = pred_prob)
  } else {
    # For French controls (all target = 0), measure false positive rate at standard threshold 0.50
    fp_rate <- mean(pred_prob >= 0.50)
    spec_control <- 1 - fp_rate
    list(auc = NA, sens = NA, spec = round(spec_control, 4), roc = NULL, preds = pred_prob)
  }
}

# ------------------------------------------------------------------------------
# 1. EVALUATE CROSS-COHORT MATRIX (Trained on Brazil)
# ------------------------------------------------------------------------------
matrix_rows <- list()

# A. Solomon Test
res_sol_lr   <- eval_external_transfer(df_brazil, df_solomon, lr_feats, "glm")
res_sol_tree <- eval_external_transfer(df_brazil, df_solomon, tree_feats, "tree")
res_sol_rf   <- eval_external_transfer(df_brazil, df_solomon, rf_feats, "rf")

matrix_rows[[1]] <- data.frame(Train="Brazil", Test="Solomon Islands", Model="Logistic Regression", Path=lr_br_top, AUC=res_sol_lr$auc, Sensitivity=res_sol_lr$sens, Specificity=res_sol_lr$spec)
matrix_rows[[2]] <- data.frame(Train="Brazil", Test="Solomon Islands", Model="Decision Tree", Path=tree_br_top, AUC=res_sol_tree$auc, Sensitivity=res_sol_tree$sens, Specificity=res_sol_tree$spec)
matrix_rows[[3]] <- data.frame(Train="Brazil", Test="Solomon Islands", Model="Random Forest", Path=rf_br_top, AUC=res_sol_rf$auc, Sensitivity=res_sol_rf$sens, Specificity=res_sol_rf$spec)

# B. Thailand Test
res_thai_lr   <- eval_external_transfer(df_brazil, df_thai, lr_feats, "glm")
res_thai_tree <- eval_external_transfer(df_brazil, df_thai, tree_feats, "tree")
res_thai_rf   <- eval_external_transfer(df_brazil, df_thai, rf_feats, "rf")

matrix_rows[[4]] <- data.frame(Train="Brazil", Test="Thailand", Model="Logistic Regression", Path=lr_br_top, AUC=res_thai_lr$auc, Sensitivity=res_thai_lr$sens, Specificity=res_thai_lr$spec)
matrix_rows[[5]] <- data.frame(Train="Brazil", Test="Thailand", Model="Decision Tree", Path=tree_br_top, AUC=res_thai_tree$auc, Sensitivity=res_thai_tree$sens, Specificity=res_thai_tree$spec)
matrix_rows[[6]] <- data.frame(Train="Brazil", Test="Thailand", Model="Random Forest", Path=rf_br_top, AUC=res_thai_rf$auc, Sensitivity=res_thai_rf$sens, Specificity=res_thai_rf$spec)

cross_matrix_df <- do.call(rbind, matrix_rows)
write_csv(cross_matrix_df, "output/csv/cross_cohort_validation_matrix.csv")
message("Saved 'output/csv/cross_cohort_validation_matrix.csv'")
print(cross_matrix_df)

# ------------------------------------------------------------------------------
# 2. CONTROL SPECIFICITY TEST (French Controls, N=370)
# ------------------------------------------------------------------------------
res_ctrl_lr   <- eval_external_transfer(df_brazil, df_control, lr_feats, "glm")
res_ctrl_tree <- eval_external_transfer(df_brazil, df_control, tree_feats, "tree")
res_ctrl_rf   <- eval_external_transfer(df_brazil, df_control, rf_feats, "rf")

ctrl_df <- data.frame(
  Test_Cohort = "French Non-exposed Controls (N = 370)",
  Model = c("Logistic Regression", "Decision Tree", "Random Forest"),
  Path = c(lr_br_top, tree_br_top, rf_br_top),
  Observed_Specificity = c(res_ctrl_lr$spec, res_ctrl_tree$spec, res_ctrl_rf$spec),
  False_Positive_Rate = c(1 - res_ctrl_lr$spec, 1 - res_ctrl_tree$spec, 1 - res_ctrl_rf$spec)
)
write_csv(ctrl_df, "output/csv/control_specificity_summary.csv")
message("Saved 'output/csv/control_specificity_summary.csv'")
print(ctrl_df)

# ------------------------------------------------------------------------------
# 3. GENERATE CROSS-COHORT ROC CURVES FIGURE (300 DPI)
# ------------------------------------------------------------------------------
roc_to_df <- function(roc_obj, model_name, test_cohort) {
  data.frame(
    FPR = 1 - roc_obj$specificities,
    TPR = roc_obj$sensitivities,
    Model = paste0(model_name, " (AUC = ", sprintf("%.3f", as.numeric(pROC::auc(roc_obj))), ")"),
    Cohort = test_cohort
  )
}

roc_df_sol <- rbind(
  roc_to_df(res_sol_lr$roc, "Logistic Regression", "External Test: Solomon Islands"),
  roc_to_df(res_sol_tree$roc, "Decision Tree", "External Test: Solomon Islands"),
  roc_to_df(res_sol_rf$roc, "Random Forest", "External Test: Solomon Islands")
)

roc_df_thai <- rbind(
  roc_to_df(res_thai_lr$roc, "Logistic Regression", "External Test: Thailand"),
  roc_to_df(res_thai_tree$roc, "Decision Tree", "External Test: Thailand"),
  roc_to_df(res_thai_rf$roc, "Random Forest", "External Test: Thailand")
)

plot_roc <- function(roc_data, title_str) {
  ggplot(roc_data, aes(x = FPR, y = TPR, color = Model)) +
    geom_line(linewidth = 1.1) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
    scale_color_manual(values = c("#08519c", "#b30000", "#006d2c")) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
      legend.position = "bottom",
      legend.direction = "vertical",
      legend.title = element_blank(),
      panel.grid.minor = element_blank(),
      legend.box.margin = margin(t = 5)
    ) +
    labs(title = title_str, x = "False Positive Rate (1 - Specificity)", y = "True Positive Rate (Sensitivity)")
}

p_roc1 <- plot_roc(roc_df_sol, "A  External Test: Solomon Islands (Trained on Brazil)")
p_roc2 <- plot_roc(roc_df_thai, "B  External Test: Thailand (Trained on Brazil)")

combined_roc <- (p_roc1 | p_roc2) +
  plot_annotation(
    title = "Cross-Cohort External Generalizability of Discovered 3-Antibody Panels",
    subtitle = "Models trained exclusively on Brazil Amazon cohort and evaluated on unseen Pacific & Asian populations",
    theme = theme(
      plot.title = element_text(face = "bold", size = 15, hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray30", margin = margin(b = 10))
    )
  )

ggsave("output/figures/cross_cohort_roc_plot.png", plot = combined_roc, width = 12, height = 6.5, dpi = 300)
message("Cross-cohort ROC figure saved to 'output/figures/cross_cohort_roc_plot.png'")
message("Yaklasim 2 analysis successfully completed!")
