# ==============================================================================
# 11_benchmark_longley_vs_mps.R
# Bulletproof Head-to-Head Benchmark:
#   1. Longley et al. (2020) Nature Medicine Top 8-Protein Global Panel:
#        [W50, W01, W30, W47, W02, W08, W58, W39]
#   2. MPS Global Pooled 4-Protein Panel (Discovered on All Cohorts Combined N=2490):
#        [W50, W11, W36, W01]
#   3. MPS Brazil 4-Protein Panel (Within-Cohort RF Top):
#        [W50, W30, W41, W01]
#   4. MPS Brazil 4-Protein Panel (Within-Cohort LR Top):
#        [W50, W30, W36, W01]
#
# Evaluations:
#   - Global Pooled (N=2490) 10-fold Stratified CV
#   - Country-specific 10-fold CV (Brazil, Solomon Islands, Thailand)
#   - Cross-cohort external zero-shot transfer (Trained on Brazil -> Solomon, Thailand)
#   - Malaria-naive Negative Control Specificity (French Controls, N=370)
# ==============================================================================

library(rpart)
library(randomForest)
library(dplyr)
library(pROC)
library(readr)
library(ggplot2)
library(patchwork)
library(scales)

data_combined <- readRDS("data_clean/data_combined.rds")
w_feats       <- readRDS("data_clean/w_features.rds")

df_brazil   <- as.data.frame(data_combined %>% filter(cohort == "brazil") %>% select(all_of(c("target", w_feats)))) %>% na.omit() %>% mutate(target = as.factor(target))
df_solomon  <- as.data.frame(data_combined %>% filter(cohort == "solomon") %>% select(all_of(c("target", w_feats)))) %>% na.omit() %>% mutate(target = as.factor(target))
df_thailand <- as.data.frame(data_combined %>% filter(cohort == "thailand") %>% select(all_of(c("target", w_feats)))) %>% na.omit() %>% mutate(target = as.factor(target))
df_control  <- as.data.frame(data_combined %>% filter(cohort == "control") %>% select(all_of(c("target", w_feats)))) %>% na.omit() %>% mutate(target = as.factor(target))

df_pooled <- as.data.frame(data_combined %>%
  filter(cohort %in% c("brazil", "solomon", "thailand")) %>%
  select(all_of(c("target", w_feats)))) %>%
  na.omit() %>%
  mutate(target = as.factor(target))

# Panels to benchmark
panels <- list(
  "Longley et al. (8-Protein Panel)"      = c("W50", "W01", "W30", "W47", "W02", "W08", "W58", "W39"),
  "MPS Global 4-Protein Panel (Pooled)"   = c("W50", "W11", "W36", "W01"),
  "MPS Brazil 4-Protein Panel (RF Top)"   = c("W50", "W30", "W41", "W01"),
  "MPS Brazil 4-Protein Panel (LR Top)"   = c("W50", "W30", "W36", "W01")
)

# 10-fold CV Evaluator
eval_cv <- function(data, feats, model_type = "rf") {
  n_sub <- nrow(data)
  set.seed(42)
  folds <- sample(rep(1:10, length.out = n_sub))
  oof_preds <- numeric(n_sub)
  form_str <- paste("target ~", paste(feats, collapse = " + "))
  
  for (f in 1:10) {
    tr <- data[folds != f, , drop = FALSE]
    te <- data[folds == f, , drop = FALSE]
    
    if (model_type == "rf") {
      tbl <- table(tr$target)
      min_n <- min(tbl)
      fit <- suppressWarnings(randomForest(
        as.formula(form_str), data = tr, ntree = 120, nodesize = 5,
        strata = tr$target, sampsize = c(min_n, min_n)
      ))
      p_prob <- suppressWarnings(predict(fit, newdata = te, type = "prob"))
      oof_preds[folds == f] <- if (is.matrix(p_prob) && "1" %in% colnames(p_prob)) p_prob[, "1"] else p_prob[, 2]
    } else {
      fit <- suppressWarnings(glm(as.formula(form_str), data = tr, family = binomial))
      oof_preds[folds == f] <- suppressWarnings(predict(fit, newdata = te, type = "response"))
    }
  }
  
  y_true <- as.numeric(as.character(data$target))
  roc_o <- suppressMessages(pROC::roc(y_true, oof_preds, quiet = TRUE))
  auc_v <- as.numeric(pROC::auc(roc_o))
  coords_b <- suppressWarnings(pROC::coords(roc_o, "best", ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE))
  list(auc = round(auc_v, 4), sens = round(coords_b$sensitivity[1], 4), spec = round(coords_b$specificity[1], 4), roc = roc_o)
}

# External Transfer Evaluator
eval_transfer <- function(train_d, test_d, feats, model_type = "rf") {
  form_str <- paste("target ~", paste(feats, collapse = " + "))
  if (model_type == "rf") {
    tbl <- table(train_d$target)
    min_n <- min(tbl)
    fit <- suppressWarnings(randomForest(
      as.formula(form_str), data = train_d, ntree = 120, nodesize = 5,
      strata = train_d$target, sampsize = c(min_n, min_n)
    ))
    p_prob <- suppressWarnings(predict(fit, newdata = test_d, type = "prob"))
    pred_prob <- if (is.matrix(p_prob) && "1" %in% colnames(p_prob)) p_prob[, "1"] else p_prob[, 2]
  } else {
    fit <- suppressWarnings(glm(as.formula(form_str), data = train_d, family = binomial))
    pred_prob <- suppressWarnings(predict(fit, newdata = test_d, type = "response"))
  }
  
  y_test <- as.numeric(as.character(test_d$target))
  if (length(unique(y_test)) > 1) {
    roc_obj <- suppressMessages(pROC::roc(y_test, pred_prob, quiet = TRUE))
    auc_v <- as.numeric(pROC::auc(roc_obj))
    coords_b <- suppressWarnings(pROC::coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE))
    list(auc = round(auc_v, 4), sens = round(coords_b$sensitivity[1], 4), spec = round(coords_b$specificity[1], 4), roc = roc_obj)
  } else {
    fp_rate <- mean(pred_prob >= 0.50)
    list(auc = NA, sens = NA, spec = round(1 - fp_rate, 4), roc = NULL)
  }
}

message("Running Bulletproof Benchmark (including Global Pooled 4-Protein Panel)...")
rows_benchmark <- list()

for (p_name in names(panels)) {
  p_feats <- panels[[p_name]]
  p_len   <- length(p_feats)
  
  message("Evaluating ", p_name, "...")
  
  # 1. Global Pooled CV (N=2490)
  res_pool_rf  <- eval_cv(df_pooled, p_feats, "rf")
  
  # 2. Country-specific 10-fold CV
  res_br_rf    <- eval_cv(df_brazil, p_feats, "rf")
  res_sol_rf   <- eval_cv(df_solomon, p_feats, "rf")
  res_thai_rf  <- eval_cv(df_thailand, p_feats, "rf")
  
  # 3. Cross-cohort transfer (Trained on Brazil)
  trans_sol  <- eval_transfer(df_brazil, df_solomon, p_feats, "rf")
  trans_thai <- eval_transfer(df_brazil, df_thailand, p_feats, "rf")
  trans_ctrl <- eval_transfer(df_brazil, df_control, p_feats, "rf")
  
  rows_benchmark[[length(rows_benchmark) + 1]] <- data.frame(
    Panel_Name = p_name,
    Num_Proteins = p_len,
    Proteins = paste(p_feats, collapse = " + "),
    Global_Pooled_AUC = res_pool_rf$auc,
    Brazil_CV_AUC = res_br_rf$auc,
    Solomon_CV_AUC = res_sol_rf$auc,
    Thailand_CV_AUC = res_thai_rf$auc,
    Transfer_Solomon_AUC = trans_sol$auc,
    Transfer_Thailand_AUC = trans_thai$auc,
    Control_Specificity = trans_ctrl$spec,
    stringsAsFactors = FALSE
  )
}

benchmark_df <- bind_rows(rows_benchmark)
write_csv(benchmark_df, "output/csv/benchmark_longley_vs_mps_summary.csv")
message("Saved 'output/csv/benchmark_longley_vs_mps_summary.csv'")
print(benchmark_df)

# ------------------------------------------------------------------------------
# Generate Benchmark Comparison Barplot Figure (4 Panels x 6 Environments)
# ------------------------------------------------------------------------------
plot_df <- benchmark_df %>%
  select(Panel_Name, Global_Pooled_AUC, Brazil_CV_AUC, Solomon_CV_AUC, Thailand_CV_AUC, Transfer_Solomon_AUC, Transfer_Thailand_AUC) %>%
  tidyr::pivot_longer(cols = -Panel_Name, names_to = "Metric", values_to = "AUC") %>%
  mutate(
    Metric_Clean = factor(recode(
      Metric,
      "Global_Pooled_AUC" = "Global Pooled (N=2,490)",
      "Brazil_CV_AUC" = "Brazil CV",
      "Solomon_CV_AUC" = "Solomon CV",
      "Thailand_CV_AUC" = "Thailand CV",
      "Transfer_Solomon_AUC" = "Transfer: Br -> Sol",
      "Transfer_Thailand_AUC" = "Transfer: Br -> Thai"
    ), levels = c("Global Pooled (N=2,490)", "Brazil CV", "Solomon CV", "Thailand CV", "Transfer: Br -> Sol", "Transfer: Br -> Thai")),
    Panel_Short = factor(recode(
      Panel_Name,
      "Longley et al. (8-Protein Panel)" = "Longley et al. (8 Proteins)",
      "MPS Global 4-Protein Panel (Pooled)" = "MPS Global (4 Proteins)",
      "MPS Brazil 4-Protein Panel (RF Top)" = "MPS Brazil RF (4 Proteins)",
      "MPS Brazil 4-Protein Panel (LR Top)" = "MPS Brazil LR (4 Proteins)"
    ), levels = c("Longley et al. (8 Proteins)", "MPS Global (4 Proteins)", "MPS Brazil RF (4 Proteins)", "MPS Brazil LR (4 Proteins)"))
  )

p_bench <- ggplot(plot_df, aes(x = Metric_Clean, y = AUC, fill = Panel_Short)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.72, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.3f", AUC)), position = position_dodge(width = 0.8), vjust = -0.4, size = 2.9, fontface = "bold") +
  coord_cartesian(ylim = c(0.75, 0.92)) +
  scale_fill_manual(values = c("#636363", "#08519c", "#cb181d", "#238b45"), name = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.title.x = element_blank(),
    axis.text.x = element_text(face = "bold", size = 10),
    axis.title.y = element_text(face = "bold", size = 12),
    plot.title = element_text(face = "bold", size = 15, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray30", margin = margin(b = 10)),
    legend.position = "bottom",
    legend.text = element_text(size = 9.5, face = "bold")
  ) +
  labs(
    title = "Definitive Head-to-Head Benchmark: MPS 4-Protein Panels vs Longley et al. 8-Protein Panel",
    subtitle = "Comparing predictive performance across global pooled data (N=2,490), country-specific CV, and external transfer",
    y = "Predictive AUC"
  )

ggsave("output/figures/benchmark_longley_vs_mps_plot.png", plot = p_bench, width = 13, height = 7, dpi = 300)
message("Saved 'output/figures/benchmark_longley_vs_mps_plot.png'")
message("Bulletproof Benchmark complete!")
