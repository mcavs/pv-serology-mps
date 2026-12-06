# ==============================================================================
# 01_fixed_panel_benchmark.R
# Head-to-head benchmark of PRE-SPECIFIED panels, evaluated twice:
#   FULL      = all participants
#   NOACTIVE  = participants with a current infection (T_last_Pv == 0) removed
#
# Because the panels are fixed in advance (not re-selected on the data), this
# comparison is free of the selection bias that affects the MPS-derived panels,
# and it is the cleanest answer to the question raised in the 4 Dec meeting:
# "how much of the reported performance is driven by current infections?"
#
# Run from the project root:
#   Rscript analysis_noactive/R/01_fixed_panel_benchmark.R
# ==============================================================================

source("analysis_noactive/R/mps_engine.R")
suppressPackageStartupMessages({
  library(readr); library(ggplot2); library(tidyr)
})

CSV_DIR <- "analysis_noactive/output/csv"
FIG_DIR <- "analysis_noactive/output/figures"
dir.create(CSV_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

w_feats <- readRDS("analysis_noactive/data/w_features.rds")
scenarios <- list(
  FULL     = readRDS("analysis_noactive/data/data_full.rds"),
  NOACTIVE = readRDS("analysis_noactive/data/data_noactive.rds")
)

panels <- list(
  "Longley 8-protein"   = c("W50", "W01", "W30", "W47", "W02", "W08", "W58", "W39"),
  "MPS global 4"        = c("W50", "W11", "W36", "W01"),
  "MPS Brazil 4 (RF)"   = c("W50", "W30", "W41", "W01")
)

cohorts <- c(brazil = "Brazil", solomon = "Solomon Islands",
             thailand = "Thailand", pooled = "Pooled (3 endemic)")

models <- c(rf = "Random Forest", glm = "Logistic Regression")

rows <- list()

for (sc in names(scenarios)) {
  dat <- scenarios[[sc]]
  for (ck in names(cohorts)) {
    for (mk in names(models)) {
      for (pn in names(panels)) {
        message(sprintf("[%-8s] %-10s %-20s %-20s", sc, ck, models[[mk]], pn))
        # complete cases over the panel's own proteins only (see mps_engine.R)
        d <- get_cohort_df(dat, w_feats, ck, feats = panels[[pn]])
        r <- eval_fixed_panel(d, "target", panels[[pn]], model_type = mk)
        rows[[length(rows) + 1]] <- data.frame(
          scenario = sc, cohort = cohorts[[ck]], cohort_key = ck,
          model = models[[mk]], panel = pn,
          n_proteins = length(panels[[pn]]),
          proteins = paste(panels[[pn]], collapse = " + "),
          n = r$n, n_pos = r$n_pos,
          auc = r$auc, auc_lo95 = r$auc_lo95, auc_hi95 = r$auc_hi95,
          sensitivity = r$sensitivity, specificity = r$specificity,
          stringsAsFactors = FALSE
        )
      }
    }
  }
}

bench <- bind_rows(rows)
write_csv(bench, file.path(CSV_DIR, "fixed_panel_benchmark_full_vs_noactive.csv"))
message("\nSaved: ", CSV_DIR, "/fixed_panel_benchmark_full_vs_noactive.csv")

# ------------------------------------------------------------------------------
# Wide "delta" table: how much AUC is lost when current infections are removed
# ------------------------------------------------------------------------------
delta <- bench %>%
  select(cohort, cohort_key, model, panel, n_proteins, scenario, auc) %>%
  pivot_wider(names_from = scenario, values_from = auc) %>%
  mutate(delta_auc = round(NOACTIVE - FULL, 4)) %>%
  arrange(model, cohort, panel)

write_csv(delta, file.path(CSV_DIR, "auc_delta_full_vs_noactive.csv"))
message("Saved: ", CSV_DIR, "/auc_delta_full_vs_noactive.csv")
message("\n--- AUC change after removing current infections ---")
print(as.data.frame(delta))

# ------------------------------------------------------------------------------
# Figure: grouped bars, FULL vs NOACTIVE, with DeLong 95% CI
# ------------------------------------------------------------------------------
plot_df <- bench %>%
  mutate(
    scenario = factor(scenario, levels = c("FULL", "NOACTIVE"),
                      labels = c("All participants",
                                 "Current infections excluded")),
    panel = factor(panel, levels = names(panels)),
    cohort = factor(cohort, levels = unname(cohorts))
  )

p <- ggplot(plot_df, aes(x = panel, y = auc, fill = scenario)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  geom_errorbar(aes(ymin = auc_lo95, ymax = auc_hi95),
                position = position_dodge(width = 0.78),
                width = 0.18, linewidth = 0.45, colour = "gray25") +
  geom_text(aes(label = sprintf("%.3f", auc)),
            position = position_dodge(width = 0.78),
            vjust = -0.6, size = 2.9, fontface = "bold") +
  facet_grid(model ~ cohort) +
  scale_fill_manual(values = c("All participants" = "#4292c6",
                               "Current infections excluded" = "#cb181d"),
                    name = NULL) +
  coord_cartesian(ylim = c(0.5, 1.0)) +
  labs(
    title = "Effect of excluding current infections on panel performance",
    subtitle = paste("Pre-specified panels, 10-fold cross-validated AUC with DeLong 95% CI.",
                     "Current infection defined as T_last_Pv == 0."),
    x = NULL, y = "10-fold CV AUC"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "bottom",
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(angle = 20, hjust = 1, size = 8.5),
    strip.text = element_text(face = "bold", size = 10.5),
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(colour = "gray30", size = 9.5, margin = margin(b = 8))
  )

ggsave(file.path(FIG_DIR, "fixed_panel_benchmark_full_vs_noactive.png"),
       p, width = 15, height = 8.5, dpi = 300)
message("Saved: ", FIG_DIR, "/fixed_panel_benchmark_full_vs_noactive.png")

# ------------------------------------------------------------------------------
# Specificity on the never-exposed malaria-naive controls (trained on pooled endemic)
# ------------------------------------------------------------------------------
ctrl_rows <- list()
for (sc in names(scenarios)) {
  dat <- scenarios[[sc]]
  for (mk in names(models)) {
    for (pn in names(panels)) {
      d_train <- get_cohort_df(dat, w_feats, "pooled",  feats = panels[[pn]])
      d_ctrl  <- get_cohort_df(dat, w_feats, "control", feats = panels[[pn]])
      r <- eval_transfer(d_train, d_ctrl, panels[[pn]], model_type = mk)
      ctrl_rows[[length(ctrl_rows) + 1]] <- data.frame(
        scenario = sc, model = models[[mk]], panel = pn,
        n_controls = r$n,
        specificity = r$spec,
        false_positives = round((1 - r$spec) * r$n),
        stringsAsFactors = FALSE
      )
    }
  }
}
ctrl <- bind_rows(ctrl_rows)
write_csv(ctrl, file.path(CSV_DIR, "control_specificity_full_vs_noactive.csv"))
message("Saved: ", CSV_DIR, "/control_specificity_full_vs_noactive.csv")
message("\n--- Malaria-naive control specificity (cut-off 0.50) ---")
print(as.data.frame(ctrl))

message("\n01_fixed_panel_benchmark.R finished.")
