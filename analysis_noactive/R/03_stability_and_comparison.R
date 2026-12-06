# ==============================================================================
# 03_stability_and_comparison.R
# Summarises the MPS re-discovery of 02_mps_noactive.R:
#   (a) how often each antibody is selected across ALL discovered paths
#   (b) how stable the root antibody is
#   (c) FULL vs NOACTIVE change in best-path AUC
#
# Motivation: the best 4-protein panel differs between arms and between seeds,
# while the leading antibodies do not. Quantifying that distinction is more
# informative than reporting a single "winning" panel.
#
# Run from the project root:
#   Rscript analysis_noactive/R/03_stability_and_comparison.R
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2)
})

CSV_DIR <- "analysis_noactive/output/csv"
FIG_DIR <- "analysis_noactive/output/figures"

files <- list.files(CSV_DIR, pattern = "_step4_cv_results\\.csv$", full.names = TRUE)
stopifnot(length(files) > 0)
all_paths <- bind_rows(lapply(files, read_csv, show_col_types = FALSE))

arm_levels <- c("FULL", "NOACTIVE")
arm_labels <- c("All participants", "Current infections excluded")

# ------------------------------------------------------------------------------
# (a) Antibody selection frequency across every path found
# ------------------------------------------------------------------------------
ab_freq <- all_paths %>%
  select(scenario, starts_with("Step_")) %>%
  pivot_longer(-scenario, values_to = "antibody") %>%
  filter(!is.na(antibody)) %>%
  count(scenario, antibody, name = "times_selected") %>%
  group_by(scenario) %>%
  mutate(pct_of_slots = round(100 * times_selected / sum(times_selected), 2)) %>%
  arrange(scenario, desc(times_selected)) %>%
  ungroup()

write_csv(ab_freq, file.path(CSV_DIR, "antibody_selection_frequency.csv"))

top_ab <- ab_freq %>%
  group_by(scenario) %>% slice_max(times_selected, n = 15, with_ties = FALSE) %>% ungroup()

order_ab <- ab_freq %>% group_by(antibody) %>%
  summarise(tot = sum(times_selected), .groups = "drop") %>% arrange(desc(tot))

p_ab <- top_ab %>%
  mutate(antibody = factor(antibody, levels = rev(order_ab$antibody)),
         scenario = factor(scenario, levels = arm_levels, labels = arm_labels)) %>%
  ggplot(aes(x = antibody, y = pct_of_slots, fill = scenario)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  coord_flip() +
  scale_fill_manual(values = c("All participants" = "#4292c6",
                               "Current infections excluded" = "#cb181d"), name = NULL) +
  labs(
    title = "Only W50 and W01 are consistently selected",
    subtitle = paste0("Share of all panel slots across every path discovered by MPS ",
                      "(depth 4; 3 model families x 4 cohorts).\n",
                      nrow(all_paths), " paths in total; ",
                      n_distinct(ab_freq$antibody),
                      " different antibodies appear at least once."),
    x = NULL, y = "% of all selected panel slots"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        panel.grid.major.y = element_blank(),
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(colour = "gray30", size = 9))

ggsave(file.path(FIG_DIR, "antibody_selection_frequency.png"),
       p_ab, width = 9, height = 7, dpi = 300)

# ------------------------------------------------------------------------------
# (b) Root antibody stability
# ------------------------------------------------------------------------------
root_tbl <- all_paths %>%
  count(scenario, Step_1, name = "n_paths") %>%
  group_by(scenario) %>%
  mutate(pct = round(100 * n_paths / sum(n_paths), 1)) %>%
  arrange(scenario, desc(n_paths)) %>% ungroup()
write_csv(root_tbl, file.path(CSV_DIR, "root_antibody_stability.csv"))

# ------------------------------------------------------------------------------
# (c) FULL vs NOACTIVE on the best path per cohort x model
# ------------------------------------------------------------------------------
summ <- read_csv(file.path(CSV_DIR, "mps_summary_full_vs_noactive.csv"),
                 show_col_types = FALSE)

model_lab <- c(lr = "Logistic Regression", tree = "Decision Tree", rf = "Random Forest")

delta <- summ %>%
  select(cohort, model, scenario, best_panel, auc, auc_lo95, auc_hi95) %>%
  pivot_wider(names_from = scenario,
              values_from = c(best_panel, auc, auc_lo95, auc_hi95)) %>%
  mutate(
    model      = model_lab[model],
    delta_auc  = round(auc_NOACTIVE - auc_FULL, 4),
    panel_identical = best_panel_FULL == best_panel_NOACTIVE,
    shared_proteins = mapply(function(a, b)
        length(intersect(strsplit(a, " \\+ ")[[1]], strsplit(b, " \\+ ")[[1]])),
        best_panel_FULL, best_panel_NOACTIVE)
  ) %>%
  arrange(model, cohort)

write_csv(delta, file.path(CSV_DIR, "mps_best_path_delta.csv"))

p_delta <- summ %>%
  mutate(model = factor(model_lab[model], levels = unname(model_lab)),
         scenario = factor(scenario, levels = arm_levels, labels = arm_labels)) %>%
  ggplot(aes(x = cohort, y = auc, fill = scenario)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  geom_errorbar(aes(ymin = auc_lo95, ymax = auc_hi95),
                position = position_dodge(width = 0.78),
                width = 0.18, linewidth = 0.45, colour = "gray25") +
  geom_text(aes(label = sprintf("%.3f", auc)),
            position = position_dodge(width = 0.78), vjust = -0.6,
            size = 2.9, fontface = "bold") +
  facet_wrap(~ model, nrow = 1) +
  scale_fill_manual(values = c("All participants" = "#4292c6",
                               "Current infections excluded" = "#cb181d"), name = NULL) +
  coord_cartesian(ylim = c(0.5, 1.0)) +
  labs(
    title = "Best MPS-discovered 4-antibody panel, before and after excluding current infections",
    subtitle = paste("10-fold CV AUC with DeLong 95% CI. Note: panels are selected and scored on the",
                     "same cohort, so absolute values are optimistic."),
    x = NULL, y = "10-fold CV AUC"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        panel.grid.major.x = element_blank(),
        axis.text.x = element_text(angle = 18, hjust = 1, size = 8.5),
        strip.text = element_text(face = "bold", size = 11),
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(colour = "gray30", size = 9))

ggsave(file.path(FIG_DIR, "mps_best_path_full_vs_noactive.png"),
       p_delta, width = 14, height = 6.5, dpi = 300)

# ------------------------------------------------------------------------------
message("\n--- Root antibody ---")
print(as.data.frame(root_tbl %>% group_by(scenario) %>% slice_head(n = 4)))
message("\n--- Best-path overlap between arms ---")
print(as.data.frame(delta %>% select(cohort, model, delta_auc,
                                     panel_identical, shared_proteins)))
message("\nSaved 2 figures and 4 tables.")
