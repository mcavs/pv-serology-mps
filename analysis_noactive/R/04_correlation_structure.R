# ==============================================================================
# 04_correlation_structure.R
# Antibody correlation structure (meeting action item, 4 Dec 2026).
#
# Purpose: explain *why* the 3rd and 4th slots of an MPS panel are
# interchangeable. If the antibodies that substitute for each other sit in the
# same correlation cluster, the Rashomon effect reported in FINDINGS.md section 4
# has a concrete biological/assay-level explanation, and the paper can present a
# substitution map rather than a single "optimal" panel.
#
# Primary analysis is on the NOACTIVE arm (pooled endemic cohorts), which is the
# arm the paper is built on; the FULL arm is computed as a sensitivity check.
#
# Run from the project root:
#   Rscript analysis_noactive/R/04_correlation_structure.R
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2); library(pROC)
})

CSV_DIR <- "analysis_noactive/output/csv"
FIG_DIR <- "analysis_noactive/output/figures"
dir.create(CSV_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

K_CLUST <- 6                      # cut height for the antibody dendrogram
w_feats <- readRDS("analysis_noactive/data/w_features.rds")

scenarios <- list(
  FULL     = readRDS("analysis_noactive/data/data_full.rds"),
  NOACTIVE = readRDS("analysis_noactive/data/data_noactive.rds")
)

PANELS <- list(
  "Longley 8" = c("W50","W01","W30","W47","W02","W08","W58","W39"),
  "MPS global 4" = c("W50","W11","W36","W01")
)

# Spearman, pairwise-complete: WxA-WxE are missing for whole cohorts, and
# dropping those rows would discard most of the data for no gain.
cor_mat <- function(dat) {
  m <- as.matrix(dat[dat$cohort != "control", w_feats])
  stats::cor(m, method = "spearman", use = "pairwise.complete.obs")
}

cors <- lapply(scenarios, cor_mat)
C <- cors$NOACTIVE

# ------------------------------------------------------------------------------
# (a) Clustering
# ------------------------------------------------------------------------------
d_dist <- as.dist(1 - C)
hc     <- hclust(d_dist, method = "average")
ord    <- hc$labels[hc$order]
cl     <- cutree(hc, k = K_CLUST)

# number clusters left-to-right along the dendrogram, so the table reads in the
# same order as the heat map
cl <- setNames(match(cl, unique(cl[ord])), names(cl))

# ------------------------------------------------------------------------------
# (b) Per-antibody annotation: cluster, selection share, univariate AUC
# ------------------------------------------------------------------------------
ab_freq <- read_csv(file.path(CSV_DIR, "antibody_selection_frequency.csv"),
                    show_col_types = FALSE) %>%
  filter(scenario == "NOACTIVE") %>%
  select(antibody, times_selected, pct_of_slots)

d_pool <- scenarios$NOACTIVE %>% filter(cohort != "control")
uni_auc <- vapply(w_feats, function(f) {
  ok <- !is.na(d_pool[[f]])
  if (sum(ok) < 50 || length(unique(d_pool$target[ok])) < 2) return(NA_real_)
  as.numeric(pROC::auc(pROC::roc(d_pool$target[ok], d_pool[[f]][ok],
                                 quiet = TRUE, direction = "<")))
}, numeric(1))

ann <- tibble(
  antibody = w_feats,
  cluster  = cl[w_feats],
  uni_auc  = round(uni_auc[w_feats], 4),
  cor_W50  = round(C["W50", w_feats], 3),
  cor_W01  = round(C["W01", w_feats], 3),
  in_longley = w_feats %in% PANELS[["Longley 8"]],
  in_mps4    = w_feats %in% PANELS[["MPS global 4"]]
) %>%
  left_join(ab_freq, by = "antibody") %>%
  mutate(times_selected = coalesce(times_selected, 0L),
         pct_of_slots   = coalesce(pct_of_slots, 0)) %>%
  arrange(cluster, desc(pct_of_slots))

write_csv(ann, file.path(CSV_DIR, "antibody_cluster_annotation.csv"))

# cluster-level summary: does MPS draw repeatedly from the same cluster?
cl_summ <- ann %>%
  group_by(cluster) %>%
  summarise(
    n_antibodies   = n(),
    members        = paste(antibody, collapse = " "),
    mean_within_cor = round(mean(C[antibody, antibody][
                          upper.tri(C[antibody, antibody])]), 3),
    median_uni_auc = round(median(uni_auc, na.rm = TRUE), 3),
    pct_of_slots   = round(sum(pct_of_slots), 1),
    top_selected   = paste(head(antibody[order(-pct_of_slots)], 3), collapse = " "),
    .groups = "drop"
  )
write_csv(cl_summ, file.path(CSV_DIR, "antibody_cluster_summary.csv"))

# ------------------------------------------------------------------------------
# (c) Heat map, ordered by the dendrogram
# ------------------------------------------------------------------------------
long <- as.data.frame(as.table(C)) %>%
  setNames(c("a", "b", "rho")) %>%
  mutate(a = factor(a, levels = ord), b = factor(b, levels = rev(ord)))

# cluster boundaries in plotting coordinates
bnd <- cumsum(rle(cl[ord])$lengths)
bnd <- head(bnd, -1) + 0.5

lab_col <- ifelse(ord %in% PANELS[["MPS global 4"]], "#cb181d",
           ifelse(ord %in% PANELS[["Longley 8"]],   "#2171b5", "gray35"))
lab_face <- ifelse(ord %in% c(PANELS[[1]], PANELS[[2]]), "bold", "plain")

p_heat <- ggplot(long, aes(a, b, fill = rho)) +
  geom_tile() +
  geom_vline(xintercept = bnd, colour = "white", linewidth = 0.6) +
  geom_hline(yintercept = length(ord) - bnd + 1, colour = "white", linewidth = 0.6) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       midpoint = 0, limits = c(-1, 1),
                       name = expression(Spearman~rho)) +
  coord_fixed() +
  labs(
    title = "Antibody correlation structure (pooled endemic cohorts, current infections excluded)",
    subtitle = paste0("Average-linkage clustering on 1 - rho; white lines mark the ",
                      K_CLUST, " clusters.\nRed labels: MPS 4-protein panel.  ",
                      "Blue labels: remaining Longley 8-protein panel members."),
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6,
                               colour = lab_col, face = lab_face),
    axis.text.y = element_text(size = 6, colour = rev(lab_col),
                               face = rev(lab_face)),
    panel.grid = element_blank(),
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(colour = "gray30", size = 8.5)
  )

ggsave(file.path(FIG_DIR, "antibody_correlation_heatmap.png"),
       p_heat, width = 12, height = 11, dpi = 300)

# dendrogram alone, for the supplement
png(file.path(FIG_DIR, "antibody_dendrogram.png"), width = 2400, height = 1100, res = 200)
op <- par(mar = c(5, 4, 3, 1))
plot(hc, hang = -1, cex = 0.55, main = "Antibody dendrogram (1 - Spearman rho, average linkage)",
     xlab = "", sub = "")
rect.hclust(hc, k = K_CLUST, border = "#cb181d")
par(op); dev.off()

# ------------------------------------------------------------------------------
# (d) The substitution question: what replaces the non-core slots?
#     For every antibody ever selected, list its nearest neighbours - these are
#     the candidates a lab could swap in if an antigen is unavailable.
# ------------------------------------------------------------------------------
selected <- ann %>% filter(times_selected > 0) %>% pull(antibody)
subs <- lapply(selected, function(f) {
  v <- sort(C[f, setdiff(w_feats, f)], decreasing = TRUE)
  tibble(antibody = f, cluster = cl[[f]],
         pct_of_slots = ann$pct_of_slots[match(f, ann$antibody)],
         nn1 = names(v)[1], rho1 = round(v[[1]], 3),
         nn2 = names(v)[2], rho2 = round(v[[2]], 3),
         nn3 = names(v)[3], rho3 = round(v[[3]], 3))
}) %>% bind_rows() %>% arrange(desc(pct_of_slots))
write_csv(subs, file.path(CSV_DIR, "antibody_substitution_map.csv"))

# ------------------------------------------------------------------------------
# (e) Sensitivity: is the structure the same with current infections included?
# ------------------------------------------------------------------------------
same <- cor(as.vector(cors$FULL[w_feats, w_feats]),
            as.vector(cors$NOACTIVE[w_feats, w_feats]), use = "complete.obs")

# ------------------------------------------------------------------------------
message("\n--- Cluster summary (NOACTIVE) ---")
print(as.data.frame(cl_summ %>% select(-members)))
message("\n--- Panel members and their clusters ---")
print(as.data.frame(ann %>% filter(in_longley | in_mps4) %>%
                      select(antibody, cluster, pct_of_slots, uni_auc, cor_W50, cor_W01)))
message(sprintf("\nFULL vs NOACTIVE correlation matrices agree: r = %.4f", same))
message(sprintf("Mean |rho| among the 65 antibodies: %.3f",
                mean(abs(C[upper.tri(C)]), na.rm = TRUE)))
message("\nSaved 2 figures and 3 tables.")

# ==============================================================================
# (f) The meeting's actual question (N. Sepulveda, 4 Dec 2026, 00:31:00):
#     "are the four antibodies our model selects highly correlated with the ones
#      in the published panel, or do they provide distinct information?"
#
#     Asked of the WHOLE equivalence class, not of one representative panel.
#     Reporting a single 4 x 8 block would reintroduce exactly the false
#     uniqueness that MPS exists to expose: `W50 + W11 + W36 + W01` is one of
#     208 discovered paths, not the panel.
#
#     Distance from the published panel is measured for an antibody f as
#         d(f) = max over the 8 Longley proteins of rho(f, .)
#     i.e. how well the best single published protein stands in for f. A
#     protein that is itself in the panel has d = 1 by definition and is
#     reported separately.
# ==============================================================================
lon8 <- PANELS[["Longley 8"]]

d_to_longley <- function(f) {
  if (f %in% lon8) return(1)
  max(C[f, lon8], na.rm = TRUE)
}
closest_longley <- function(f) {
  if (f %in% lon8) return(f)
  lon8[which.max(C[f, lon8])]
}

# ------------------------------------------------------------------------------
# (f1) Antibody level, over every antibody MPS ever selects
# ------------------------------------------------------------------------------
ab_dist <- ann %>%
  filter(times_selected > 0) %>%
  mutate(
    in_longley  = antibody %in% lon8,
    max_rho     = round(vapply(antibody, d_to_longley, numeric(1)), 3),
    closest     = vapply(antibody, closest_longley, character(1)),
    mean_rho    = round(vapply(antibody,
                    function(f) mean(C[f, setdiff(lon8, f)], na.rm = TRUE),
                    numeric(1)), 3)
  ) %>%
  select(antibody, cluster, times_selected, pct_of_slots, uni_auc,
         in_longley, max_rho, closest, mean_rho) %>%
  arrange(desc(pct_of_slots))

write_csv(ab_dist, file.path(CSV_DIR, "antibody_distance_to_longley8.csv"))

# share of all selected panel slots that the published panel can stand in for
slot_w <- ab_dist$pct_of_slots / sum(ab_dist$pct_of_slots)
share_in_panel <- round(100 * sum(slot_w[ab_dist$in_longley]), 1)
share_covered  <- round(100 * sum(slot_w[!ab_dist$in_longley & ab_dist$max_rho >= 0.70]), 1)
share_distinct <- round(100 * sum(slot_w[!ab_dist$in_longley & ab_dist$max_rho <  0.70]), 1)

# ------------------------------------------------------------------------------
# (f2) Path level: all 208 paths, how far each sits from the published panel
# ------------------------------------------------------------------------------
path_files <- list.files(CSV_DIR, pattern = "_step4_cv_results\\.csv$", full.names = TRUE)
paths <- bind_rows(lapply(path_files, read_csv, show_col_types = FALSE))

step_cols <- grep("^Step_", names(paths), value = TRUE)
paths_long <- paths %>%
  mutate(.row = row_number()) %>%
  select(.row, scenario, cohort, model, auc, all_of(step_cols)) %>%
  pivot_longer(all_of(step_cols), values_to = "antibody") %>%
  filter(!is.na(antibody))

path_dist <- paths_long %>%
  mutate(in_longley = antibody %in% lon8,
         max_rho    = vapply(antibody, d_to_longley, numeric(1))) %>%
  group_by(.row, scenario, cohort, model, auc) %>%
  summarise(
    panel          = paste(antibody, collapse = " + "),
    n_from_longley = sum(in_longley),
    mean_max_rho   = round(mean(max_rho), 3),
    min_max_rho    = round(min(max_rho), 3),
    .groups = "drop"
  ) %>%
  arrange(desc(auc))

write_csv(path_dist, file.path(CSV_DIR, "path_distance_to_longley8.csv"))

overlap_tbl <- path_dist %>%
  count(scenario, n_from_longley, name = "n_paths") %>%
  group_by(scenario) %>%
  mutate(pct = round(100 * n_paths / sum(n_paths), 1)) %>%
  ungroup()
write_csv(overlap_tbl, file.path(CSV_DIR, "path_overlap_with_longley8.csv"))

# Does moving away from the published panel cost accuracy? Tested within
# cohort x model x arm, because AUC is not comparable across those strata.
cor_within <- path_dist %>%
  group_by(scenario, cohort, model) %>%
  filter(n() >= 5, sd(mean_max_rho) > 0) %>%
  summarise(rho_auc = cor(mean_max_rho, auc, method = "spearman"),
            n_paths = n(), .groups = "drop")

# ------------------------------------------------------------------------------
# (f3) Figures
# ------------------------------------------------------------------------------
p_ab_dist <- ab_dist %>%
  filter(pct_of_slots > 0.4) %>%
  mutate(antibody = factor(antibody, levels = rev(antibody)),
         grp = ifelse(in_longley, "In the published panel",
               ifelse(max_rho >= 0.70, "Substitutable (max rho >= 0.70)",
                                       "Distinct (max rho < 0.70)"))) %>%
  ggplot(aes(x = antibody, y = max_rho, fill = grp)) +
  geom_col(width = 0.72) +
  geom_hline(yintercept = 0.70, linetype = "dashed", colour = "gray35") +
  geom_text(aes(label = sprintf("%.0f%%", pct_of_slots)),
            hjust = -0.25, size = 2.9, colour = "gray25") +
  coord_flip(ylim = c(0, 1.08)) +
  scale_fill_manual(values = c("In the published panel" = "#2171b5",
                               "Substitutable (max rho >= 0.70)" = "#9ecae1",
                               "Distinct (max rho < 0.70)" = "#cb181d"), name = NULL) +
  labs(
    title = "Can the published eight proteins stand in for what MPS selects?",
    subtitle = paste0(
      "Every antibody taking more than 0.4 % of panel slots across all ",
      nrow(paths), " discovered paths.\n",
      "Bar = highest Spearman correlation with any of the Longley et al. ",
      "eight proteins. Label = share of all slots."),
    x = NULL, y = expression(max~rho~to~the~published~panel)
  ) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.major.y = element_blank(),
        plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(colour = "gray30", size = 8.5))

ggsave(file.path(FIG_DIR, "antibody_distance_to_longley8.png"),
       p_ab_dist, width = 9, height = 7.5, dpi = 300)

p_path <- path_dist %>%
  mutate(scenario = factor(scenario, levels = c("FULL", "NOACTIVE"),
           labels = c("All participants", "Current infections excluded"))) %>%
  ggplot(aes(x = mean_max_rho, y = auc, colour = factor(n_from_longley))) +
  geom_point(alpha = 0.75, size = 1.9) +
  facet_wrap(~ scenario) +
  scale_colour_brewer(palette = "YlGnBu", direction = 1,
                      name = "Proteins shared\nwith Longley 8") +
  labs(
    title = "Most paths rely on antibodies the published panel cannot replace",
    subtitle = paste0("One point per discovered path (", nrow(path_dist),
      " in total). x = mean, over the path's four antibodies, of the highest\n",
      "correlation with any published protein. Within cohort x model x arm the ",
      "rank correlation between\nthat closeness and AUC is inconsistent ",
      "(median +0.24, range -0.71 to +0.83, 6-16 paths per stratum), so these ",
      "data neither\nshow nor rule out a cost to moving away from the ",
      "published panel. AUC is not comparable across cohorts or models."),
    x = "Mean closeness to the published panel", y = "10-fold CV AUC"
  ) +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(colour = "gray30", size = 8.5),
        strip.text = element_text(face = "bold"))

ggsave(file.path(FIG_DIR, "path_distance_to_longley8.png"),
       p_path, width = 10, height = 5, dpi = 300)

# ------------------------------------------------------------------------------
message("\n--- Slots the published panel accounts for (weighted by selection) ---")
message(sprintf("  already in the panel          : %5.1f %%", share_in_panel))
message(sprintf("  substitutable, max rho >= 0.70: %5.1f %%", share_covered))
message(sprintf("  distinct,      max rho <  0.70: %5.1f %%", share_distinct))

message("\n--- Most-selected antibodies vs the published panel ---")
print(as.data.frame(head(ab_dist, 12)))

message("\n--- How many of a path's 4 proteins come from the published 8 ---")
print(as.data.frame(overlap_tbl))

message("\n--- Spearman cor(closeness to Longley, AUC), within cohort x model ---")
print(as.data.frame(cor_within))
message(sprintf("  median across strata: %+.3f", median(cor_within$rho_auc, na.rm = TRUE)))
