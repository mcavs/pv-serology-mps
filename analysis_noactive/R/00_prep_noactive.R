# ==============================================================================
# 00_prep_noactive.R
# Builds the two analysis datasets used throughout analysis_noactive/:
#   (A) FULL      : all participants (replicates the original analysis)
#   (B) NOACTIVE  : participants with a CURRENT infection removed
#
# Current infection is defined as T_last_Pv == 0 (agreed with N. Sepulveda,
# meeting of 4 Dec 2026). Rationale: individuals who are infected at the time of
# sampling are trivially detectable with a standard diagnostic test, so they
# inflate the apparent value of a serological panel whose purpose is to detect
# RECENT (past) exposure.
#
# Run from the project root:  Rscript analysis_noactive/R/00_prep_noactive.R
# ==============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

OUT_DIR <- "analysis_noactive/data"
CSV_DIR <- "analysis_noactive/output/csv"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(CSV_DIR, showWarnings = FALSE, recursive = TRUE)

cohort_files <- list(
  brazil   = "datasets/brazil_ab_epi_data.csv",
  solomon  = "datasets/solomon_ab_epi_data.csv",
  thailand = "datasets/thailand_ab_epi_data.csv",
  control  = "datasets/control_ab_epi_data.csv"
)

raw_list <- list()
for (nm in names(cohort_files)) {
  df <- read_csv(cohort_files[[nm]], show_col_types = FALSE)

  if ("sampleid" %in% names(df)) df <- df %>% mutate(sampleid = as.character(sampleid))

  if ("T_last_Pv" %in% names(df)) {
    df <- df %>%
      mutate(
        target        = if_else(!is.na(T_last_Pv) & T_last_Pv < 270, 1L, 0L),
        active_now    = !is.na(T_last_Pv) & T_last_Pv == 0
      )
  } else {
    # Malaria-naive controls: never exposed to malaria parasites
    df <- df %>% mutate(T_last_Pv = NA_real_, target = 0L, active_now = FALSE)
  }

  raw_list[[nm]] <- df %>% mutate(cohort = nm)
}

w_features <- grep("^W", names(raw_list$brazil), value = TRUE)
message("Antibody features found: ", length(w_features))

for (nm in names(raw_list)) {
  miss <- setdiff(w_features, grep("^W", names(raw_list[[nm]]), value = TRUE))
  if (length(miss) > 0) stop("Cohort '", nm, "' is missing antibody columns: ",
                             paste(miss, collapse = ", "))
}

keep_cols <- c("sampleid", "cohort", "target", "T_last_Pv", "active_now", w_features)
data_full <- bind_rows(lapply(raw_list, function(d) d %>% select(any_of(keep_cols))))

data_noactive <- data_full %>% filter(!active_now)

# ------------------------------------------------------------------------------
# Exclusion audit: exactly what the removal costs us, per cohort
# ------------------------------------------------------------------------------
audit <- data_full %>%
  group_by(cohort) %>%
  summarise(
    n_full          = n(),
    pos_full        = sum(target == 1L),
    active_removed  = sum(active_now),
    n_noactive      = sum(!active_now),
    pos_noactive    = sum(target == 1L & !active_now),
    pos_rate_full     = round(100 * mean(target == 1L), 2),
    pos_rate_noactive = round(100 * mean(target[!active_now] == 1L), 2),
    pct_of_pos_removed = round(100 * sum(active_now & target == 1L) /
                                 pmax(sum(target == 1L), 1), 2),
    .groups = "drop"
  )

pooled <- data_full %>% filter(cohort != "control")
audit_pooled <- tibble(
  cohort = "pooled (3 endemic)",
  n_full = nrow(pooled),
  pos_full = sum(pooled$target == 1L),
  active_removed = sum(pooled$active_now),
  n_noactive = sum(!pooled$active_now),
  pos_noactive = sum(pooled$target == 1L & !pooled$active_now),
  pos_rate_full = round(100 * mean(pooled$target == 1L), 2),
  pos_rate_noactive = round(100 * mean(pooled$target[!pooled$active_now] == 1L), 2),
  pct_of_pos_removed = round(100 * sum(pooled$active_now & pooled$target == 1L) /
                               sum(pooled$target == 1L), 2)
)

audit <- bind_rows(audit, audit_pooled)

message("\n--- Exclusion audit (T_last_Pv == 0 removed) ---")
print(as.data.frame(audit))

write_csv(audit, file.path(CSV_DIR, "exclusion_audit.csv"))
saveRDS(data_full,     file.path(OUT_DIR, "data_full.rds"))
saveRDS(data_noactive, file.path(OUT_DIR, "data_noactive.rds"))
saveRDS(w_features,    file.path(OUT_DIR, "w_features.rds"))

message("\nSaved: ", OUT_DIR, "/{data_full,data_noactive,w_features}.rds")
message("Saved: ", CSV_DIR, "/exclusion_audit.csv")
