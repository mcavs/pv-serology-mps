# ==============================================================================
# 01_data_prep.R
# Prepares Plasmodium vivax cohort data for Model Path Selection (MPS)
# Collaborators: Mustafa Cavus & Nuno Sepulveda
# ==============================================================================

library(readr)
library(dplyr)

message("Loading raw datasets from datasets/ ...")

cohort_files <- list(
  brazil   = "datasets/brazil_ab_epi_data.csv",
  thailand = "datasets/thailand_ab_epi_data.csv",
  solomon  = "datasets/solomon_ab_epi_data.csv",
  control  = "datasets/control_ab_epi_data.csv"
)

cohort_data_list <- list()

for (cohort_name in names(cohort_files)) {
  filepath <- cohort_files[[cohort_name]]
  df <- read_csv(filepath, show_col_types = FALSE)
  
  if ("sampleid" %in% colnames(df)) {
    df <- df %>% mutate(sampleid = as.character(sampleid))
  }
  
  # Target definition: 1 if T_last_Pv < 270 (infection within last 9 months), 0 otherwise (including NA)
  if ("T_last_Pv" %in% colnames(df)) {
    df <- df %>%
      mutate(target = if_else(!is.na(T_last_Pv) & T_last_Pv < 270, 1L, 0L))
  } else {
    # French controls have never been exposed to malaria -> target is 0
    df <- df %>%
      mutate(target = 0L)
  }
  
  df <- df %>%
    mutate(cohort = cohort_name)
  
  cohort_data_list[[cohort_name]] <- df
}

# Identify antibody features starting with 'W'
w_features <- names(cohort_data_list$brazil) %>%
  grep("^W", ., value = TRUE)

message("Identified ", length(w_features), " antibody features starting with 'W'.")

# Ensure all cohorts have the exact same W features
for (c_name in names(cohort_data_list)) {
  c_w <- names(cohort_data_list[[c_name]]) %>% grep("^W", ., value = TRUE)
  diff_w <- setdiff(w_features, c_w)
  if (length(diff_w) > 0) {
    stop("Mismatch in W features for cohort: ", c_name)
  }
}

# Combine into a single standardized data frame
clean_cohorts <- lapply(names(cohort_data_list), function(c_name) {
  df <- cohort_data_list[[c_name]]
  cols_to_keep <- c("sampleid", "cohort", "target", "T_last_Pv", w_features)
  # keep any metadata if present, but standardizing:
  existing_cols <- intersect(cols_to_keep, colnames(df))
  df %>% select(all_of(existing_cols))
})

data_combined <- bind_rows(clean_cohorts)

# Summary of target by cohort
summary_tbl <- data_combined %>%
  group_by(cohort) %>%
  summarise(
    total_samples = n(),
    target_pos = sum(target == 1),
    target_neg = sum(target == 0),
    pos_rate_pct = round(100 * mean(target == 1), 2)
  )

message("Cohort summary:")
print(as.data.frame(summary_tbl))

# Save processed data
saveRDS(cohort_data_list, "data_clean/cohort_data_list.rds")
saveRDS(data_combined, "data_clean/data_combined.rds")
saveRDS(w_features, "data_clean/w_features.rds")

message("Processed data successfully saved to 'data_clean/' directory.")
