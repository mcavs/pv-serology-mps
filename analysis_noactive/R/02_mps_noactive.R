# ==============================================================================
# 02_mps_noactive.R
# Re-runs the full depth-4 Model Path Selection discovery in BOTH arms:
#   FULL      = all participants
#   NOACTIVE  = participants with a current infection (T_last_Pv == 0) removed
#
# Both arms use identical code, parameters and seeds, so any difference is
# attributable to the exclusion rather than to an implementation change.
# Depth is fixed at 4, the panel size agreed as optimal in earlier work.
#
# Runtime is long (random forest dominates). Run detached:
#   nohup Rscript analysis_noactive/R/02_mps_noactive.R \
#       > analysis_noactive/logs/02_mps_noactive.log 2>&1 &
# ==============================================================================

source("analysis_noactive/R/mps_engine.R")
suppressPackageStartupMessages(library(readr))

CSV_DIR <- "analysis_noactive/output/csv"
dir.create(CSV_DIR, showWarnings = FALSE, recursive = TRUE)

DEPTH      <- 4
B_BOOT     <- 15
PSTAR      <- 0.50
MAX_BRANCH <- 2
SEED_RUN   <- 2026

w_feats <- readRDS("analysis_noactive/data/w_features.rds")
scenarios <- list(
  FULL     = readRDS("analysis_noactive/data/data_full.rds"),
  NOACTIVE = readRDS("analysis_noactive/data/data_noactive.rds")
)

cohorts <- c(brazil = "Brazil", solomon = "Solomon Islands",
             thailand = "Thailand", pooled = "Pooled (3 endemic)")
models  <- c(lr = "glm", tree = "tree", rf = "rf")

summary_rows <- list()

for (sc in names(scenarios)) {
  dat <- scenarios[[sc]]

  for (ck in names(cohorts)) {
    # Candidate pool is all 65 antibodies, so complete cases are taken over all
    # 65 here (matching the original analysis). This drops 106 Solomon records
    # that are missing every assay.
    d <- get_cohort_df(dat, w_feats, ck)
    message(sprintf("\n=== %s | %s | n=%d, positives=%d ===",
                    sc, cohorts[[ck]], nrow(d), sum(d$target == 1)))

    for (mk in names(models)) {
      t0 <- Sys.time()
      set.seed(SEED_RUN)                      # identical search seed in both arms
      paths <- run_mps(d, "target", w_feats, model_type = models[[mk]],
                       max_depth = DEPTH, B = B_BOOT,
                       Pstar = PSTAR, max_branch = MAX_BRANCH)
      res <- eval_cv(d, "target", paths, model_type = models[[mk]])
      res$scenario <- sc
      res$cohort   <- cohorts[[ck]]
      res$model    <- mk

      f <- sprintf("%s/%s_%s_%s_step%d_cv_results.csv",
                   CSV_DIR, tolower(sc), ck, mk, DEPTH)
      write_csv(res, f)

      mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
      message(sprintf("  %-4s : %2d paths | best AUC %.4f [%.4f-%.4f] | %s | %s min",
                      mk, nrow(res), res$auc[1], res$auc_lo95[1], res$auc_hi95[1],
                      res$features[1], mins))

      summary_rows[[length(summary_rows) + 1]] <- data.frame(
        scenario = sc, cohort = cohorts[[ck]], cohort_key = ck, model = mk,
        n = nrow(d), n_pos = sum(d$target == 1),
        n_paths = nrow(res),
        best_panel = res$features[1],
        auc = res$auc[1], auc_lo95 = res$auc_lo95[1], auc_hi95 = res$auc_hi95[1],
        sensitivity = res$sensitivity[1], specificity = res$specificity[1],
        root_antibody = res$Step_1[1],
        runtime_min = mins,
        stringsAsFactors = FALSE
      )

      # checkpoint after every model, so a crash never loses finished work
      write_csv(bind_rows(summary_rows),
                file.path(CSV_DIR, "mps_summary_full_vs_noactive.csv"))
    }
  }
}

message("\nSaved summary: ", CSV_DIR, "/mps_summary_full_vs_noactive.csv")
message("02_mps_noactive.R finished.")
