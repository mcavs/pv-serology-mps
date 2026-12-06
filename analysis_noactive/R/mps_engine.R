# ==============================================================================
# mps_engine.R  --  shared helpers, sourced by the analysis scripts
#
# Contains the Model Path Selection search, the 10-fold CV evaluator, and a
# fixed-panel evaluator. Deliberately kept identical to the engine used for the
# published (full-data) results in ../R/10_run_mps_step4_and_step5.R, so that
# the FULL vs NOACTIVE comparison isolates the effect of the exclusion and not
# a change of code.
#
# IMPORTANT CAVEAT (document this in the manuscript):
# Paths are selected on the whole cohort and then scored by 10-fold CV on that
# same cohort. This is NOT nested CV, so the reported AUCs are optimistic in
# absolute terms. They remain usable for FULL vs NOACTIVE comparison because
# the same optimism applies to both arms.
# ==============================================================================

suppressPackageStartupMessages({
  library(rpart)
  library(randomForest)
  library(dplyr)
  library(pROC)
})

SEED_CV <- 42

# ------------------------------------------------------------------------------
# Fit a model and return in-sample / OOB probabilities used during the search
# ------------------------------------------------------------------------------
.search_auc <- function(d, target_col, feats, model_type) {
  form <- as.formula(paste(target_col, "~", paste(feats, collapse = " + ")))

  if (model_type == "glm") {
    fit  <- suppressWarnings(glm(form, data = d, family = binomial))
    pred <- suppressWarnings(predict(fit, newdata = d, type = "response"))
    y    <- as.numeric(as.character(d[[target_col]]))
    return(as.numeric(pROC::auc(suppressMessages(pROC::roc(y, pred, quiet = TRUE)))))
  }

  if (model_type == "tree") {
    fit <- suppressWarnings(rpart::rpart(form, data = d, method = "class",
             control = rpart.control(cp = 0.01, minsplit = 12)))
    pp  <- suppressWarnings(predict(fit, newdata = d, type = "prob"))
    prob <- if (is.matrix(pp) && "1" %in% colnames(pp)) pp[, "1"] else pp[, 2]
    y    <- as.numeric(as.character(d[[target_col]]))
    return(as.numeric(pROC::auc(suppressMessages(pROC::roc(y, prob, quiet = TRUE)))))
  }

  # random forest: scored on out-of-bag votes, with balanced stratified sampling
  tbl   <- table(d[[target_col]])
  min_n <- min(tbl)
  fit <- suppressWarnings(randomForest::randomForest(
    form, data = d, ntree = 40, nodesize = 8,
    strata = d[[target_col]], sampsize = c(min_n, min_n)))
  ov   <- fit$votes
  prob <- if (!is.null(ov) && "1" %in% colnames(ov)) ov[, "1"]
          else predict(fit, newdata = d, type = "prob")[, "1"]
  ok <- !is.na(prob)
  if (sum(ok) < 30) return(0.5)
  y <- as.numeric(as.character(d[[target_col]][ok]))
  as.numeric(pROC::auc(suppressMessages(pROC::roc(y, as.numeric(prob[ok]), quiet = TRUE))))
}

# ------------------------------------------------------------------------------
# MPS search: cumulative coverage rule (Mentch et al.), condense = TRUE
# ------------------------------------------------------------------------------
run_mps <- function(data, target_col, candidate_feats, model_type = "glm",
                    max_depth = 4, B = 15, Pstar = 0.50, max_branch = 2) {
  n     <- nrow(data)
  queue <- list(list(features = character(0), depth = 0))
  done  <- list()

  while (length(queue) > 0) {
    node  <- queue[[1]]; queue <- queue[-1]
    feats <- node$features

    if (node$depth == max_depth) { done[[length(done) + 1]] <- feats; next }
    rem <- setdiff(candidate_feats, feats)
    if (length(rem) == 0)        { done[[length(done) + 1]] <- feats; next }

    counts <- setNames(rep(0, length(rem)), rem)
    for (b in seq_len(B)) {
      idx  <- sample(n, floor(0.75 * n), replace = TRUE)
      boot <- data[idx, , drop = FALSE]
      if (length(unique(boot[[target_col]])) < 2) next

      best_auc <- -Inf; best_f <- NULL
      for (f in rem) {
        a <- .search_auc(boot, target_col, c(feats, f), model_type)
        if (is.finite(a) && a > best_auc) { best_auc <- a; best_f <- f }
      }
      if (!is.null(best_f)) counts[best_f] <- counts[best_f] + 1
    }

    freqs <- sort(counts / B, decreasing = TRUE)
    cums  <- cumsum(freqs)
    sel   <- which(cums <= Pstar)
    if (length(sel) < length(cums)) sel <- c(sel, length(sel) + 1)
    chosen <- names(freqs)[sel]
    if (length(chosen) > max_branch) chosen <- chosen[1:max_branch]

    for (cf in chosen)
      queue[[length(queue) + 1]] <- list(features = c(feats, cf), depth = node$depth + 1)
  }

  # condense: de-duplicate paths that contain the same feature SET
  seen <- character(0); keep <- logical(length(done))
  for (i in seq_along(done)) {
    k <- paste(sort(done[[i]]), collapse = "_")
    if (!(k %in% seen)) { seen <- c(seen, k); keep[i] <- TRUE }
  }
  done[keep]
}

# ------------------------------------------------------------------------------
# 10-fold CV for a list of paths
# ------------------------------------------------------------------------------
eval_cv <- function(data, target_col, paths, model_type = "glm") {
  n <- nrow(data)
  set.seed(SEED_CV)
  folds <- sample(rep(1:10, length.out = n))
  out <- list()

  for (i in seq_along(paths)) {
    feats <- paths[[i]]
    oof   <- numeric(n)
    form  <- as.formula(paste(target_col, "~", paste(feats, collapse = " + ")))

    for (f in 1:10) {
      tr <- data[folds != f, , drop = FALSE]
      te <- data[folds == f, , drop = FALSE]

      if (model_type == "glm") {
        fit <- suppressWarnings(glm(form, data = tr, family = binomial))
        oof[folds == f] <- suppressWarnings(predict(fit, newdata = te, type = "response"))
      } else if (model_type == "tree") {
        fit <- suppressWarnings(rpart::rpart(form, data = tr, method = "class",
                 control = rpart.control(cp = 0.005, minsplit = 10)))
        pp <- suppressWarnings(predict(fit, newdata = te, type = "prob"))
        oof[folds == f] <- if (is.matrix(pp) && "1" %in% colnames(pp)) pp[, "1"] else pp[, 2]
      } else {
        tbl <- table(tr[[target_col]]); min_n <- min(tbl)
        fit <- suppressWarnings(randomForest::randomForest(
          form, data = tr, ntree = 100, nodesize = 5,
          strata = tr[[target_col]], sampsize = c(min_n, min_n)))
        pp <- suppressWarnings(predict(fit, newdata = te, type = "prob"))
        oof[folds == f] <- if (is.matrix(pp) && "1" %in% colnames(pp)) pp[, "1"] else pp[, 2]
      }
    }

    y   <- as.numeric(as.character(data[[target_col]]))
    roc <- suppressMessages(pROC::roc(y, oof, quiet = TRUE))
    ci  <- suppressWarnings(as.numeric(pROC::ci.auc(roc)))   # DeLong 95% CI
    cb  <- suppressWarnings(pROC::coords(roc, "best",
             ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE))

    row <- data.frame(
      path_id     = i,
      depth       = length(feats),
      features    = paste(feats, collapse = " + "),
      auc         = round(as.numeric(pROC::auc(roc)), 4),
      auc_lo95    = round(ci[1], 4),
      auc_hi95    = round(ci[3], 4),
      sensitivity = round(cb$sensitivity[1], 4),
      specificity = round(cb$specificity[1], 4),
      threshold   = round(cb$threshold[1], 4),
      n           = n,
      n_pos       = sum(y == 1),
      stringsAsFactors = FALSE
    )
    for (d in seq_along(feats)) row[[paste0("Step_", d)]] <- feats[d]
    out[[i]] <- row
  }

  res <- bind_rows(out)
  res[order(-res$auc), ]
}

# ------------------------------------------------------------------------------
# Evaluate a FIXED, pre-specified panel by 10-fold CV (for benchmark panels)
# ------------------------------------------------------------------------------
eval_fixed_panel <- function(data, target_col, feats, model_type = "rf") {
  res <- eval_cv(data, target_col, list(feats), model_type)
  res$path_id <- NULL
  res
}

# ------------------------------------------------------------------------------
# Train on one cohort, test on another (zero-shot transfer)
# ------------------------------------------------------------------------------
eval_transfer <- function(train_d, test_d, feats, model_type = "glm",
                          target_col = "target") {
  form <- as.formula(paste(target_col, "~", paste(feats, collapse = " + ")))

  if (model_type == "glm") {
    fit  <- suppressWarnings(glm(form, data = train_d, family = binomial))
    prob <- suppressWarnings(predict(fit, newdata = test_d, type = "response"))
  } else if (model_type == "tree") {
    fit <- suppressWarnings(rpart::rpart(form, data = train_d, method = "class",
             control = rpart.control(cp = 0.005, minsplit = 10)))
    pp   <- suppressWarnings(predict(fit, newdata = test_d, type = "prob"))
    prob <- if (is.matrix(pp) && "1" %in% colnames(pp)) pp[, "1"] else pp[, 2]
  } else {
    tbl <- table(train_d[[target_col]]); min_n <- min(tbl)
    fit <- suppressWarnings(randomForest::randomForest(
      form, data = train_d, ntree = 120, nodesize = 5,
      strata = train_d[[target_col]], sampsize = c(min_n, min_n)))
    pp   <- suppressWarnings(predict(fit, newdata = test_d, type = "prob"))
    prob <- if (is.matrix(pp) && "1" %in% colnames(pp)) pp[, "1"] else pp[, 2]
  }

  y <- as.numeric(as.character(test_d[[target_col]]))

  if (length(unique(y)) > 1) {
    roc <- suppressMessages(pROC::roc(y, prob, quiet = TRUE))
    ci  <- suppressWarnings(as.numeric(pROC::ci.auc(roc)))
    cb  <- suppressWarnings(pROC::coords(roc, "best",
             ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE))
    list(auc = round(as.numeric(pROC::auc(roc)), 4),
         auc_lo95 = round(ci[1], 4), auc_hi95 = round(ci[3], 4),
         sens = round(cb$sensitivity[1], 4),
         spec = round(cb$specificity[1], 4),
         n = length(y), n_pos = sum(y == 1))
  } else {
    # all-negative cohort (malaria-naive controls): specificity at a 0.50 cut-off
    list(auc = NA_real_, auc_lo95 = NA_real_, auc_hi95 = NA_real_,
         sens = NA_real_, spec = round(1 - mean(prob >= 0.50), 4),
         n = length(y), n_pos = 0L)
  }
}

# ------------------------------------------------------------------------------
# Cohort extractor: returns a model-ready data.frame
#
# `feats` controls which columns drive complete-case filtering. This matters:
# in the malaria-naive control cohort 287 of 370 participants are missing ONLY the
# WxA-WxE and W45 assays. Dropping complete cases over all 65 antibodies
# therefore discards 287 otherwise usable controls, even when the panel under
# test uses none of those assays. Always pass the features actually needed.
# ------------------------------------------------------------------------------
get_cohort_df <- function(dat, w_feats, cohort_key, feats = NULL) {
  use <- if (is.null(feats)) w_feats else feats
  d <- if (cohort_key == "pooled") dplyr::filter(dat, cohort != "control")
       else                        dplyr::filter(dat, cohort == cohort_key)
  d <- as.data.frame(d[, c("target", use)])
  d <- d[stats::complete.cases(d), , drop = FALSE]
  d$target <- as.factor(d$target)
  d
}
