#!/usr/bin/env Rscript
# ==============================================================================
# Phase L3: Leakage-Resistant Nested CV Benchmark (R)
# Version 4.0 — Leak-hardened + S13-fix + Provenance-tracked + Diagnostics
# ==============================================================================
# Critical fixes in v4.0:
#   [Fix 1] S02 data leakage: expanded LEAK_PATTERNS + detect_leakage()
#           excludes features with univariate C-index > CFG$leak_cindex_threshold
#   [Fix 2] S13 single-feature: skip glmnet when < 2 features; add
#           Univariate_Cox learner (works with 1 feature)
#   [Fix 3] Missing 8 studies: pre-flight check, per-study log written to
#           disk immediately, better error propagation, --dry_run flag
#   [Fix 4] Inclusion criterion consistency: STUDY_PROVENANCE table +
#           provenance column in summary CSV
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(glmnet)
  library(timeROC)
})

HAS_RSF <- requireNamespace("randomForestSRC", quietly = TRUE)
HAS_GBM <- requireNamespace("gbm", quietly = TRUE)

# -------------------- 0. Paths ------------------------------------------------
BASE_DIR       <- Sys.getenv("PROJECT_ROOT", unset = ".")
DATA_DIR       <- file.path(BASE_DIR, "data")
L3_INPUT_DIR   <- file.path(DATA_DIR, "l3_inputs")
L3_OUTPUT_DIR  <- file.path(DATA_DIR, "l3_outputs")

EXPECTED_STUDIES <- c("S01", "S02", "S07", "S09", "S12",
                      "S13", "S14", "S15", "S17", "S20")

# [Fix 4] Study provenance tracking
STUDY_PROVENANCE <- c(
  S01 = "TCGA-BRCA (Xena star_counts) + 4 paper genes (PSME2,DACT2,PIGR,STX11)",
  S02 = "Archived: brca_train_43_genes_scaled.csv (43 ENSG)",
  S07 = "Archived: TCGA-OV-risk.csv (6 genes)",
  S09 = "TCGA-HNSC (Xena star_counts) + 11 paper genes (ST6GALNAC1,...,F2RL1)",
  S12 = "Archived: LASSO_rs.Rdata (6 genes, training_dataset)",
  S13 = "TCGA-OV (Xena star_counts) + mRNAsi (OCLR, continuous score)",
  S14 = "TCGA-HNSC (Xena star_counts) + 9 paper genes (AC246787.2,...,LINC02384)",
  S15 = "TCGA-BRCA (Xena star_counts) + 5 paper genes (FREM1,NPY1R,CCL19,PSCA,CLIC6)",
  S17 = "Archived: GSE32894 + TCGA-BLCA frozen 5-gene coefs",
  S20 = "Archived: uniSigExp.txt (19 genes)"
)

# -------------------- 1. Config -----------------------------------------------
CFG <- list(
  seed              = 20260101L,
  outer_folds       = 5L,
  outer_repeats     = 5L,
  inner_folds       = 5L,
  fdr_cutoff        = 0.10,
  min_genes_keep    = 10L,
  max_genes_step    = 25L,
  eval_horizons     = c(1, 3, 5),
  run_complex       = TRUE,
  input_dir         = L3_INPUT_DIR,
  out_dir           = L3_OUTPUT_DIR,
  time_col          = NULL,
  event_col         = NULL,
  # [Fix 1] Leak detection
  leak_cindex_threshold = 0.85,   # flag features with univariate C-index > 0.85
  exclude_suspicious    = TRUE,   # actually remove from X (recommended)
  # [Fix 2] S13 handling
  min_features_for_glmnet = 2L
)

# -------------------- 2. Leak Pattern Detection ------------------------------
# [Fix 1] Comprehensive leak-suspect patterns (matched case-insensitively)

LEAK_PATTERNS <- c(
  # PRS / polygenic
  "^PRS$", "^PRS_", "_PRS$", "_PRS_", "POLYGENIC",
  # Predictions / probabilities
  "PREDICT", "PREDICTED_", "PROBABILITY",
  "^PROB_", "_PROB$", "_PROB_", "^PROB$",
  "SURV_PROB", "SURVIVAL_PROB",
  # Survival time columns (catch-all)
  "SURVIVAL_TIME", "SURV_TIME",
  "SURVIVAL_MONTHS", "SURVIVAL_YEARS", "SURVIVAL_DAYS",
  "DAYS_TO_DEATH", "DAYS_TO_LAST", "DAYS_TO_FOLLOW",
  "MONTHS_TO_DEATH", "MONTHS_TO_LAST",
  "OS_TIME", "OS\\.TIME", "PFI_TIME", "PFI\\.TIME",
  "PFS_TIME", "PFS\\.TIME", "DFS_TIME", "DFS\\.TIME",
  "DSS_TIME", "DSS\\.TIME",
  # Survival probability at specific years
  "THREE_YEAR_SURVIVAL", "FIVE_YEAR_SURVIVAL", "TWO_YEAR_SURVIVAL",
  "_YEAR_SURVIVAL$", "_YR_SURVIVAL$",
  "SURVIVAL_3YR", "SURVIVAL_5YR", "SURVIVAL_3Y", "SURVIVAL_5Y",
  # Status / event
  "OS_STATUS", "OS\\.STATUS", "VITAL_STATUS", "VITAL\\.STATUS",
  "PFS_STATUS", "PFI_STATUS", "DFS_STATUS", "DSS_STATUS",
  "SURVIVAL_STATUS",
  # Groups / clusters
  "RISK_GROUP", "RISKGROUP", "RISK\\.GROUP",
  "PREDICTED_GROUP", "^GROUP$", "^CLUSTER$", "^SUBTYPE$",
  # Risk scores
  "RISK_SCORE", "RISKSCORE", "RISK\\.SCORE",
  "^SCORE$", "_SCORE$", "_SCORE_", "^SCORE_",
  "^RS$", "_RS$",
  # Clinical metadata
  "^AGE$", "_AGE$", "^AGE_", "^SEX$", "_SEX$", "^SEX_",
  "^GENDER$", "_GENDER$", "^GENDER_",
  "^STAGE$", "_STAGE$", "^STAGE_",
  "^GRADE$", "_GRADE$", "^GRADE_",
  "TUMOR_STAGE", "PATHOLOGIC_STAGE", "HISTOLOGIC_GRADE",
  "T_STAGE", "N_STAGE", "M_STAGE"
)

KNOWN_META_EXACT <- c(
  "id", "ID", "sample", "Sample", "sample_id", "Sample_ID", "SampleID",
  "patient", "Patient", "patient_id", "Patient_ID", "PatientID",
  "tcga_id", "TCGA_id", "TCGA_ID", "bcr_patient_barcode",
  "submitter_id", "Submitter_ID",
  "age", "Age", "AGE", "age_at_diagnosis",
  "sex", "Sex", "SEX", "gender", "Gender", "GENDER",
  "stage", "Stage", "tumor_stage", "pathologic_stage",
  "grade", "Grade", "tumor_grade", "histological_grade",
  "t_stage", "T_stage", "n_stage", "N_stage", "m_stage", "M_stage",
  "risk", "Risk", "risk_score", "riskscore", "riskScore", "RS",
  "score", "Score", "group", "Group", "risk_group", "riskgroup",
  "pfs", "PFS", "pfs_time", "pfs_status",
  "pfi", "PFI", "pfi_time", "pfi_status",
  "dfs", "DFS", "dfs_time", "dfs_status",
  "dss", "DSS", "dss_time", "dss_status",
  "censored", "Censored", "censored_status", "censored_status_opp",
  "OS.time", "os_time", "OStime", "OS_TIME", "OS_Time",
  "OS", "os", "OS_STATUS", "OS_Status", "os_status",
  "vital_status", "Vital_status", "VITAL_STATUS",
  "fustat", "futime", "status", "Status", "STATUS",
  "event", "Event", "EVENT", "time", "Time", "TIME",
  "survival_time_years", "survival_time"
)

is_leak_column <- function(name) {
  name_u <- toupper(name)
  any(sapply(LEAK_PATTERNS, function(p) grepl(p, name_u, perl = TRUE)))
}

# -------------------- 3. Time/Event Detection -------------------------------

TIME_CANDIDATES <- c(
  "OS.time", "os_time", "OStime", "OS_TIME", "OS_Time",
  "Overall_Survival_Time", "overall_survival_months",
  "OS_MONTHS", "OS_YEARS", "OS_days",
  "survival_time_years", "survival_time", "Survival_Time",
  "futime", "FUTIME", "fu_time",
  "time", "Time", "TIME",
  "time_years", "time_months", "time_days",
  "months", "Months", "months_to_death",
  "days_to_death", "days_to_last_followup", "days_to_last_follow_up",
  "months_to_last_followup", "months_to_last_follow_up",
  "time_in_days", "time_in_months", "time_in_years"
)

EVENT_CANDIDATES <- c(
  "OS", "os", "OS_STATUS", "OS_Status", "OS.Status", "os_status",
  "vital_status", "Vital_status", "VITAL_STATUS", "Vital.status",
  "censored_status_opp", "censored_status", "censored",
  "fustat", "FUSTAT", "fu_stat", "FU_stat",
  "status", "Status", "STATUS",
  "event", "Event", "EVENT",
  "death", "Death", "dead", "Dead",
  "censor", "Censored"
)

detect_time_event <- function(df, override_t = NULL, override_e = NULL) {
  cns <- colnames(df)
  cns_lower <- tolower(cns)
  
  tcol <- NULL
  if (!is.null(override_t) && override_t %in% cns) {
    tcol <- override_t
  } else {
    for (tc in TIME_CANDIDATES) if (tc %in% cns) { tcol <- tc; break }
    if (is.null(tcol)) {
      for (tc in tolower(TIME_CANDIDATES)) {
        idx <- which(cns_lower == tc)
        if (length(idx) > 0) { tcol <- cns[idx[1]]; break }
      }
    }
    if (is.null(tcol)) {
      hits <- grep(
        "(^|[._])(os|survival)[._]?time$|^futime$|^time$|^months?$|^years?$|^days?$",
        cns, ignore.case = TRUE, value = TRUE)
      hits <- hits[!grepl("pfs|pfi|dfs|dss|recurrence|relapse|progres",
                          hits, ignore.case = TRUE)]
      if (length(hits) > 0) tcol <- hits[1]
    }
  }
  
  ecol <- NULL
  if (!is.null(override_e) && override_e %in% cns) {
    ecol <- override_e
  } else {
    for (ec in EVENT_CANDIDATES) if (ec %in% cns) { ecol <- ec; break }
    if (is.null(ecol)) {
      for (ec in tolower(EVENT_CANDIDATES)) {
        idx <- which(cns_lower == ec)
        if (length(idx) > 0) { ecol <- cns[idx[1]]; break }
      }
    }
    if (is.null(ecol)) {
      hits <- grep(
        "(^|[._])(os|vital)[._]?status$|^status$|^event$|^fustat$|^censored$|^dead$",
        cns, ignore.case = TRUE, value = TRUE)
      if (length(hits) > 0) ecol <- hits[1]
    }
  }
  
  if (is.null(tcol) || is.null(ecol)) {
    stop(sprintf(
      "Could not identify time/event columns.\n  time_col: %s\n  event_col: %s\n  Available: %s",
      ifelse(is.null(tcol), "NOT FOUND", tcol),
      ifelse(is.null(ecol), "NOT FOUND", ecol),
      paste(head(cns, 20), collapse = ", ")))
  }
  list(time_col = tcol, event_col = ecol)
}

encode_event <- function(ev_raw, colname) {
  if (is.numeric(ev_raw) || is.integer(ev_raw)) {
    u <- sort(unique(ev_raw[!is.na(ev_raw)]))
    if (all(u %in% c(0, 1))) return(as.integer(ev_raw))
    else if (all(u %in% c(1, 2))) return(as.integer(ev_raw == 2))
    else if (0 %in% u) return(as.integer(ev_raw != 0))
    else return(as.integer(ev_raw))
  }
  v <- tolower(as.character(ev_raw))
  is_event <- grepl("dead|deceas|died|event|yes|true|positive|^1$|^2$", v)
  is_cens  <- grepl("alive|living|censor|no|false|negative|^0$|^3$|^4$", v)
  out <- ifelse(is_event, 1L, ifelse(is_cens, 0L, NA_integer_))
  n_na <- sum(is.na(out) & !is.na(ev_raw))
  if (n_na > 0) cat(sprintf("  [WARN] %s: %d unrecognized values -> NA\n", colname, n_na))
  out
}

# -------------------- 4. Helpers ---------------------------------------------

make_stratified_folds <- function(event, k = 5L, seed = 1L) {
  set.seed(seed)
  fold_id <- integer(length(event))
  idx1 <- sample(which(event == 1))
  idx0 <- sample(which(event == 0))
  fold_id[idx1] <- rep(seq_len(k), length.out = length(idx1))
  fold_id[idx0] <- rep(seq_len(k), length.out = length(idx0))
  fold_id
}

standardize_time_to_years <- function(t_vec) {
  med_t <- median(t_vec, na.rm = TRUE)
  if (is.na(med_t)) return(list(time = t_vec, unit = "unknown"))
  if (med_t > 200) list(time = t_vec / 365.25, unit = "days->years")
  else if (med_t > 15) list(time = t_vec / 12.0, unit = "months->years")
  else list(time = t_vec, unit = "years")
}

# -------------------- 5. [Fix 1] Empirical leak detection -------------------

detect_leakage_empirically <- function(X, time, event, feature_names) {
  n <- ncol(X)
  cindex <- rep(NA_real_, n)
  for (j in seq_len(n)) {
    cindex[j] <- tryCatch(
      as.numeric(survival::concordance(
        Surv(time, event) ~ X[, j], reverse = TRUE)$concordance),
      error = function(e) NA_real_)
  }
  names(cindex) <- feature_names
  suspicious <- feature_names[
    !is.na(cindex) & abs(cindex - 0.5) > (CFG$leak_cindex_threshold - 0.5)]
  list(cindex = cindex, suspicious = suspicious)
}

# -------------------- 6. Load Study Matrix ----------------------------------

load_study_matrix <- function(filepath, study_id = NULL,
                              override_t = NULL, override_e = NULL) {
  ext <- tolower(tools::file_ext(filepath))
  if (ext == "rds") {
    df <- as.data.frame(readRDS(filepath))
  } else if (ext %in% c("tsv", "txt")) {
    df <- read.table(filepath, header = TRUE, sep = "\t",
                     check.names = FALSE, stringsAsFactors = FALSE)
  } else {
    df <- read.csv(filepath, check.names = FALSE, stringsAsFactors = FALSE)
  }
  
  cat(sprintf("  Raw CSV: %d rows × %d cols\n", nrow(df), ncol(df)))
  
  te <- detect_time_event(df, override_t = override_t, override_e = override_e)
  tcol <- te$time_col; ecol <- te$event_col
  cat(sprintf("  Detected: time_col=%s | event_col=%s\n", tcol, ecol))
  
  t_info <- standardize_time_to_years(suppressWarnings(as.numeric(df[[tcol]])))
  ev <- encode_event(df[[ecol]], ecol)
  cat(sprintf("  Events: %d / %d (%.1f%%) | Unit: %s | median: %.2f\n",
              sum(ev == 1, na.rm = TRUE), sum(!is.na(ev)),
              100 * sum(ev == 1, na.rm = TRUE) / max(sum(!is.na(ev)), 1),
              t_info$unit, median(t_info$time, na.rm = TRUE)))
  
  # [Fix 1] Apply leak pattern filter
  drop_cols <- unique(c(tcol, ecol, KNOWN_META_EXACT))
  feat_cols <- setdiff(colnames(df), drop_cols)
  
  # Apply regex-based leak filter
  leak_suspect_by_pattern <- feat_cols[vapply(feat_cols, is_leak_column, logical(1))]
  if (length(leak_suspect_by_pattern) > 0) {
    cat(sprintf("  [LEAK-FILTER] Excluding %d columns matching leak patterns:\n",
                length(leak_suspect_by_pattern)))
    for (lc in leak_suspect_by_pattern) cat(sprintf("    - %s\n", lc))
    feat_cols <- setdiff(feat_cols, leak_suspect_by_pattern)
  }
  
  # Only numeric features
  is_num <- vapply(df[, feat_cols, drop = FALSE],
                   function(x) is.numeric(x) || is.integer(x), logical(1))
  feat_cols <- feat_cols[is_num]
  
  cat(sprintf("  Features (numeric, after pattern filter): %d\n", length(feat_cols)))
  
  if (length(feat_cols) < 1) {
    stop(sprintf("No numeric features after filtering. Original cols: %s",
                 paste(head(colnames(df), 25), collapse = ", ")))
  }
  if (length(feat_cols) < 5) {
    cat(sprintf("  [WARN] Only %d features — screening keeps all\n",
                length(feat_cols)))
  }
  
  X <- as.matrix(df[, feat_cols, drop = FALSE])
  mode(X) <- "numeric"
  
  ok <- !is.na(t_info$time) & !is.na(ev) & t_info$time > 0 & ev %in% c(0L, 1L)
  X <- X[ok, , drop = FALSE]
  t_y <- t_info$time[ok]; e_v <- ev[ok]
  
  na_frac <- colMeans(is.na(X))
  X <- X[, na_frac <= 0.20, drop = FALSE]
  
  # [Fix 1] Empirical leak detection
  leak_det <- detect_leakage_empirically(X, t_y, e_v, colnames(X))
  if (length(leak_det$suspicious) > 0) {
    cat(sprintf("  [LEAK-ALERT] Features with |univariate C-index - 0.5| > %.2f:\n",
                CFG$leak_cindex_threshold - 0.5))
    for (sf in leak_det$suspicious) {
      cat(sprintf("    - %s (C-index=%.3f)\n", sf, leak_det$cindex[sf]))
    }
    if (isTRUE(CFG$exclude_suspicious)) {
      cat(sprintf("  [LEAK-FILTER] Excluding %d suspicious features from X\n",
                  length(leak_det$suspicious)))
      X <- X[, !(colnames(X) %in% leak_det$suspicious), drop = FALSE]
    }
  }
  
  cat(sprintf("  After filtering: n=%d | events=%d | features=%d\n\n",
              nrow(X), sum(e_v == 1), ncol(X)))
  
  list(X = X, time = t_y, event = e_v,
       time_unit = t_info$unit, n_features = ncol(X),
       time_col = tcol, event_col = ecol)
}

# -------------------- 7. Preprocessing (train-only) --------------------------

fit_transform_preproc <- function(X_tr, X_te) {
  if (anyNA(X_tr) || anyNA(X_te)) {
    meds <- apply(X_tr, 2, median, na.rm = TRUE)
    for (j in seq_len(ncol(X_tr))) {
      if (anyNA(X_tr[, j])) X_tr[is.na(X_tr[, j]), j] <- meds[j]
      if (anyNA(X_te[, j])) X_te[is.na(X_te[, j]), j] <- meds[j]
    }
  }
  sds <- apply(X_tr, 2, sd)
  keep <- !is.na(sds) & sds > 1e-8
  X_tr <- X_tr[, keep, drop = FALSE]
  X_te <- X_te[, keep, drop = FALSE]
  mu <- colMeans(X_tr); sd_v <- apply(X_tr, 2, sd)
  X_tr_s <- scale(X_tr, center = mu, scale = sd_v)
  X_te_s <- scale(X_te, center = mu, scale = sd_v)
  list(X_tr = as.matrix(X_tr_s), X_te = as.matrix(X_te_s))
}

# -------------------- 8. Screening (train-only) ------------------------------

screen_unicox_train <- function(X_tr, time_tr, event_tr,
                                fdr_cutoff = 0.10, min_keep = 10L) {
  p <- ncol(X_tr)
  if (p <= min_keep) {
    return(list(genes = colnames(X_tr), method = "All_Kept_SmallP"))
  }
  pvals <- rep(1.0, p)
  y_tr <- Surv(time_tr, event_tr)
  for (j in seq_len(p)) {
    fit <- tryCatch(coxph(y_tr ~ X_tr[, j]), error = function(e) NULL)
    if (!is.null(fit)) {
      pv <- summary(fit)$coefficients[1, "Pr(>|z|)"]
      if (!is.na(pv)) pvals[j] <- pv
    }
  }
  fdr <- p.adjust(pvals, method = "BH")
  sel <- which(fdr < fdr_cutoff)
  if (length(sel) >= min_keep) {
    list(genes = colnames(X_tr)[sel], method = sprintf("BH_FDR<%.2f", fdr_cutoff))
  } else {
    ord <- order(pvals)
    k_use <- min(max(min_keep, length(sel)), p)
    list(genes = colnames(X_tr)[ord[seq_len(k_use)]],
         method = sprintf("TopK_Fallback(%d)", k_use))
  }
}

# -------------------- 9. Evaluate OOF ----------------------------------------

evaluate_oof <- function(lp_tr, lp_te, time_te, event_te, horizons = c(1, 3, 5)) {
  if (length(unique(lp_te)) < 2 || any(!is.finite(lp_te))) {
    return(list(c_index = NA_real_, auc_1y = NA_real_, auc_3y = NA_real_,
                auc_5y = NA_real_, cal_slope = NA_real_, km_p_frozen_med = NA_real_))
  }
  cidx <- tryCatch(
    as.numeric(survival::concordance(
      Surv(time_te, event_te) ~ lp_te, reverse = TRUE)$concordance),
    error = function(e) NA_real_)
  aucs <- setNames(rep(NA_real_, length(horizons)), paste0("auc_", horizons, "y"))
  roc_obj <- tryCatch(
    timeROC::timeROC(T = time_te, delta = event_te, marker = lp_te, cause = 1,
                     times = horizons, ROC = FALSE),
    error = function(e) NULL)
  if (!is.null(roc_obj) && length(roc_obj$AUC) == length(horizons)) {
    for (i in seq_along(horizons)) {
      val <- as.numeric(roc_obj$AUC[i])
      if (is.finite(val)) aucs[i] <- val
    }
  }
  cal_slope <- tryCatch({
    cf <- coxph(Surv(time_te, event_te) ~ lp_te)
    as.numeric(coef(cf)[1])
  }, error = function(e) NA_real_)
  cut_tr <- median(lp_tr, na.rm = TRUE)
  grp_te <- ifelse(lp_te > cut_tr, "High", "Low")
  km_p <- if (length(unique(grp_te)) == 2) {
    tryCatch(1 - pchisq(survdiff(Surv(time_te, event_te) ~ grp_te)$chisq, df = 1),
             error = function(e) NA_real_)
  } else NA_real_
  list(c_index = cidx,
       auc_1y = unname(aucs["auc_1y"]),
       auc_3y = unname(aucs["auc_3y"]),
       auc_5y = unname(aucs["auc_5y"]),
       cal_slope = cal_slope,
       km_p_frozen_med = km_p)
}

# -------------------- 10. Learners -------------------------------------------

fit_predict_glmnet_cox <- function(X_tr, time_tr, event_tr, X_te,
                                   alpha_val, s_rule = "lambda.min",
                                   inner_folds = 5L, seed = 1L) {
  if (ncol(X_tr) < 2) {
    return(list(lp_tr = rep(0, nrow(X_tr)),
                lp_te = rep(0, nrow(X_te)), n_active = 0L))
  }
  y_tr <- Surv(time_tr, event_tr)
  inner_fid <- make_stratified_folds(event_tr, k = inner_folds, seed = seed)
  set.seed(seed)
  cvfit <- tryCatch(
    cv.glmnet(X_tr, y_tr, family = "cox", alpha = alpha_val,
              foldid = inner_fid, type.measure = "deviance"),
    error = function(e) NULL)
  if (is.null(cvfit)) return(list(lp_tr = rep(0, nrow(X_tr)),
                                  lp_te = rep(0, nrow(X_te)), n_active = 0L))
  s_use <- cvfit[[s_rule]]
  coefs <- as.numeric(coef(cvfit, s = s_use))
  n_act <- sum(coefs != 0)
  if (n_act == 0L && s_rule == "lambda.1se") {
    s_use <- cvfit$lambda.min
    coefs <- as.numeric(coef(cvfit, s = s_use))
    n_act <- sum(coefs != 0)
  }
  lp_tr <- as.numeric(predict(cvfit, newx = X_tr, s = s_use, type = "link"))
  lp_te <- as.numeric(predict(cvfit, newx = X_te, s = s_use, type = "link"))
  list(lp_tr = lp_tr, lp_te = lp_te, n_active = as.integer(n_act))
}

# [Fix 2] NEW: Univariate Cox learner (works with 1 feature)
fit_predict_univariate_cox <- function(X_tr, time_tr, event_tr, X_te) {
  if (ncol(X_tr) != 1) {
    stop("Univariate_Cox requires exactly 1 feature")
  }
  df_tr <- data.frame(time = time_tr, event = event_tr,
                      x = as.numeric(X_tr[, 1]))
  df_te <- data.frame(x = as.numeric(X_te[, 1]))
  fit <- tryCatch(coxph(Surv(time, event) ~ x, data = df_tr),
                  error = function(e) NULL)
  if (is.null(fit)) return(list(lp_tr = rep(0, nrow(X_tr)),
                                lp_te = rep(0, nrow(X_te)), n_active = 0L))
  lp_tr <- as.numeric(predict(fit, newdata = df_tr, type = "lp"))
  lp_te <- as.numeric(predict(fit, newdata = df_te, type = "lp"))
  list(lp_tr = lp_tr, lp_te = lp_te, n_active = 1L)
}

fit_predict_stepwise_cox <- function(X_tr, time_tr, event_tr, X_te, max_p = 25L) {
  if (ncol(X_tr) > max_p) {
    X_tr <- X_tr[, seq_len(max_p), drop = FALSE]
    X_te <- X_te[, seq_len(max_p), drop = FALSE]
  }
  df_tr <- data.frame(time = time_tr, event = event_tr, X_tr, check.names = TRUE)
  df_te <- data.frame(X_te, check.names = TRUE)
  fit <- tryCatch({
    m0 <- coxph(Surv(time, event) ~ ., data = df_tr)
    step(m0, direction = "both", trace = 0)
  }, error = function(e) NULL)
  if (is.null(fit)) return(list(lp_tr = rep(0, nrow(X_tr)),
                                lp_te = rep(0, nrow(X_te)), n_active = 0L))
  lp_tr <- as.numeric(predict(fit, newdata = df_tr, type = "lp"))
  lp_te <- as.numeric(predict(fit, newdata = df_te, type = "lp"))
  list(lp_tr = lp_tr, lp_te = lp_te, n_active = length(coef(fit)))
}

fit_predict_rsf <- function(X_tr, time_tr, event_tr, X_te, seed = 1L) {
  df_tr <- data.frame(time = time_tr, event = event_tr, X_tr, check.names = TRUE)
  df_te <- data.frame(X_te, check.names = TRUE)
  set.seed(seed)
  fit <- tryCatch(
    randomForestSRC::rfsrc(Surv(time, event) ~ ., data = df_tr,
                           ntree = 500L, nodesize = 15L, seed = -abs(seed)),
    error = function(e) NULL)
  if (is.null(fit)) return(list(lp_tr = rep(0, nrow(X_tr)),
                                lp_te = rep(0, nrow(X_te)), n_active = ncol(X_tr)))
  lp_tr <- as.numeric(predict(fit, newdata = df_tr)$predicted)
  lp_te <- as.numeric(predict(fit, newdata = df_te)$predicted)
  list(lp_tr = lp_tr, lp_te = lp_te, n_active = ncol(X_tr))
}

fit_predict_gbm_cox <- function(X_tr, time_tr, event_tr, X_te,
                                inner_folds = 5L, seed = 1L) {
  df_tr <- data.frame(time = time_tr, event = event_tr, X_tr, check.names = TRUE)
  df_te <- data.frame(X_te, check.names = TRUE)
  set.seed(seed)
  fit <- tryCatch(
    gbm::gbm(Surv(time, event) ~ ., data = df_tr, distribution = "coxph",
             n.trees = 500L, interaction.depth = 2L, shrinkage = 0.01,
             n.minobsinnode = 10L, cv.folds = inner_folds, verbose = FALSE),
    error = function(e) NULL)
  if (is.null(fit)) return(list(lp_tr = rep(0, nrow(X_tr)),
                                lp_te = rep(0, nrow(X_te)), n_active = ncol(X_tr)))
  best_iter <- gbm::gbm.perf(fit, method = "cv", plot.it = FALSE)
  lp_tr <- as.numeric(predict(fit, newdata = df_tr, n.trees = best_iter, type = "link"))
  lp_te <- as.numeric(predict(fit, newdata = df_te, n.trees = best_iter, type = "link"))
  list(lp_tr = lp_tr, lp_te = lp_te, n_active = ncol(X_tr))
}

# -------------------- 11. Main Nested CV Engine -----------------------------

run_l3_study <- function(filepath, study_id, cfg = CFG) {
  cat(sprintf("\n==================== L3 NESTED CV: %s ====================\n", study_id))
  cat(sprintf("  Provenance: %s\n",
              ifelse(study_id %in% names(STUDY_PROVENANCE),
                     STUDY_PROVENANCE[study_id], "unknown")))
  
  dat <- load_study_matrix(filepath, study_id = study_id,
                           override_t = cfg$time_col,
                           override_e = cfg$event_col)
  
  n <- nrow(dat$X); n_ev <- sum(dat$event == 1L)
  cat(sprintf("  Loaded: n=%d | events=%d (%.1f%%) | p=%d features | time=%s\n",
              n, n_ev, 100 * n_ev / n, dat$n_features, dat$time_unit))
  
  fold_rows <- list()
  
  for (rep_i in seq_len(cfg$outer_repeats)) {
    rep_seed <- cfg$seed + rep_i * 1000L
    outer_fid <- make_stratified_folds(dat$event, k = cfg$outer_folds, seed = rep_seed)
    
    for (k_i in seq_len(cfg$outer_folds)) {
      te_idx <- which(outer_fid == k_i)
      tr_idx <- which(outer_fid != k_i)
      fold_seed <- rep_seed + k_i * 10L
      
      pp <- fit_transform_preproc(dat$X[tr_idx, , drop = FALSE],
                                  dat$X[te_idx, , drop = FALSE])
      scr <- screen_unicox_train(pp$X_tr, dat$time[tr_idx], dat$event[tr_idx],
                                 fdr_cutoff = cfg$fdr_cutoff,
                                 min_keep = cfg$min_genes_keep)
      X_tr_s <- pp$X_tr[, scr$genes, drop = FALSE]
      X_te_s <- pp$X_te[, scr$genes, drop = FALSE]
      
      # [Fix 2] Conditional learners based on feature count
      n_features_after_screen <- ncol(X_tr_s)
      learners <- list()
      
      if (n_features_after_screen >= cfg$min_features_for_glmnet) {
        learners$LASSO_1se    <- function() fit_predict_glmnet_cox(X_tr_s, dat$time[tr_idx], dat$event[tr_idx], X_te_s, 1.0, "lambda.1se", cfg$inner_folds, fold_seed)
        learners$LASSO_min    <- function() fit_predict_glmnet_cox(X_tr_s, dat$time[tr_idx], dat$event[tr_idx], X_te_s, 1.0, "lambda.min", cfg$inner_folds, fold_seed)
        learners$ElasticNet   <- function() fit_predict_glmnet_cox(X_tr_s, dat$time[tr_idx], dat$event[tr_idx], X_te_s, 0.5, "lambda.min", cfg$inner_folds, fold_seed)
        learners$Ridge_Cox    <- function() fit_predict_glmnet_cox(X_tr_s, dat$time[tr_idx], dat$event[tr_idx], X_te_s, 0.0, "lambda.min", cfg$inner_folds, fold_seed)
      } else {
        # Single-feature case: use univariate Cox
        learners$Univariate_Cox <- function() fit_predict_univariate_cox(X_tr_s, dat$time[tr_idx], dat$event[tr_idx], X_te_s)
      }
      
      learners$Stepwise_Cox <- function() fit_predict_stepwise_cox(X_tr_s, dat$time[tr_idx], dat$event[tr_idx], X_te_s, cfg$max_genes_step)
      
      if (isTRUE(cfg$run_complex) && HAS_RSF) {
        learners$RSF <- function() fit_predict_rsf(X_tr_s, dat$time[tr_idx], dat$event[tr_idx], X_te_s, fold_seed)
      }
      if (isTRUE(cfg$run_complex) && HAS_GBM) {
        learners$GBM_Cox <- function() fit_predict_gbm_cox(X_tr_s, dat$time[tr_idx], dat$event[tr_idx], X_te_s, cfg$inner_folds, fold_seed)
      }
      
      for (m_name in names(learners)) {
        pred <- learners[[m_name]]()
        ev_m <- evaluate_oof(pred$lp_tr, pred$lp_te, dat$time[te_idx],
                             dat$event[te_idx], cfg$eval_horizons)
        fold_rows[[length(fold_rows) + 1L]] <- data.frame(
          study_id        = study_id,
          repeat_id       = rep_i,
          fold_id         = k_i,
          model_family    = ifelse(m_name %in% c("RSF", "GBM_Cox"), "Complex",
                                   ifelse(m_name == "Univariate_Cox", "Univariate", "Simple")),
          learner         = m_name,
          screen_method   = scr$method,
          n_screened      = length(scr$genes),
          n_active        = pred$n_active,
          c_index         = ev_m$c_index,
          auc_1y          = ev_m$auc_1y,
          auc_3y          = ev_m$auc_3y,
          auc_5y          = ev_m$auc_5y,
          cal_slope       = ev_m$cal_slope,
          km_p_frozen_med = ev_m$km_p_frozen_med,
          stringsAsFactors = FALSE)
      }
    }
    gc(verbose = FALSE)
  }
  
  fold_df <- do.call(rbind, fold_rows)
  
  sum_rows <- lapply(split(fold_df, fold_df$learner), function(d) {
    data.frame(
      study_id          = study_id,
      model_family      = d$model_family[1],
      learner           = d$learner[1],
      n_folds_valid     = sum(!is.na(d$c_index)),
      mean_n_active     = mean(d$n_active, na.rm = TRUE),
      c_index_mean      = mean(d$c_index, na.rm = TRUE),
      c_index_sd        = sd(d$c_index, na.rm = TRUE),
      c_index_median    = median(d$c_index, na.rm = TRUE),
      c_index_iqr       = IQR(d$c_index, na.rm = TRUE),
      auc_1y_mean       = mean(d$auc_1y, na.rm = TRUE),
      auc_3y_mean       = mean(d$auc_3y, na.rm = TRUE),
      auc_5y_mean       = mean(d$auc_5y, na.rm = TRUE),
      cal_slope_median  = median(d$cal_slope, na.rm = TRUE),
      prop_km_sig_0.05  = mean(d$km_p_frozen_med < 0.05, na.rm = TRUE),
      provenance        = ifelse(study_id %in% names(STUDY_PROVENANCE),
                                 STUDY_PROVENANCE[study_id], "unknown"),
      stringsAsFactors  = FALSE)
  })
  sum_df <- do.call(rbind, sum_rows)
  rownames(sum_df) <- NULL
  
  print(sum_df[, c("learner", "model_family", "c_index_mean", "c_index_sd",
                   "auc_3y_mean", "cal_slope_median")])
  
  list(folds = fold_df, summary = sum_df)
}

# -------------------- 12. CLI Entry Point -----------------------------------

parse_cli <- function(args) {
  out <- list(input = NULL, study_id = NULL,
              input_dir = CFG$input_dir, out_dir = CFG$out_dir,
              time_col = NULL, event_col = NULL,
              dry_run = FALSE, check_only = FALSE)
  i <- 1L
  while (i <= length(args)) {
    if (args[i] == "--input"      && i < length(args)) { out$input      <- args[i + 1L]; i <- i + 2L; next }
    if (args[i] == "--study_id"   && i < length(args)) { out$study_id   <- args[i + 1L]; i <- i + 2L; next }
    if (args[i] == "--input_dir"  && i < length(args)) { out$input_dir  <- args[i + 1L]; i <- i + 2L; next }
    if (args[i] == "--out_dir"    && i < length(args)) { out$out_dir    <- args[i + 1L]; i <- i + 2L; next }
    if (args[i] == "--time_col"   && i < length(args)) { out$time_col   <- args[i + 1L]; i <- i + 2L; next }
    if (args[i] == "--event_col"  && i < length(args)) { out$event_col  <- args[i + 1L]; i <- i + 2L; next }
    if (args[i] == "--dry_run")  { out$dry_run <- TRUE;   i <- i + 1L; next }
    if (args[i] == "--check_only") { out$check_only <- TRUE; i <- i + 1L; next }
    i <- i + 1L
  }
  out
}

main <- function() {
  cli <- parse_cli(commandArgs(trailingOnly = TRUE))
  if (!is.null(cli$time_col))  CFG$time_col  <- cli$time_col
  if (!is.null(cli$event_col)) CFG$event_col <- cli$event_col
  
  if (is.null(cli$input) && !dir.exists(cli$input_dir)) {
    dir.create(cli$input_dir, showWarnings = FALSE, recursive = TRUE)
  }
  dir.create(cli$out_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Persistent per-run log
  log_file <- file.path(cli$out_dir, "l3_processing_log.txt")
  write_log <- function(...) {
    txt <- paste0(..., collapse = "")
    cat(txt, "\n")
    cat(txt, "\n", file = log_file, append = TRUE)
  }
  
  write_log(sprintf("Phase L3 v4.0 | RSF=%s | GBM=%s", HAS_RSF, HAS_GBM))
  write_log(sprintf("BASE_DIR   : %s", BASE_DIR))
  write_log(sprintf("INPUT_DIR  : %s", cli$input_dir))
  write_log(sprintf("OUTPUT_DIR : %s", cli$out_dir))
  write_log(sprintf("Started at : %s", Sys.time()))
  
  all_folds <- list(); all_sums <- list()
  processed <- character(0); failed <- character(0)
  failure_details <- list()
  
  # -------------------- Pre-flight check --------------------
  if (!is.null(cli$input_dir)) {
    actual_files <- list.files(cli$input_dir, pattern = "\\.(csv|tsv|txt|rds)$",
                               full.names = TRUE, ignore.case = TRUE)
    write_log(sprintf("\n=== Pre-flight check ==="))
    write_log(sprintf("Files in input_dir (%d):", length(actual_files)))
    for (f in actual_files) write_log(sprintf("  %s", basename(f)))
    found_ids <- tools::file_path_sans_ext(basename(actual_files))
    missing_expected <- setdiff(EXPECTED_STUDIES, found_ids)
    if (length(missing_expected) > 0) {
      write_log(sprintf("\n[!] MISSING expected studies (%d): %s",
                        length(missing_expected),
                        paste(missing_expected, collapse = ", ")))
    }
  }
  
  # -------------------- Single study mode --------------------
  if (!is.null(cli$input)) {
    sid <- if (!is.null(cli$study_id)) cli$study_id else
      tools::file_path_sans_ext(basename(cli$input))
    res <- tryCatch(run_l3_study(cli$input, sid, CFG),
                    error = function(e) {
                      write_log(sprintf("[ERROR] %s: %s", sid, conditionMessage(e)))
                      NULL
                    })
    if (!is.null(res)) {
      all_folds[[1L]] <- res$folds
      all_sums[[1L]]  <- res$summary
      processed <- sid
    } else {
      failed <- sid
      failure_details[[sid]] <- "see log"
    }
  }
  
  # -------------------- Batch mode --------------------
  else if (!is.null(cli$input_dir)) {
    files <- sort(list.files(cli$input_dir,
                             pattern = "\\.(csv|tsv|txt|rds)$",
                             full.names = TRUE, ignore.case = TRUE))
    if (length(files) == 0L) {
      stop("No input files found in: ", cli$input_dir)
    }
    
    write_log(sprintf("\n=== Processing %d studies ===", length(files)))
    
    for (fp in files) {
      sid <- tools::file_path_sans_ext(basename(fp))
      
      if (isTRUE(cli$dry_run)) {
        # Dry-run: only load, no CV
        write_log(sprintf("\n[DRY-RUN] %s", sid))
        res <- tryCatch({
          dat <- load_study_matrix(fp, study_id = sid,
                                   override_t = CFG$time_col,
                                   override_e = CFG$event_col)
          write_log(sprintf("  [DRY-RUN-OK] %s: n=%d events=%d features=%d",
                            sid, nrow(dat$X), sum(dat$event == 1), ncol(dat$X)))
          TRUE
        }, error = function(e) {
          write_log(sprintf("  [DRY-RUN-FAIL] %s: %s", sid, conditionMessage(e)))
          FALSE
        })
        next
      }
      
      write_log(sprintf("\n>>> Processing %s ...", sid))
      t0 <- Sys.time()
      res <- tryCatch(run_l3_study(fp, sid, CFG),
                      error = function(e) {
                        err_msg <- conditionMessage(e)
                        write_log(sprintf("[ERROR] %s: %s", sid, err_msg))
                        failure_details[[sid]] <<- err_msg
                        NULL
                      })
      elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      
      if (!is.null(res)) {
        all_folds[[length(all_folds) + 1L]] <- res$folds
        all_sums[[length(all_sums) + 1L]]   <- res$summary
        processed <- c(processed, sid)
        write_log(sprintf("[OK] %s completed in %.1fs", sid, elapsed))
      } else {
        failed <- c(failed, sid)
        write_log(sprintf("[FAIL] %s (%.1fs) - see above", sid, elapsed))
      }
      gc(verbose = FALSE)
    }
  } else {
    cat("Usage:\n")
    cat("  Rscript run_l3_nested_cv_benchmark.R --input S02.csv --study_id S02\n")
    cat("  Rscript run_l3_nested_cv_benchmark.R --input_dir <dir> --out_dir <dir>\n")
    cat("  Rscript run_l3_nested_cv_benchmark.R --dry_run  # only check loading\n")
    return(invisible(NULL))
  }
  
  # -------------------- Save outputs --------------------
  if (length(all_sums) > 0L && !isTRUE(cli$dry_run)) {
    f_df <- do.call(rbind, all_folds)
    s_df <- do.call(rbind, all_sums)
    
    write.csv(f_df, file.path(cli$out_dir, "l3_nested_cv_fold_results.csv"), row.names = FALSE)
    write.csv(s_df, file.path(cli$out_dir, "l3_nested_cv_summary.csv"), row.names = FALSE)
    capture.output(sessionInfo(), file = file.path(cli$out_dir, "l3_session_info.txt"))
    
    # Processing summary
    summary_lines <- c(
      sprintf("Phase L3 v4.0 — Processing Summary"),
      sprintf("Generated: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
      sprintf(""),
      sprintf("Expected studies (%d): %s",
              length(EXPECTED_STUDIES), paste(EXPECTED_STUDIES, collapse = ", ")),
      sprintf(""),
      sprintf("Processed (%d): %s",
              length(processed), paste(processed, collapse = ", ")),
      sprintf(""),
      sprintf("Failed (%d): %s",
              length(failed),
              ifelse(length(failed) > 0, paste(failed, collapse = ", "), "(none)"))
    )
    if (length(failure_details) > 0) {
      summary_lines <- c(summary_lines, "", "Failure details:")
      for (sid in names(failure_details)) {
        summary_lines <- c(summary_lines,
                           sprintf("  %s: %s", sid, failure_details[[sid]]))
      }
    }
    writeLines(summary_lines, file.path(cli$out_dir, "l3_processing_summary.txt"))
    
    write_log(sprintf("\n=== DONE ==="))
    write_log(sprintf("Processed (%d): %s", length(processed),
                      paste(processed, collapse = ", ")))
    write_log(sprintf("Failed (%d): %s", length(failed),
                      paste(failed, collapse = ", ")))
    write_log(sprintf("Outputs: %s", cli$out_dir))
  } else if (!isTRUE(cli$dry_run)) {
    write_log("\n[WARN] No results to save")
  } else {
    write_log("\n[dry-run] finished — no outputs written")
  }
}

if (!interactive()) main()