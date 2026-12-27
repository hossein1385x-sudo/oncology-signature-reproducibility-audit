# ==============================================================================
# Phase L3 Statistical Synthesis & Publication-Ready 600 DPI Figures (R)
# ==============================================================================
# Dependencies: base R + stats + ggplot2 (all already installed in R 4.5.3)
# Outputs (saved in data/l3_outputs/stats_and_figures/):
#   Tables & Statistical Reports:
#     - stats_report_L3_full.txt
#     - table_L1_vs_L3_inflation.csv
#     - table_L3_simple_vs_complex.csv
#     - table_L3_learner_ranking.csv
#   600 DPI Figures (PNG 600 dpi + vector PDF):
#     - Fig1_L2_Reproducibility_Barriers_600dpi.{png,pdf}
#     - Fig2_L1_vs_L3_Inflation_Dumbbell_600dpi.{png,pdf}
#     - Fig3_L3_Simple_vs_Complex_Benchmark_600dpi.{png,pdf}
#     - Fig4_L3_Fold_Distributions_and_Calibration_600dpi.{png,pdf}
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

run_l3_stats_and_plots <- function(
  base_dir = Sys.getenv("PROJECT_ROOT", unset = "."),
  dpi = 600L,
  n_boot = 10000L,
  seed = 20260101L
) {
  set.seed(seed)

  l3_dir  <- file.path(base_dir, "data", "l3_outputs")
  out_dir <- file.path(l3_dir, "stats_and_figures")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  sum_fp  <- file.path(l3_dir, "l3_nested_cv_summary.csv")
  fold_fp <- file.path(l3_dir, "l3_nested_cv_fold_results.csv")
  if (!file.exists(sum_fp) || !file.exists(fold_fp)) {
    stop("Missing L3 output CSVs in: ", l3_dir)
  }

  l3_sum  <- read.csv(sum_fp,  stringsAsFactors = FALSE)
  l3_fold <- read.csv(fold_fp, stringsAsFactors = FALSE)

  studies_avail <- sort(unique(l3_sum$study_id))
  cat(sprintf("Loaded L3 outputs: %d studies (%s) | %d summary rows | %d fold rows\n",
              length(studies_avail), paste(studies_avail, collapse = ", "),
              nrow(l3_sum), nrow(l3_fold)))

  # -------------------- 1. Verified L1 Reference Table ------------------------
  # Primary reported training/development discrimination metrics from L1 audit.
  # C-index where reported in paper; 3-year AUC (or 1y/5y) where reported.
  l1_ref <- data.frame(
    study_id         = c("S01",  "S02",  "S07",  "S09",  "S12",  "S13",  "S14",  "S15",  "S17",  "S20"),
    cancer           = c("BRCA", "BRCA", "OV",   "HNSC", "KIRC", "OV",   "HNSC", "BRCA", "BLCA", "KIRC"),
    provenance_group = c("Xena_TCGA", "Archived_Repo", "Archived_Repo", "Xena_TCGA", "Archived_Repo",
                         "Xena_TCGA", "Xena_TCGA", "Xena_TCGA", "Archived_Repo", "Archived_Repo"),
    l1_cindex        = c(NA,     0.921,  0.600,  0.880,  NA,     NA,     NA,     NA,     NA,     NA),
    l1_auc_1y        = c(0.730,  NA,     0.584,  0.918,  NA,     NA,     0.720,  0.710,  0.800,  0.747),
    l1_auc_3y        = c(0.660,  0.958,  0.619,  0.947,  NA,     NA,     0.750,  0.720,  0.840,  0.768),
    l1_auc_5y        = c(0.690,  0.926,  0.682,  NA,     NA,     NA,     0.710,  0.730,  0.860,  0.774),
    l1_primary_val   = c(0.660,  0.921,  0.600,  0.880,  0.735,  NA,     0.750,  0.720,  0.840,  0.768),
    l1_primary_type  = c("AUC_3y", "C_index", "C_index", "C_index", "L2_Test_C",
                         "Unreported", "AUC_3y", "AUC_3y", "AUC_3y_ExtRetrain", "AUC_3y"),
    stringsAsFactors = FALSE
  )

  # -------------------- 2. Helper Statistical Functions -----------------------
  boot_mean_ci <- function(x, B = n_boot) {
    x <- x[is.finite(x)]
    n <- length(x)
    if (n < 2L) return(c(mean = mean(x), lo = NA_real_, hi = NA_real_))
    b_means <- replicate(B, mean(sample(x, n, replace = TRUE)))
    c(mean = mean(x),
      lo = unname(quantile(b_means, 0.025, names = FALSE)),
      hi = unname(quantile(b_means, 0.975, names = FALSE)))
  }

  paired_perm_p <- function(diff_vec, B = n_boot) {
    d <- diff_vec[is.finite(diff_vec)]
    n <- length(d)
    if (n < 2L) return(NA_real_)
    obs <- abs(mean(d))
    if (n <= 12L) {
      # Exact sign-flip permutation test (2^n)
      grid <- as.matrix(expand.grid(replicate(n, c(-1, 1), simplify = FALSE)))
      perm_means <- abs(as.numeric(grid %*% d) / n)
      return(mean(perm_means >= obs - 1e-12))
    } else {
      perm_means <- replicate(B, abs(mean(d * sample(c(-1, 1), n, replace = TRUE))))
      return((sum(perm_means >= obs - 1e-12) + 1) / (B + 1))
    }
  }

  paired_tost <- function(diff_vec, eq_bound = 0.02) {
    d <- diff_vec[is.finite(diff_vec)]
    n <- length(d)
    if (n < 3L) return(list(p_tost = NA_real_, p_lower = NA_real_, p_upper = NA_real_, eq = NA))
    m  <- mean(d)
    se <- sd(d) / sqrt(n)
    df <- n - 1
    t_lo <- (m - (-eq_bound)) / se
    t_hi <- (m - eq_bound) / se
    p_lo <- pt(t_lo, df = df, lower.tail = FALSE)
    p_hi <- pt(t_hi, df = df, lower.tail = TRUE)
    p_tost <- max(p_lo, p_hi)
    list(p_tost = p_tost, p_lower = p_lo, p_upper = p_hi, eq = (p_tost < 0.05))
  }

  # -------------------- 3. Build Per-Study Simple vs Complex Table ------------
  penalized_learners <- c("LASSO_1se", "LASSO_min", "ElasticNet", "Ridge_Cox")
  simple_learners    <- c(penalized_learners, "Stepwise_Cox", "Univariate_Cox")
  complex_learners   <- c("RSF", "GBM_Cox")

  sc_rows <- list()
  for (sid in studies_avail) {
    sub <- l3_sum[l3_sum$study_id == sid, , drop = FALSE]
    s_sub <- sub[sub$learner %in% simple_learners & is.finite(sub$c_index_mean), , drop = FALSE]
    p_sub <- sub[sub$learner %in% penalized_learners & is.finite(sub$c_index_mean), , drop = FALSE]
    c_sub <- sub[sub$learner %in% complex_learners & is.finite(sub$c_index_mean), , drop = FALSE]

    bs <- if (nrow(s_sub) > 0L) s_sub[which.max(s_sub$c_index_mean), ] else NULL
    bp <- if (nrow(p_sub) > 0L) p_sub[which.max(p_sub$c_index_mean), ] else NULL
    bc <- if (nrow(c_sub) > 0L) c_sub[which.max(c_sub$c_index_mean), ] else NULL

    ref_row <- l1_ref[l1_ref$study_id == sid, , drop = FALSE]
    sc_rows[[length(sc_rows) + 1L]] <- data.frame(
      study_id            = sid,
      cancer              = if (nrow(ref_row) > 0L) ref_row$cancer[1] else NA_character_,
      provenance_group    = if (nrow(ref_row) > 0L) ref_row$provenance_group[1] else NA_character_,
      is_multigene        = nrow(p_sub) > 0L,
      best_simple_learner = if (!is.null(bs)) bs$learner[1] else NA_character_,
      best_simple_c       = if (!is.null(bs)) bs$c_index_mean[1] else NA_real_,
      best_simple_sd      = if (!is.null(bs)) bs$c_index_sd[1] else NA_real_,
      best_simple_auc3    = if (!is.null(bs)) bs$auc_3y_mean[1] else NA_real_,
      best_simple_cal     = if (!is.null(bs)) bs$cal_slope_median[1] else NA_real_,
      best_pen_learner    = if (!is.null(bp)) bp$learner[1] else NA_character_,
      best_pen_c          = if (!is.null(bp)) bp$c_index_mean[1] else NA_real_,
      best_complex_learner= if (!is.null(bc)) bc$learner[1] else NA_character_,
      best_complex_c      = if (!is.null(bc)) bc$c_index_mean[1] else NA_real_,
      best_complex_sd     = if (!is.null(bc)) bc$c_index_sd[1] else NA_real_,
      best_complex_auc3   = if (!is.null(bc)) bc$auc_3y_mean[1] else NA_real_,
      best_complex_cal    = if (!is.null(bc)) bc$cal_slope_median[1] else NA_real_,
      diff_complex_minus_simple = if (!is.null(bc) && !is.null(bs)) bc$c_index_mean[1] - bs$c_index_mean[1] else NA_real_,
      diff_complex_minus_pen    = if (!is.null(bc) && !is.null(bp)) bc$c_index_mean[1] - bp$c_index_mean[1] else NA_real_,
      stringsAsFactors    = FALSE
    )
  }
  sc_df <- do.call(rbind, sc_rows)
  write.csv(sc_df, file.path(out_dir, "table_L3_simple_vs_complex.csv"), row.names = FALSE)

  # -------------------- 4. Build L1 vs L3 Inflation Table ---------------------
  inf_df <- merge(sc_df, l1_ref[, c("study_id", "l1_cindex", "l1_auc_1y", "l1_auc_3y",
                                    "l1_auc_5y", "l1_primary_val", "l1_primary_type")],
                  by = "study_id", all.x = TRUE)
  inf_df$l3_best_overall_c    <- pmax(inf_df$best_simple_c, inf_df$best_complex_c, na.rm = TRUE)
  inf_df$l3_best_overall_auc3 <- pmax(inf_df$best_simple_auc3, inf_df$best_complex_auc3, na.rm = TRUE)
  inf_df$l3_matched_primary   <- ifelse(grepl("AUC_3y", inf_df$l1_primary_type),
                                        inf_df$l3_best_overall_auc3,
                                        inf_df$l3_best_overall_c)
  inf_df$delta_primary        <- inf_df$l1_primary_val - inf_df$l3_matched_primary
  inf_df$delta_cindex         <- inf_df$l1_cindex - inf_df$l3_best_overall_c
  inf_df$delta_auc3           <- inf_df$l1_auc_3y - inf_df$l3_best_overall_auc3
  write.csv(inf_df, file.path(out_dir, "table_L1_vs_L3_inflation.csv"), row.names = FALSE)

  # -------------------- 5. Learner Ranking Across Multi-Gene Studies ----------
  mg_studies <- sc_df$study_id[sc_df$is_multigene]
  mg_sum <- l3_sum[l3_sum$study_id %in% mg_studies & l3_sum$learner != "Univariate_Cox", , drop = FALSE]
  rank_rows <- lapply(split(mg_sum, mg_sum$learner), function(d) {
    data.frame(
      learner          = d$learner[1],
      model_family     = d$model_family[1],
      n_studies        = nrow(d),
      mean_c_index     = mean(d$c_index_mean, na.rm = TRUE),
      sd_c_index       = sd(d$c_index_mean, na.rm = TRUE),
      median_c_index   = median(d$c_index_mean, na.rm = TRUE),
      iqr_c_index      = IQR(d$c_index_mean, na.rm = TRUE),
      mean_auc_3y      = mean(d$auc_3y_mean, na.rm = TRUE),
      median_cal_slope = median(d$cal_slope_median, na.rm = TRUE),
      mean_km_sig_prop = mean(d$prop_km_sig_0.05, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  rank_df <- do.call(rbind, rank_rows)
  rank_df <- rank_df[order(-rank_df$mean_c_index), , drop = FALSE]
  rownames(rank_df) <- NULL
  write.csv(rank_df, file.path(out_dir, "table_L3_learner_ranking.csv"), row.names = FALSE)

  # -------------------- 6. Run Statistical Tests & Save Report ----------------
  rpt <- c(
    "============================================================================",
    "PHASE L3 STATISTICAL SYNTHESIS REPORT",
    sprintf("Generated: %s | Studies included (k=%d): %s",
            format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
            length(studies_avail), paste(studies_avail, collapse = ", ")),
    "============================================================================",
    ""
  )

  # 6A. Simple vs Complex (All available studies)
  d_all <- sc_df$diff_complex_minus_simple
  ci_all <- boot_mean_ci(d_all)
  w_all  <- suppressWarnings(wilcox.test(sc_df$best_complex_c, sc_df$best_simple_c, paired = TRUE))
  t_all  <- t.test(sc_df$best_complex_c, sc_df$best_simple_c, paired = TRUE)
  p_perm_all <- paired_perm_p(d_all)
  tost02_all <- paired_tost(d_all, 0.02)
  tost03_all <- paired_tost(d_all, 0.03)

  rpt <- c(rpt,
    "--- 1. SIMPLE vs COMPLEX (ALL INCLUDED STUDIES, Best Simple vs Best Complex) ---",
    sprintf("k = %d studies | Simple wins: %d/%d | Complex wins: %d/%d",
            nrow(sc_df), sum(d_all < 0, na.rm = TRUE), nrow(sc_df),
            sum(d_all > 0, na.rm = TRUE), nrow(sc_df)),
    sprintf("Mean Simple C-index  : %.4f (SD=%.4f)", mean(sc_df$best_simple_c), sd(sc_df$best_simple_c)),
    sprintf("Mean Complex C-index : %.4f (SD=%.4f)", mean(sc_df$best_complex_c), sd(sc_df$best_complex_c)),
    sprintf("Mean Diff (Complex - Simple): %+.4f | 95%% Boot CI: [%+.4f, %+.4f]",
            ci_all["mean"], ci_all["lo"], ci_all["hi"]),
    sprintf("Paired Wilcoxon p = %.4f | Paired t-test p = %.4f | Exact Perm p = %.4f",
            w_all$p.value, t_all$p.value, p_perm_all),
    sprintf("Paired TOST (+/-0.02): p = %.4f (Equivalent=%s) | (+/-0.03): p = %.4f (Equivalent=%s)",
            tost02_all$p_tost, tost02_all$eq, tost03_all$p_tost, tost03_all$eq),
    ""
  )

  # 6B. Simple (Penalized Cox) vs Complex (Multi-gene sensitivity, excluding single-feature S13)
  sc_mg <- sc_df[sc_df$is_multigene, , drop = FALSE]
  d_mg  <- sc_mg$diff_complex_minus_pen
  ci_mg <- boot_mean_ci(d_mg)
  w_mg  <- suppressWarnings(wilcox.test(sc_mg$best_complex_c, sc_mg$best_pen_c, paired = TRUE))
  t_mg  <- t.test(sc_mg$best_complex_c, sc_mg$best_pen_c, paired = TRUE)
  p_perm_mg <- paired_perm_p(d_mg)
  tost02_mg <- paired_tost(d_mg, 0.02)

  rpt <- c(rpt,
    "--- 2. SENSITIVITY: PENALIZED LINEAR vs COMPLEX (MULTI-GENE STUDIES ONLY) ---",
    sprintf("k = %d multi-gene studies (%s)", nrow(sc_mg), paste(sc_mg$study_id, collapse = ", ")),
    sprintf("Mean Penalized C-index : %.4f (SD=%.4f)", mean(sc_mg$best_pen_c), sd(sc_mg$best_pen_c)),
    sprintf("Mean Complex C-index   : %.4f (SD=%.4f)", mean(sc_mg$best_complex_c), sd(sc_mg$best_complex_c)),
    sprintf("Mean Diff (Complex - Penalized): %+.4f | 95%% Boot CI: [%+.4f, %+.4f]",
            ci_mg["mean"], ci_mg["lo"], ci_mg["hi"]),
    sprintf("Paired Wilcoxon p = %.4f | Paired t-test p = %.4f | Exact Perm p = %.4f",
            w_mg$p.value, t_mg$p.value, p_perm_mg),
    sprintf("Paired TOST (+/-0.02): p = %.4f (Equivalent=%s)", tost02_mg$p_tost, tost02_mg$eq),
    ""
  )

  # 6C. Friedman test across 7 learners on multi-gene studies
  if (length(mg_studies) >= 3L) {
    wide_mat <- reshape(mg_sum[, c("study_id", "learner", "c_index_mean")],
                        idvar = "study_id", timevar = "learner", direction = "wide")
    mat_vals <- as.matrix(wide_mat[, -1, drop = FALSE])
    if (all(is.finite(mat_vals))) {
      fr <- friedman.test(mat_vals)
      rpt <- c(rpt,
        "--- 3. OMNIBUS FRIEDMAN TEST ACROSS ALL 7 LEARNERS (MULTI-GENE STUDIES) ---",
        sprintf("Friedman chi-squared = %.4f, df = %d, p = %.4f",
                fr$statistic, fr$parameter, fr$p.value),
        ""
      )
    }
  }

  # 6D. Performance Inflation (L1 Reported - L3 Clean Nested CV)
  inf_valid <- inf_df[is.finite(inf_df$delta_primary) & inf_df$l1_primary_type != "L2_Test_C", , drop = FALSE]
  if (nrow(inf_valid) >= 3L) {
    ci_inf <- boot_mean_ci(inf_valid$delta_primary)
    w_inf  <- suppressWarnings(wilcox.test(inf_valid$l1_primary_val, inf_valid$l3_matched_primary,
                                           paired = TRUE, alternative = "greater"))
    t_inf  <- t.test(inf_valid$l1_primary_val, inf_valid$l3_matched_primary,
                     paired = TRUE, alternative = "greater")
    p_perm_inf <- paired_perm_p(inf_valid$delta_primary)
    rpt <- c(rpt,
      "--- 4. PERFORMANCE INFLATION (Delta = Reported L1 - Clean Nested-CV L3) ---",
      sprintf("k = %d studies with reported L1 primary discrimination (%s)",
              nrow(inf_valid), paste(inf_valid$study_id, collapse = ", ")),
      sprintf("Mean Reported L1 : %.4f | Mean Clean L3 : %.4f",
              mean(inf_valid$l1_primary_val), mean(inf_valid$l3_matched_primary)),
      sprintf("Mean Inflation (Delta): %+.4f | Median: %+.4f | 95%% Boot CI: [%+.4f, %+.4f]",
              ci_inf["mean"], median(inf_valid$delta_primary), ci_inf["lo"], ci_inf["hi"]),
      sprintf("One-sided Wilcoxon p = %.4f | One-sided t-test p = %.4f | Two-sided Exact Perm p = %.4f",
              w_inf$p.value, t_inf$p.value, p_perm_inf),
      ""
    )
  }

  # 6E. Provenance Stratification (Archived vs Reconstructed Xena)
  rpt <- c(rpt, "--- 5. PROVENANCE STRATIFICATION (ARCHIVED REPO vs XENA RECONSTRUCTED) ---")
  for (pg in unique(inf_df$provenance_group)) {
    sub_p <- inf_df[inf_df$provenance_group == pg, , drop = FALSE]
    rpt <- c(rpt, sprintf("  [%s] k=%d (%s) | Mean L3 Best C=%.4f | Mean (Complex-Simple)=%+.4f",
                          pg, nrow(sub_p), paste(sub_p$study_id, collapse = ","),
                          mean(sub_p$l3_best_overall_c, na.rm = TRUE),
                          mean(sub_p$diff_complex_minus_simple, na.rm = TRUE)))
  }

  writeLines(rpt, file.path(out_dir, "stats_report_L3_full.txt"))
  cat(paste(rpt, collapse = "\n"), "\n")

  # -------------------- 7. Publication Theme (Nature/Lancet Style) ------------
  theme_pub <- function(base_size = 11) {
    theme_bw(base_size = base_size) +
      theme(
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        strip.background   = element_rect(fill = "#F0F4F8", color = "#CBD5E1"),
        strip.text         = element_text(face = "bold", color = "#0F172A"),
        plot.title         = element_text(face = "bold", size = base_size + 2, color = "#0F172A"),
        plot.subtitle      = element_text(size = base_size - 0.5, color = "#475569"),
        axis.title         = element_text(face = "bold", color = "#1E293B"),
        axis.text          = element_text(color = "#334155"),
        legend.position    = "bottom",
        legend.title       = element_text(face = "bold")
      )
  }

  save_fig <- function(plot_obj, filename_base, width_in, height_in) {
    png_fp <- file.path(out_dir, paste0(filename_base, "_600dpi.png"))
    pdf_fp <- file.path(out_dir, paste0(filename_base, "_600dpi.pdf"))
    ggsave(png_fp, plot = plot_obj, width = width_in, height = height_in,
           units = "in", dpi = dpi, bg = "white")
    ggsave(pdf_fp, plot = plot_obj, width = width_in, height = height_in,
           units = "in", device = "pdf", bg = "white")
    cat(sprintf("[SAVED 600 DPI] %s (.png & .pdf)\n", filename_base))
  }

  # -------------------- FIGURE 1: L2 Reproducibility Barriers -----------------
  barriers_df <- data.frame(
    barrier = factor(
      c("Undefined Objects / Schema Bug",
        "Code-Manuscript Mismatch",
        "Hardcoded Local Paths",
        "Fatal R Syntax / Parse Error",
        "Private / Obsolete Package",
        "Environment Documented (Positive)",
        "Out-of-the-Box Raw Execution Pass"),
      levels = rev(c("Undefined Objects / Schema Bug",
                     "Code-Manuscript Mismatch",
                     "Hardcoded Local Paths",
                     "Fatal R Syntax / Parse Error",
                     "Private / Obsolete Package",
                     "Environment Documented (Positive)",
                     "Out-of-the-Box Raw Execution Pass"))
    ),
    count = c(16, 12, 11, 7, 4, 3, 0),
    pct   = c(84.2, 63.2, 57.9, 36.8, 21.1, 15.8, 0.0),
    type  = c("Failure Barrier", "Failure Barrier", "Failure Barrier",
              "Failure Barrier", "Failure Barrier", "Positive Practice", "Execution Outcome")
  )

  p1 <- ggplot(barriers_df, aes(x = barrier, y = pct, fill = type)) +
    geom_col(width = 0.68, color = "#1E293B", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%d/19 (%.1f%%)", count, pct)),
              hjust = -0.1, size = 3.5, fontface = "bold", color = "#0F172A") +
    coord_flip(ylim = c(0, 105)) +
    scale_fill_manual(values = c("Failure Barrier" = "#D95F02",
                                 "Positive Practice" = "#1B9E77",
                                 "Execution Outcome" = "#7570B3")) +
    labs(
      title = "Computational Reproducibility Audit (Phase L2, n = 19 Code-Matched Studies)",
      subtitle = "0/19 (0.0%) passed out-of-the-box execution; 9/19 (47.4%) were reconstructed/audited after intervention",
      x = NULL, y = "Prevalence Across Code-Matched Studies (%)", fill = "Category"
    ) +
    theme_pub(11)
  save_fig(p1, "Fig1_L2_Reproducibility_Barriers", 8.5, 5.0)

  # -------------------- FIGURE 2: L1 vs L3 Inflation Dumbbell -----------------
  inf_plot <- inf_df[is.finite(inf_df$delta_primary) & inf_df$l1_primary_type != "L2_Test_C", , drop = FALSE]
  if (nrow(inf_plot) > 0L) {
    inf_plot$label <- paste0(inf_plot$study_id, " (", inf_plot$cancer, " | ", inf_plot$l1_primary_type, ")")
    inf_plot <- inf_plot[order(inf_plot$delta_primary), , drop = FALSE]
    inf_plot$label <- factor(inf_plot$label, levels = inf_plot$label)

    p2 <- ggplot(inf_plot, aes(y = label)) +
      geom_segment(aes(x = l3_matched_primary, xend = l1_primary_val, yend = label),
                   color = "#64748B", linewidth = 1.2) +
      geom_point(aes(x = l1_primary_val, color = "Reported (Phase L1)"), size = 4.0) +
      geom_point(aes(x = l3_matched_primary, color = "Clean Nested CV (Phase L3)"), size = 4.0) +
      geom_text(aes(x = (l1_primary_val + l3_matched_primary) / 2,
                    label = sprintf("Delta = %+.3f", delta_primary)),
                vjust = -0.85, size = 3.2, fontface = "bold", color = "#B91C1C") +
      geom_vline(xintercept = 0.50, linetype = "dashed", color = "#94A3B8") +
      scale_color_manual(values = c("Reported (Phase L1)" = "#DC2626",
                                    "Clean Nested CV (Phase L3)" = "#2563EB")) +
      scale_x_continuous(limits = c(0.45, 1.02), breaks = seq(0.5, 1.0, 0.1)) +
      labs(
        title = "Performance Inflation Exposed by Leakage-Resistant Nested CV (Phase L3)",
        subtitle = "Comparison of reported L1 discrimination vs. best out-of-fold 5x5 nested CV performance",
        x = "Discrimination Metric (C-index or 3-Year Time-Dependent AUC)",
        y = NULL, color = "Evaluation Stage"
      ) +
      theme_pub(11)
    save_fig(p2, "Fig2_L1_vs_L3_Inflation_Dumbbell", 8.5, max(4.2, 0.85 * nrow(inf_plot) + 1.8))
  }

  # -------------------- FIGURE 3: Simple vs Complex Benchmark -----------------
  plot_learners <- l3_sum[is.finite(l3_sum$c_index_mean), , drop = FALSE]
  plot_learners$learner <- factor(
    plot_learners$learner,
    levels = c("Ridge_Cox", "ElasticNet", "LASSO_min", "LASSO_1se",
               "Stepwise_Cox", "Univariate_Cox", "GBM_Cox", "RSF")
  )

  p3 <- ggplot(plot_learners, aes(x = learner, y = c_index_mean, color = model_family)) +
    geom_hline(yintercept = 0.50, linetype = "dashed", color = "#94A3B8") +
    geom_errorbar(aes(ymin = c_index_mean - c_index_sd, ymax = c_index_mean + c_index_sd),
                  width = 0.22, linewidth = 0.6) +
    geom_point(size = 2.8) +
    facet_wrap(~ study_id, scales = "free_x", ncol = 4) +
    scale_color_manual(values = c("Simple" = "#1D4ED8",
                                  "Complex" = "#D97706",
                                  "Univariate" = "#059669")) +
    labs(
      title = "Simple Linear vs. Complex Nonlinear Learners Under Zero-Leakage Nested CV",
      subtitle = "Points show mean C-index across 25 outer test folds (5 repeats x 5 folds); error bars show +/- 1 SD",
      x = NULL, y = "Out-of-Fold Harrell's C-index", color = "Model Family"
    ) +
    theme_pub(10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8.5))
  save_fig(p3, "Fig3_L3_Simple_vs_Complex_Benchmark", 10.5, 6.2)

  # -------------------- FIGURE 4: Fold Stability & Calibration ----------------
  # Calibration slope plotted for log-hazard learners (Cox-family + GBM_Cox;
  # RSF outputs cumulative hazard/mortality scale rather than log-hazard LP).
  cal_df <- l3_sum[l3_sum$learner != "RSF" & is.finite(l3_sum$cal_slope_median), , drop = FALSE]
  cal_df$learner <- factor(
    cal_df$learner,
    levels = c("Ridge_Cox", "ElasticNet", "LASSO_min", "LASSO_1se",
               "Stepwise_Cox", "Univariate_Cox", "GBM_Cox")
  )

  p4 <- ggplot(cal_df, aes(x = learner, y = cal_slope_median, fill = model_family)) +
    geom_hline(yintercept = 1.0, linetype = "dashed", color = "#DC2626", linewidth = 0.7) +
    geom_boxplot(alpha = 0.45, outlier.shape = NA, width = 0.55) +
    geom_jitter(aes(color = model_family), width = 0.14, size = 2.6, alpha = 0.9) +
    scale_fill_manual(values  = c("Simple" = "#3B82F6", "Complex" = "#F59E0B", "Univariate" = "#10B981")) +
    scale_color_manual(values = c("Simple" = "#1E3A8A", "Complex" = "#B45309", "Univariate" = "#047857")) +
    labs(
      title = "Out-of-Fold Calibration Slope Across Studies (Phase L3 Nested CV)",
      subtitle = "Red dashed line indicates ideal calibration (slope = 1.0); RSF excluded from log-hazard slope scale",
      x = "Learner", y = "Median Out-of-Fold Calibration Slope",
      fill = "Model Family", color = "Model Family"
    ) +
    theme_pub(11) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_fig(p4, "Fig4_L3_Calibration_Slope", 8.5, 5.2)

  cat("\n[ALL DONE] Statistical tables & 600 DPI figures saved to:\n  ", out_dir, "\n")
}

run_l3_stats_and_plots()
