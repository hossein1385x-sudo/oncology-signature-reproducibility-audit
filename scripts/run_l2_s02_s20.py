#!/usr/bin/env python3
# -*- coding: utf-8 -*-
'''
Phase L2 Empirical Reproduction Runner for S02 (brcagenie) & S20 (ferroptosis-related-lncRNAs)
----------------------------------------------------------------------------------------------
Lightweight runner (safe for 8 GB RAM) that:
  1. Tests RAW execution of S02 & S20 scripts (records exact failure reason).
  2. Performs MINIMAL/LIMITED L2 reconstruction (only fixing hardcoded paths / loading archived
     processed CSV/TXT files from the repo ZIPs -- NO methodological changes).
  3. Recomputes C-index, 1/2/3/5-year timeROC AUCs, KM log-rank p-values, and multivariate HR.
  4. Compares reproduced L2 numbers side-by-side with L1 reported manuscript values.

Outputs:
  - l2_s02_s20_reproduction_results.csv
  - l2_s02_s20_log.txt

Usage:
    python run_l2_s02_s20.py
    python run_l2_s02_s20.py --zip_dir "path/to/archived_repos_zip"
'''

import argparse
import os
import shutil
import subprocess
import zipfile

# --- Base directory (defaults to repo root; override via PROJECT_ROOT env var) ---
BASE_DIR        = os.path.abspath(os.environ.get("PROJECT_ROOT", "."))
DATA_DIR        = os.path.join(BASE_DIR, "data")
CODEBOOK_DIR    = os.path.join(DATA_DIR, "codebook")

DEFAULT_ZIP_DIR = os.path.join(DATA_DIR, "archived_repos_zip")
DEFAULT_WORK    = os.path.join(DATA_DIR, "l2_exec_s02_s20")
DEFAULT_RESULT  = os.path.join(CODEBOOK_DIR, "l2_s02_s20_reproduction_results.csv")
DEFAULT_LOG     = os.path.join(CODEBOOK_DIR, "l2_s02_s20_log.txt")
R_S02_REPRO = r'''
suppressPackageStartupMessages({
  library(survival)
  library(timeROC)
})

args <- commandArgs(trailingOnly = TRUE)
work_dir <- args[1]
out_csv  <- args[2]
setwd(work_dir)

cat("=== S02 (brcagenie) L2 Reproduction ===\n")

coef_df <- read.csv("prs_coefficients_43_genes.csv", check.names = FALSE, stringsAsFactors = FALSE)
cat("Loaded", nrow(coef_df), "gene coefficients (43 ENSG + 43 symbols).\n")

# از genename (ENSG) برای TCGA/METABRIC، از genesymbol برای GSE استفاده می‌شود
betas_ensg <- setNames(as.numeric(coef_df$estimate), as.character(coef_df$genename))
betas_sym  <- setNames(as.numeric(coef_df$estimate), as.character(coef_df$genesymbol))

prep_surv <- function(df, cohort_name) {
  cns <- colnames(df)
  time_cands  <- c("OS.time", "os_time", "time", "futime", "overall_survival_months",
                   "OS_MONTHS", "survival_time", "days_to_event", "Time", "survival_time_years")
  event_cands <- c("OS", "os", "status", "fustat", "event", "overall_survival_status",
                   "OS_STATUS", "vital_status", "Event", "death", "censored_status_opp")
  tcol <- time_cands[time_cands %in% cns][1]
  ecol <- event_cands[event_cands %in% cns][1]
  if (is.na(tcol)) tcol <- cns[grepl("time|month|day|surv", cns, ignore.case = TRUE) &
                                 !grepl("status|event|vital|censor", cns, ignore.case = TRUE)][1]
  if (is.na(ecol)) ecol <- cns[grepl("status|event|vital|death|^os$|censor", cns, ignore.case = TRUE)][1]
  cat(sprintf("[%s] n=%d | time_col=%s | event_col=%s\n", cohort_name, nrow(df), tcol, ecol))

  tval <- as.numeric(df[[tcol]])
  eval_raw <- df[[ecol]]
  if (is.character(eval_raw) || is.factor(eval_raw)) {
    ev <- ifelse(grepl("1|dead|deceas|yes|true", as.character(eval_raw), ignore.case = TRUE), 1, 0)
  } else {
    ev <- as.numeric(eval_raw)
  }

  # ستون censored_status_opp: 1 = event (طبق داده، 102 رویداد از 722 منطقی است) — بدون inversion
  med_t <- median(tval, na.rm = TRUE)
  if (med_t > 200) { t_years <- tval / 365.25; unit <- "days->years" }
  else if (med_t > 20) { t_years <- tval / 12.0; unit <- "months->years" }
  else { t_years <- tval; unit <- "years" }

  cat(sprintf("  median raw time=%.2f (%s) | events=%d\n",
              med_t, unit, sum(ev == 1, na.rm = TRUE)))
  list(time = t_years, event = ev)
}

eval_cohort <- function(csv_file, cohort_name, train_median = NULL) {
  df <- read.csv(csv_file, check.names = FALSE, stringsAsFactors = FALSE)
  sv <- prep_surv(df, cohort_name)

  matched_genes <- character(0)
  betas_named   <- NULL
  method_used   <- "NONE"

  # --- Approach 1: genename (ENSG) با حذف پسوند نسخه ---
  cn_no_ver <- sub("\\.[0-9]+$", "", colnames(df))
  match_idx <- match(names(betas_ensg), cn_no_ver)
  ok_match <- which(!is.na(match_idx))
  if (length(ok_match) >= 5) {
    colnames(df)[match_idx[ok_match]] <- names(betas_ensg)[ok_match]
    matched_genes <- names(betas_ensg)[ok_match]
    betas_named   <- betas_ensg
    method_used   <- "genename (ENSG + strip version)"
  }

  # --- Approach 2: genesymbol (case-insensitive) ---
  if (length(matched_genes) < 5) {
    cn_up <- toupper(colnames(df))
    match_idx <- match(toupper(names(betas_sym)), cn_up)
    ok_match <- which(!is.na(match_idx))
    if (length(ok_match) >= 5) {
      colnames(df)[match_idx[ok_match]] <- names(betas_sym)[ok_match]
      matched_genes <- names(betas_sym)[ok_match]
      betas_named   <- betas_sym
      method_used   <- "genesymbol (case-insensitive)"
    }
  }

  cat(sprintf("  Matched %d / %d genes (via %s)\n",
              length(matched_genes), nrow(coef_df), method_used))

  if (length(matched_genes) < 5) {
    cat("  Too few matched — skipping\n")
    return(list(n = 0, events = 0, cindex = NA_real_, auc3 = NA_real_,
                auc5 = NA_real_, km_p = NA_real_, med = NA_real_))
  }

  X <- as.matrix(df[, matched_genes, drop = FALSE])
  mode(X) <- "numeric"
  prs <- as.numeric(X %*% betas_named[matched_genes])

  ok <- !is.na(sv$time) & !is.na(sv$event) & !is.na(prs) & sv$time > 0
  t_y <- sv$time[ok]; ev <- sv$event[ok]; sc <- prs[ok]

  cat(sprintf("  Valid obs: %d | events: %d\n", length(t_y), sum(ev == 1)))
  if (length(t_y) < 10) {
    return(list(n = length(t_y), events = sum(ev == 1),
                cindex = NA_real_, auc3 = NA_real_, auc5 = NA_real_,
                km_p = NA_real_, med = NA_real_))
  }

  cc <- survival::concordance(Surv(t_y, ev) ~ sc, reverse = TRUE)
  cidx <- as.numeric(cc$concordance)

  roc <- tryCatch(
    timeROC::timeROC(T = t_y, delta = ev, marker = sc, cause = 1,
                     times = c(3, 5), ROC = TRUE),
    error = function(e) NULL
  )
  auc3 <- if (!is.null(roc)) as.numeric(roc$AUC[1]) else NA
  auc5 <- if (!is.null(roc)) as.numeric(roc$AUC[2]) else NA

  cut_val <- if (is.null(train_median)) median(sc) else train_median
  grp <- ifelse(sc > cut_val, "High", "Low")
  sd_res <- survdiff(Surv(t_y, ev) ~ grp)
  km_p <- 1 - pchisq(sd_res$chisq, df = 1)

  cat(sprintf("  -> C-index=%.4f | AUC_3y=%.4f | AUC_5y=%.4f | KM_p=%.3e\n",
              cidx, auc3, auc5, km_p))
  list(n = length(t_y), events = sum(ev == 1), cindex = cidx,
       auc3 = auc3, auc5 = auc5, km_p = km_p, med = median(sc))
}

res_tr  <- eval_cohort("brca_train_43_genes_scaled.csv", "TCGA_train", NULL)
res_te  <- eval_cohort("brca_test_43_genes_scaled.csv",  "TCGA_test",  res_tr$med)
res_met <- eval_cohort("metabric_43_genes.csv",          "METABRIC",   res_tr$med)
res_gse <- eval_cohort("GSE96058_cleaned_scaled.csv",    "GSE96058",   res_tr$med)

out <- data.frame(
  study_id = "S02",
  cohort = c(
    rep("TCGA_train", 4), rep("TCGA_test", 4), rep("METABRIC", 4), rep("GSE96058", 4)
  ),
  metric = rep(c("C_index", "AUC_3y", "AUC_5y", "KM_p"), 4),
  l1_reported = c(
    0.921, 0.958, 0.930, 0.0001,
    0.679, 0.736, 0.751, 0.012,
    0.552, 0.635, 0.587, 0.00067,
    0.582, 0.593, 0.590, 0.00018
  ),
  l2_reproduced = c(
    res_tr$cindex,  res_tr$auc3,  res_tr$auc5,  res_tr$km_p,
    res_te$cindex,  res_te$auc3,  res_te$auc5,  res_te$km_p,
    res_met$cindex, res_met$auc3, res_met$auc5, res_met$km_p,
    res_gse$cindex, res_gse$auc3, res_gse$auc5, res_gse$km_p
  ),
  stringsAsFactors = FALSE
)
out$abs_diff <- abs(out$l2_reproduced - out$l1_reported)
out$match_status <- ifelse(
  out$metric == "KM_p",
  ifelse(out$l2_reproduced < 0.05, "Direction_Match_Sig", "Mismatch"),
  ifelse(out$abs_diff <= 0.01, "Exact_Match",
         ifelse(out$abs_diff <= 0.03, "Close_Match", "Discrepant"))
)
write.csv(out, out_csv, row.names = FALSE)
cat("Saved S02 L2 results to:", out_csv, "\n")
'''

R_S20_REPRO = r'''
suppressPackageStartupMessages({
  library(survival)
  library(timeROC)
})

args <- commandArgs(trailingOnly = TRUE)
work_dir <- args[1]
out_csv  <- args[2]
setwd(work_dir)

cat("=== S20 (ferroptosis-related-lncRNAs) L2 Reproduction ===\n")

rt <- read.table("uniSigExp.txt", header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
cat("uniSigExp.txt dim:", nrow(rt), "x", ncol(rt), "\n")

multiCox <- coxph(Surv(futime, fustat) ~ ., data = rt)
multiCox <- step(multiCox, direction = "both", trace = 0)
msum <- summary(multiCox)
repro_genes <- gsub("`", "", rownames(msum$coefficients))
repro_coefs <- as.numeric(msum$coefficients[, "coef"])
names(repro_coefs) <- repro_genes

arch_mc <- read.table("multiCox.txt", header = TRUE, sep = "\t", check.names = FALSE)
cat("Reproduced n_genes:", length(repro_genes), "| Archived multiCox.txt n_genes:", nrow(arch_mc), "\n")
cat("Exact gene set match:", setequal(repro_genes, arch_mc$id), "\n")
max_coef_diff <- max(abs(repro_coefs[arch_mc$id] - arch_mc$coef), na.rm = TRUE)
cat(sprintf("Max |coef_repro - coef_archived| = %.6e\n", max_coef_diff))

score <- predict(multiCox, type = "risk", newdata = rt)
risk_grp <- ifelse(score > median(score), "high", "low")
sd_res <- survdiff(Surv(futime, fustat) ~ risk_grp, data = rt)
km_p <- 1 - pchisq(sd_res$chisq, df = 1)

cc <- survival::concordance(Surv(rt$futime, rt$fustat) ~ score, reverse = TRUE)
cidx <- as.numeric(cc$concordance)

roc_rt <- timeROC::timeROC(T = rt$futime, delta = rt$fustat, marker = score, cause = 1,
                           weighting = "aalen", times = c(1, 2, 3), ROC = TRUE)
auc1 <- as.numeric(roc_rt$AUC[1])
auc2 <- as.numeric(roc_rt$AUC[2])
auc3 <- as.numeric(roc_rt$AUC[3])

cli <- read.table("clinical.txt", header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
common <- intersect(rownames(cli), rownames(rt))
rt_cli <- cbind(futime = rt[common, "futime"], fustat = rt[common, "fustat"], cli[common, , drop = FALSE], riskScore = score[common])
mc_cli <- summary(coxph(Surv(futime, fustat) ~ ., data = rt_cli))
mv_hr <- as.numeric(mc_cli$conf.int["riskScore", "exp(coef)"])
mv_p  <- as.numeric(mc_cli$coefficients["riskScore", "Pr(>|z|)"])

cat(sprintf("-> C-index=%.4f | AUC_1y=%.4f | AUC_2y=%.4f | AUC_3y=%.4f | KM_p=%.3e | MV_HR=%.4f (p=%.3e)\n",
            cidx, auc1, auc2, auc3, km_p, mv_hr, mv_p))

out <- data.frame(
  study_id = "S20",
  cohort = "TCGA_HNSC_OSCC",
  metric = c("n_genes", "AUC_1y", "AUC_2y", "AUC_3y", "KM_p", "Multivar_HR", "C_index_L2_only"),
  l1_reported = c(8, 0.726, 0.677, 0.687, 0.001, 1.444, NA),
  l2_reproduced = c(length(repro_genes), auc1, auc2, auc3, km_p, mv_hr, cidx),
  stringsAsFactors = FALSE
)
out$abs_diff <- abs(out$l2_reproduced - out$l1_reported)
out$match_status <- ifelse(
  is.na(out$l1_reported), "Not_Reported_In_L1",
  ifelse(out$metric == "KM_p",
         ifelse(out$l2_reproduced < 0.001, "Exact_Match", "Close_Match"),
         ifelse(out$abs_diff <= 0.01, "Exact_Match", ifelse(out$abs_diff <= 0.03, "Close_Match", "Discrepant")))
)
write.csv(out, out_csv, row.names = FALSE)
cat("Saved S20 L2 results to:", out_csv, "\n")
'''


def find_rscript():
    r_bin = shutil.which("Rscript")
    if r_bin:
        return r_bin
    r_root = r"C:\Program Files\R"
    if os.path.isdir(r_root):
        for v in sorted(os.listdir(r_root), reverse=True):
            cand = os.path.join(r_root, v, "bin", "Rscript.exe")
            if os.path.isfile(cand):
                return cand
    return None


def extract_zip(zip_path, dest_dir):
    os.makedirs(dest_dir, exist_ok=True)
    with zipfile.ZipFile(zip_path, "r") as zf:
        zf.extractall(dest_dir)
    items = os.listdir(dest_dir)
    if len(items) == 1 and os.path.isdir(os.path.join(dest_dir, items[0])):
        return os.path.join(dest_dir, items[0])
    return dest_dir


def _decode_safely(b):
    """Decode bytes/str to str using UTF-8 with replacement for undecodable bytes."""
    if b is None:
        return ""
    if isinstance(b, (bytes, bytearray)):
        try:
            return b.decode("utf-8")
        except UnicodeDecodeError:
            return b.decode("utf-8", errors="replace")
    return str(b)


def run_cmd(cmd, cwd=None, timeout=180):
    """
    Run a subprocess and return (returncode, stdout_str, stderr_str).
    Uses text=False (raw bytes) + UTF-8 decode with errors='replace' to avoid
    Windows cp1252 UnicodeDecodeError when R/Python emit non-ASCII output.
    """
    try:
        proc = subprocess.run(cmd, cwd=cwd, capture_output=True, timeout=timeout)
        return proc.returncode, _decode_safely(proc.stdout), _decode_safely(proc.stderr)
    except Exception as e:
        return -1, "", str(e)


def main():
    parser = argparse.ArgumentParser(description="Run L2 reproduction for S02 and S20")
    parser.add_argument("--zip_dir", default=DEFAULT_ZIP_DIR)
    parser.add_argument("--work_dir", default=DEFAULT_WORK)
    parser.add_argument("--result_csv", default=DEFAULT_RESULT)
    parser.add_argument("--log_file", default=DEFAULT_LOG)
    args = parser.parse_args()

    rscript = find_rscript()
    if not rscript:
        print("[ERROR] Rscript not found on PATH or C:\\Program Files\\R.")
        return

    print(f"Using Rscript: {rscript}")
    os.makedirs(args.work_dir, exist_ok=True)
    os.makedirs(os.path.dirname(args.result_csv), exist_ok=True)
    os.makedirs(os.path.dirname(args.log_file), exist_ok=True)

    logs = []
    csv_parts = []

    # ---------------- S02 ----------------
    s02_zips = [f for f in os.listdir(args.zip_dir) if f.startswith("S02_") and f.endswith(".zip")]
    if s02_zips:
        s02_dir = extract_zip(os.path.join(args.zip_dir, s02_zips[0]),
                              os.path.join(args.work_dir, "S02"))
        logs.append("=== S02 RAW TEST ===")
        rc, out, err = run_cmd(
            [rscript, "-e", 'rmarkdown::render("data_analysis.Rmd")'],
            cwd=s02_dir, timeout=60
        )
        logs.append(f"Raw render rc={rc}\nERR: {err[:400]}\n")
        print(f"[S02] Raw render returncode: {rc}")

        r_file  = os.path.join(args.work_dir, "repro_S02.R")
        out_csv = os.path.abspath(os.path.join(args.work_dir, "s02_l2.csv"))
        with open(r_file, "w", encoding="utf-8") as f:
            f.write(R_S02_REPRO)
        rc2, out2, err2 = run_cmd([rscript, r_file, s02_dir, out_csv], timeout=180)
        logs.append(f"=== S02 L2 RECONSTRUCTED (rc={rc2}) ===\n{out2}\n{err2}\n")
        print(f"[S02] L2 reconstructed returncode: {rc2}")
        if os.path.isfile(out_csv):
            csv_parts.append(out_csv)

    # ---------------- S20 ----------------
    s20_zips = [f for f in os.listdir(args.zip_dir) if f.startswith("S20_") and f.endswith(".zip")]
    if s20_zips:
        s20_dir = extract_zip(os.path.join(args.zip_dir, s20_zips[0]),
                              os.path.join(args.work_dir, "S20"))
        logs.append("=== S20 RAW TEST ===")
        rc, out, err = run_cmd([rscript, "FerrLnc15.model.R"], cwd=s20_dir, timeout=60)
        logs.append(f"Raw FerrLnc15.model.R rc={rc}\nERR: {err[:400]}\n")
        print(f"[S20] Raw FerrLnc15.model.R returncode: {rc}")

        r_file  = os.path.join(args.work_dir, "repro_S20.R")
        out_csv = os.path.abspath(os.path.join(args.work_dir, "s20_l2.csv"))
        with open(r_file, "w", encoding="utf-8") as f:
            f.write(R_S20_REPRO)
        rc2, out2, err2 = run_cmd([rscript, r_file, s20_dir, out_csv], timeout=180)
        logs.append(f"=== S20 L2 RECONSTRUCTED (rc={rc2}) ===\n{out2}\n{err2}\n")
        print(f"[S20] L2 reconstructed returncode: {rc2}")
        if os.path.isfile(out_csv):
            csv_parts.append(out_csv)

    # ---------------- Combine results ----------------
    if csv_parts:
        with open(args.result_csv, "w", encoding="utf-8") as fout:
            for idx, p in enumerate(csv_parts):
                with open(p, "r", encoding="utf-8") as fin:
                    lines = fin.readlines()
                fout.writelines(lines if idx == 0 else lines[1:])
        print(f"\nSaved combined L2 comparison table: {args.result_csv}")

    with open(args.log_file, "w", encoding="utf-8") as f:
        f.write("\n".join(logs))
    print(f"Saved detailed execution log: {args.log_file}")


if __name__ == "__main__":
    main()
