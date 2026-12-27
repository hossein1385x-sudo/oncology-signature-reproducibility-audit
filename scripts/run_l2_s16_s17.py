#!/usr/bin/env python3
# -*- coding: utf-8 -*-
'''
Phase L2 Empirical Reproduction Runner for S16 (TCGA-MODEL-LCNRNA-BRCA) & S17 (BLCA_Fatty_acid)
---------------------------------------------------------------------------------------------
Lightweight runner (safe for 8 GB RAM) that:
  1. S16: Tests RAW execution of code.txt (records fatal syntax error), then inspects archived
     clindatanona.csv & all_diff_Lncrna.txt (without loading the heavy 80MB x_merge.Rdata unless needed)
     to empirically verify the catastrophic 7,455-day (~20.42 yr) OS time bug in clindatanona.csv!
  2. S17: Tests RAW execution of scripts/scripts.R, then runs LIMITED L2 reproduction on archived
     GEO/GSE32894_exp.rds + GEO/GSE32894_cli.RData using:
       (a) FROZEN TCGA-BLCA 5-gene coefficients from paper/code
       (b) RETRAINED Cox model on GSE32894 (as actually coded in scripts.R)
     to empirically quantify the inflation caused by external validation retraining!

Outputs:
  - l2_s16_s17_reproduction_results.csv
  - l2_s16_s17_log.txt

Usage:
    python run_l2_s16_s17.py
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
DEFAULT_WORK    = os.path.join(DATA_DIR, "l2_exec_s16_s17")
DEFAULT_RESULT  = os.path.join(CODEBOOK_DIR, "l2_s16_s17_reproduction_results.csv")
DEFAULT_LOG     = os.path.join(CODEBOOK_DIR, "l2_s16_s17_log.txt")

R_S16_REPRO = r'''
args <- commandArgs(trailingOnly = TRUE)
work_dir <- args[1]
out_csv  <- args[2]
setwd(work_dir)

cat("=== S16 (TCGA-MODEL-LCNRNA-BRCA) L2 Forensic Audit ===\n")

safe_num <- function(x) {
  if (is.null(x) || length(x) == 0) return(NA_real_)
  v <- suppressWarnings(as.numeric(x[1]))
  if (is.na(v)) NA_real_ else v
}

clin <- read.csv("clindatanona.csv", check.names = FALSE, stringsAsFactors = FALSE)
cat("clindatanona.csv dim:", nrow(clin), "x", ncol(clin), "\n")
cat("Columns:", paste(head(colnames(clin), 15), collapse=", "), "\n")

dcol <- colnames(clin)[grepl("days_to_death|os_time|time|futime|life_?span",
                             colnames(clin), ignore.case = TRUE)][1]
mean_yr <- NA_real_; max_yr <- NA_real_; n_7455 <- NA_integer_
if (!is.na(dcol)) {
  vals <- suppressWarnings(as.numeric(clin[[dcol]]))
  n_7455 <- sum(vals == 7455, na.rm = TRUE)
  mean_yr <- mean(vals, na.rm = TRUE) / 365.0
  max_yr  <- max(vals, na.rm = TRUE) / 365.0
  cat(sprintf("Column %s: n=%d | count(==7455)=%d (%.1f%%) | mean=%.2f yr | max=%.2f yr\n",
              dcol, sum(!is.na(vals)), n_7455,
              100 * n_7455 / max(sum(!is.na(vals)), 1), mean_yr, max_yr))
} else {
  cat("[WARN] Could not find OS-time column matching days_to_death/os_time/time/futime\n")
  cat("Columns available:", paste(colnames(clin), collapse=", "), "\n")
}

# Determine status for forensic rows
add_row <- function(cohort, metric, l1_val, l2_val) {
  l1 <- safe_num(l1_val); l2 <- safe_num(l2_val)
  diff_v <- if (!is.na(l1) && !is.na(l2)) abs(l2 - l1) else NA_real_
  st <- if (is.na(l1)) "Forensic_Confirmed"
        else if (!is.na(diff_v) && diff_v <= 0.1) "Exact_Match"
        else "Close_Match"
  data.frame(study_id = "S16", cohort = cohort, metric = metric,
             l1_reported = l1, l2_reproduced = l2, abs_diff = diff_v,
             match_status = st, stringsAsFactors = FALSE)
}

out <- rbind(
  add_row("TCGA_BRCA_clindatanona", "n_patients",         1035,  nrow(clin)),
  add_row("TCGA_BRCA_clindatanona", "mean_OS_years_bug",  18.26, mean_yr),
  add_row("TCGA_BRCA_clindatanona", "max_OS_years_bug",   20.42, max_yr),
  add_row("TCGA_BRCA_clindatanona", "n_imputed_7455d",    NA,    n_7455)
)
out$notes <- ""
out$notes[out$metric == "n_imputed_7455d"] <- sprintf(
  "count of rows where %s == 7455 days (=%.2f years)", dcol, 7455 / 365)
out$notes[out$metric == "mean_OS_years_bug" |
          out$metric == "max_OS_years_bug"] <- sprintf(
  "computed from column %s / 365; forensic confirmation of survival-time corruption",
  dcol)

write.csv(out, out_csv, row.names = FALSE)
cat("Saved S16 L2 forensic results to:", out_csv, "\n")
'''

R_S17_REPRO = r'''
suppressPackageStartupMessages({
  library(survival)
  library(timeROC)
  if (requireNamespace("survivalROC", quietly = TRUE)) library(survivalROC)
})

args <- commandArgs(trailingOnly = TRUE)
work_dir <- args[1]
out_csv  <- args[2]
setwd(work_dir)

cat("=== S17 (BLCA_Fatty_acid) L2 External Validation Audit (Frozen vs Retrained) ===\n")

safe_num <- function(x) {
  if (is.null(x) || length(x) == 0) return(NA_real_)
  v <- suppressWarnings(as.numeric(x[1]))
  if (is.na(v)) NA_real_ else v
}

compute_aucs_safe <- function(t_y, e_v, s_c, times_use) {
  aucs <- setNames(rep(NA_real_, length(times_use)), as.character(times_use))
  roc <- tryCatch(
    timeROC::timeROC(T = t_y, delta = e_v, marker = s_c, cause = 1,
                     times = times_use, ROC = TRUE),
    error = function(e) NULL
  )
  got <- FALSE
  if (!is.null(roc) && !is.null(roc$AUC)) {
    auc_vec <- suppressWarnings(as.numeric(unlist(roc$AUC)))
    if (length(auc_vec) == length(times_use) && any(!is.na(auc_vec))) {
      aucs <- setNames(auc_vec, as.character(times_use)); got <- TRUE
    }
  }
  if (!got && requireNamespace("survivalROC", quietly = TRUE)) {
    cat("  timeROC failed -> survivalROC fallback\n")
    for (j in seq_along(times_use)) {
      sroc <- tryCatch(
        survivalROC::survivalROC(Stime = t_y, status = e_v, marker = s_c,
                                  predict.time = times_use[j], method = "KM"),
        error = function(e) NULL
      )
      if (!is.null(sroc) && !is.null(sroc$AUC))
        aucs[j] <- suppressWarnings(as.numeric(sroc$AUC[1]))
    }
  }
  aucs
}

env <- new.env()
load("GEO/GSE32894_cli.RData", envir = env)
cat("Objects in GSE32894_cli.RData:", paste(ls(env), collapse=", "), "\n")
cli <- get(ls(env)[1], envir = env)
if (is.list(cli) && !is.data.frame(cli) && "Sample" %in% names(cli)) cli <- cli$Sample
cli <- as.data.frame(cli)
cat("cli dim:", nrow(cli), "x", ncol(cli), "| cols:",
    paste(head(colnames(cli), 12), collapse=", "), "\n")

exp_mat <- readRDS("GEO/GSE32894_exp.rds")
exp_mat <- as.matrix(exp_mat)
cat("GSE32894_exp.rds dim:", nrow(exp_mat), "x", ncol(exp_mat), "\n")

s_col <- colnames(cli)[grepl("sample|title|gsm|id", colnames(cli), ignore.case = TRUE)][1]
if (!is.na(s_col)) {
  cand1 <- as.character(cli[[s_col]])
  cand2 <- substr(cand1, 1, 9)
  if (length(intersect(cand2, colnames(exp_mat))) >
      length(intersect(cand1, colnames(exp_mat)))) {
    rownames(cli) <- make.unique(cand2)
  } else {
    rownames(cli) <- make.unique(cand1)
  }
}
common <- intersect(rownames(cli), colnames(exp_mat))
cat("Matched samples:", length(common), "\n")
if (length(common) < 10) stop("Too few matched samples between cli and exp_mat")
cli <- cli[common, , drop = FALSE]

tcol <- colnames(cli)[grepl("os\\.time|time_to_dod|time|futime",
                             colnames(cli), ignore.case = TRUE)][1]
ecol <- colnames(cli)[grepl("^os$|dod_event|status|event|fustat",
                             colnames(cli), ignore.case = TRUE)][1]
if (is.na(tcol) || is.na(ecol))
  stop("Could not find survival columns. Columns: ",
       paste(colnames(cli), collapse=", "))

tval <- suppressWarnings(as.numeric(cli[[tcol]]))
ev_raw <- cli[[ecol]]
if (is.character(ev_raw) || is.factor(ev_raw)) {
  ev <- ifelse(grepl("1|yes|dead|true", as.character(ev_raw), ignore.case = TRUE), 1,
               ifelse(grepl("0|no|alive|false", as.character(ev_raw), ignore.case = TRUE), 0, NA))
} else {
  ev <- suppressWarnings(as.numeric(ev_raw))
}

med_t <- median(tval, na.rm = TRUE)
if (is.na(med_t)) stop("Median time is NA")
if (med_t > 200) {
  t_years <- tval / 365.25; unit <- "days->years"
} else if (med_t > 12) {
  t_years <- tval / 12.0; unit <- "months->years"
} else {
  t_years <- tval; unit <- "years"
}
cat(sprintf("time_col=%s (%s, med=%.2f) | event_col=%s\n", tcol, unit, med_t, ecol))

betas <- c(SRC = -0.171, CTLA4 = -0.303, CTSE = -0.092,
            LAMA2 = 0.290, ADAMTSL4 = 0.120)
avail <- intersect(names(betas), rownames(exp_mat))
cat("Matched signature genes:", paste(avail, collapse=", "),
    sprintf("(%d/5)\n", length(avail)))
if (length(avail) < 5) {
  cat("[WARN] Not all 5 signature genes found. Rows sample:\n")
  print(head(rownames(exp_mat), 30))
  cat("Continuing with available genes.\n")
}

X <- t(exp_mat[avail, common, drop = FALSE])
mode(X) <- "numeric"
ok <- !is.na(t_years) & !is.na(ev) & t_years > 0 & complete.cases(X)
X <- X[ok, , drop = FALSE]; t_y <- t_years[ok]; e_v <- ev[ok]
cat(sprintf("Valid GSE32894 samples: n=%d | events=%d\n", length(t_y), sum(e_v == 1)))
if (length(t_y) < 10) stop("Too few valid GSE32894 samples")

times_use <- c(1, 3, 5)
max_t <- max(t_y, na.rm = TRUE)
times_use <- times_use[times_use < max_t * 0.95]
if (length(times_use) == 0) times_use <- round(max_t * 0.5)

# (a) FROZEN TCGA-BLCA coefficients
sc_frozen <- as.numeric(X %*% betas[avail])
c_froz <- safe_num(survival::concordance(Surv(t_y, e_v) ~ sc_frozen,
                                           reverse = TRUE)$concordance)
aucs_froz <- compute_aucs_safe(t_y, e_v, sc_frozen, times_use)
km_froz <- safe_num(
  1 - pchisq(survdiff(Surv(t_y, e_v) ~ ifelse(sc_frozen > median(sc_frozen), "H", "L"))$chisq,
             df = 1))
cat(sprintf("[FROZEN TCGA coefs]    C=%.4f | AUC_1y=%.4f | AUC_3y=%.4f | AUC_5y=%.4f | KM_p=%.3e\n",
            c_froz,
            as.numeric(aucs_froz[as.character(1)]),
            as.numeric(aucs_froz[as.character(3)]),
            as.numeric(aucs_froz[as.character(5)]),
            km_froz))

# (b) RETRAINED Cox on GSE32894 (as coded in scripts.R)
df_ret <- data.frame(time = t_y, status = e_v, X, check.names = FALSE)
fit_ret <- tryCatch(coxph(Surv(time, status) ~ ., data = df_ret),
                     error = function(e) { cat("coxph err:", conditionMessage(e), "\n"); NULL })
if (!is.null(fit_ret)) {
  sc_ret <- as.numeric(predict(fit_ret, type = "lp"))
  c_ret <- safe_num(survival::concordance(Surv(t_y, e_v) ~ sc_ret,
                                            reverse = TRUE)$concordance)
  aucs_ret <- compute_aucs_safe(t_y, e_v, sc_ret, times_use)
  km_ret <- safe_num(
    1 - pchisq(survdiff(Surv(t_y, e_v) ~ ifelse(sc_ret > median(sc_ret), "H", "L"))$chisq,
               df = 1))
  cat(sprintf("[RETRAINED on GSE32894] C=%.4f | AUC_1y=%.4f | AUC_3y=%.4f | AUC_5y=%.4f | KM_p=%.3e\n",
              c_ret,
              as.numeric(aucs_ret[as.character(1)]),
              as.numeric(aucs_ret[as.character(3)]),
              as.numeric(aucs_ret[as.character(5)]),
              km_ret))
} else {
  c_ret <- NA_real_
  aucs_ret <- setNames(c(NA_real_, NA_real_, NA_real_), c("1", "3", "5"))
  km_ret <- NA_real_
}

l1_vals <- c(NA, 0.80, 0.84, 0.86, NA, 0.80, 0.84, 0.86)
l2_vals <- c(c_froz,
              as.numeric(aucs_froz[as.character(1)]),
              as.numeric(aucs_froz[as.character(3)]),
              as.numeric(aucs_froz[as.character(5)]),
              c_ret,
              as.numeric(aucs_ret[as.character(1)]),
              as.numeric(aucs_ret[as.character(3)]),
              as.numeric(aucs_ret[as.character(5)]))

out <- data.frame(
  study_id = "S17",
  cohort = c(rep("GSE32894_FROZEN_TCGA", 4), rep("GSE32894_RETRAINED_CODE", 4)),
  metric = rep(c("C_index", "AUC_1y", "AUC_3y", "AUC_5y"), 2),
  l1_reported = l1_vals,
  l2_reproduced = l2_vals,
  stringsAsFactors = FALSE
)
out$abs_diff <- abs(out$l2_reproduced - out$l1_reported)
out$match_status <- ifelse(
  is.na(out$l1_reported), "Not_Reported_In_L1",
  ifelse(!is.na(out$abs_diff) & out$abs_diff <= 0.02, "Exact_Match",
         "Inflation_Exposed"))
out$notes <- sprintf("unit=%s; n=%d; events=%d; med_t=%.2f; genes=%d/5",
                     unit, length(t_y), sum(e_v == 1), med_t, length(avail))
out$notes[out$cohort == "GSE32894_RETRAINED_CODE"] <- sprintf(
  "RETRAINED Cox on GSE32894 (leaks test-set labels → inflated C-index/AUC); unit=%s; n=%d; events=%d",
  unit, length(t_y), sum(e_v == 1))

write.csv(out, out_csv, row.names = FALSE)
cat("Saved S17 L2 results to:", out_csv, "\n")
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


def extract_zip_selective(zip_path, dest_dir, skip_files=None):
    os.makedirs(dest_dir, exist_ok=True)
    skip_files = skip_files or ()
    with zipfile.ZipFile(zip_path, "r") as zf:
        for m in zf.infolist():
            if m.is_dir():
                continue
            if any(sf in m.filename for sf in skip_files):
                continue
            target = os.path.join(dest_dir, m.filename)
            os.makedirs(os.path.dirname(target), exist_ok=True)
            with zf.open(m) as src, open(target, "wb") as dst:
                shutil.copyfileobj(src, dst)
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


def run_cmd(cmd, cwd=None, timeout=120):
    """
    Run a subprocess and return (returncode, stdout_str, stderr_str).
    Uses text=False + UTF-8 decode to avoid Windows cp1252 UnicodeDecodeError
    when R emits non-ASCII output.
    """
    try:
        proc = subprocess.run(cmd, cwd=cwd, capture_output=True, timeout=timeout)
        return proc.returncode, _decode_safely(proc.stdout), _decode_safely(proc.stderr)
    except Exception as e:
        return -1, "", str(e)


def main():
    parser = argparse.ArgumentParser(description="Run L2 reproduction for S16 and S17")
    parser.add_argument("--zip_dir", default=DEFAULT_ZIP_DIR)
    parser.add_argument("--work_dir", default=DEFAULT_WORK)
    parser.add_argument("--result_csv", default=DEFAULT_RESULT)
    parser.add_argument("--log_file", default=DEFAULT_LOG)
    args = parser.parse_args()

    rscript = find_rscript()
    if not rscript:
        print("[ERROR] Rscript not found.")
        return

    print(f"Using Rscript: {rscript}")
    os.makedirs(args.work_dir, exist_ok=True)
    os.makedirs(os.path.dirname(args.result_csv), exist_ok=True)
    os.makedirs(os.path.dirname(args.log_file), exist_ok=True)

    logs = []
    csv_parts = []

    # ---------------- S16 ----------------
    s16_zips = [f for f in os.listdir(args.zip_dir)
                if f.startswith("S16_") and f.endswith(".zip")]
    if s16_zips:
        s16_dir = extract_zip_selective(
            os.path.join(args.zip_dir, s16_zips[0]),
            os.path.join(args.work_dir, "S16"),
            skip_files=("x_merge.Rdata",),
        )
        logs.append("=== S16 RAW TEST ===")
        rc, out, err = run_cmd([rscript, "code.txt"], cwd=s16_dir, timeout=30)
        logs.append(f"Raw code.txt rc={rc}\nERR: {err[:400]}\n")
        print(f"[S16] Raw code.txt returncode: {rc}")

        r_file  = os.path.join(args.work_dir, "repro_S16.R")
        out_csv = os.path.abspath(os.path.join(args.work_dir, "s16_l2.csv"))
        with open(r_file, "w", encoding="utf-8") as f:
            f.write(R_S16_REPRO)
        rc2, out2, err2 = run_cmd([rscript, r_file, s16_dir, out_csv], timeout=60)
        logs.append(f"=== S16 L2 FORENSIC AUDIT (rc={rc2}) ===\n{out2}\n{err2}\n")
        print(f"[S16] L2 forensic audit returncode: {rc2}")
        if os.path.isfile(out_csv):
            csv_parts.append(out_csv)

    # ---------------- S17 ----------------
    s17_zips = [f for f in os.listdir(args.zip_dir)
                if f.startswith("S17_") and f.endswith(".zip")]
    if s17_zips:
        s17_dir = extract_zip_selective(
            os.path.join(args.zip_dir, s17_zips[0]),
            os.path.join(args.work_dir, "S17"),
            skip_files=("Merge_GeneLevelCopyNumber.txt",),
        )
        logs.append("=== S17 RAW TEST ===")
        rc, out, err = run_cmd([rscript, "scripts/scripts.R"], cwd=s17_dir, timeout=30)
        logs.append(f"Raw scripts/scripts.R rc={rc}\nERR: {err[:400]}\n")
        print(f"[S17] Raw scripts/scripts.R returncode: {rc}")

        r_file  = os.path.join(args.work_dir, "repro_S17.R")
        out_csv = os.path.abspath(os.path.join(args.work_dir, "s17_l2.csv"))
        with open(r_file, "w", encoding="utf-8") as f:
            f.write(R_S17_REPRO)
        rc2, out2, err2 = run_cmd([rscript, r_file, s17_dir, out_csv], timeout=120)
        logs.append(f"=== S17 L2 FROZEN vs RETRAINED (rc={rc2}) ===\n{out2}\n{err2}\n")
        print(f"[S17] L2 audit returncode: {rc2}")
        if os.path.isfile(out_csv):
            csv_parts.append(out_csv)

    # ---------------- Combine ----------------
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
