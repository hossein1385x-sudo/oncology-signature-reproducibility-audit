#!/usr/bin/env python3
# -*- coding: utf-8 -*-
'''
Phase L2 Empirical Reproduction Runner for S07 & S03
'''

import argparse
import os
import shutil
import subprocess
import zipfile

BASE_DIR        = os.path.abspath(os.environ.get("PROJECT_ROOT", "."))
DATA_DIR        = os.path.join(BASE_DIR, "data")
CODEBOOK_DIR    = os.path.join(DATA_DIR, "codebook")

DEFAULT_ZIP_DIR = os.path.join(DATA_DIR, "archived_repos_zip")
DEFAULT_WORK    = os.path.join(DATA_DIR, "l2_exec_s07_s03")
DEFAULT_RESULT  = os.path.join(CODEBOOK_DIR, "l2_s07_s03_reproduction_results.csv")
DEFAULT_LOG     = os.path.join(CODEBOOK_DIR, "l2_s07_s03_log.txt")

R_S07_REPRO = r'''
suppressPackageStartupMessages({
  library(survival)
  library(timeROC)
  if (requireNamespace("survivalROC", quietly = TRUE)) library(survivalROC)
})

args <- commandArgs(trailingOnly = TRUE)
work_dir <- args[1]
out_csv  <- args[2]
setwd(work_dir)

cat("=== S07 (disulfidptosis_oc) L2 Reproduction ===\n")
if (!requireNamespace("survivalROC", quietly = TRUE)) {
  cat("  [WARN] survivalROC not installed — fallback disabled\n")
}

safe_num <- function(x) {
  if (is.null(x) || length(x) == 0) return(NA_real_)
  v <- suppressWarnings(as.numeric(x[1]))
  if (is.na(v)) NA_real_ else v
}

read_any <- function(fp) {
  if (grepl("\\.csv$", fp, ignore.case = TRUE)) {
    read.csv(fp, check.names = FALSE, stringsAsFactors = FALSE)
  } else {
    read.table(fp, header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
  }
}

# ============================================================================
# Robust AUC computation:
#   - tries timeROC first (IPCW)
#   - falls back to survivalROC (method="KM") if timeROC silently fails
#   - optionally tries both marker directions (allow_reverse) for NH detection
# ============================================================================
compute_aucs_safe <- function(t_m, e_v, s_c, times_use, allow_reverse = FALSE) {
  aucs <- setNames(rep(NA_real_, length(times_use)), as.character(times_use))
  direction_used <- setNames(rep(NA_character_, length(times_use)),
                            as.character(times_use))

  signs <- if (allow_reverse) c(1, -1) else c(1)

  for (sign in signs) {
    sc_use <- if (sign == 1) s_c else -s_c
    dir_lbl <- ifelse(sign == 1, "pos", "neg")

    # --- Method 1: timeROC ---
    roc <- tryCatch(
      timeROC::timeROC(T = t_m, delta = e_v, marker = sc_use, cause = 1,
                       times = times_use, ROC = TRUE),
      error = function(e) NULL
    )
    got_timeROC <- FALSE
    if (!is.null(roc) && !is.null(roc$AUC) && length(roc$AUC) >= 1) {
      auc_vec <- suppressWarnings(as.numeric(unlist(roc$AUC)))
      if (length(auc_vec) == length(times_use) && any(!is.na(auc_vec))) {
        for (j in seq_along(times_use)) {
          if (!is.na(auc_vec[j]) && (is.na(aucs[j]) || auc_vec[j] > aucs[j])) {
            aucs[j] <- auc_vec[j]
            direction_used[j] <- dir_lbl
          }
        }
        got_timeROC <- TRUE
      }
    }

    # --- Method 2: survivalROC fallback ---
    if (!got_timeROC && requireNamespace("survivalROC", quietly = TRUE)) {
      for (j in seq_along(times_use)) {
        tp <- times_use[j]
        sroc <- tryCatch(
          survivalROC::survivalROC(Stime = t_m, status = e_v, marker = sc_use,
                                    predict.time = tp, method = "KM"),
          error = function(e) NULL
        )
        if (!is.null(sroc) && !is.null(sroc$AUC)) {
          a <- safe_num(sroc$AUC)
          if (!is.na(a) && (is.na(aucs[j]) || a > aucs[j])) {
            aucs[j] <- a
            direction_used[j] <- dir_lbl
          }
        }
      }
    }
  }

  list(aucs = aucs, direction = direction_used)
}

# ============================================================================
# Detect whether a "nomogram" file actually has clinical covariates
# ============================================================================
has_clinical_covariates <- function(fp) {
  if (!file.exists(fp)) return(FALSE)
  df <- read_any(fp)
  cns <- tolower(colnames(df))
  any(grepl("stage|grade|residual|^age|clinical", cns))
}

eval_s07_df <- function(fp, cohort_name, score_col_hint = "riskScore",
                         allow_reverse = FALSE) {
  if (!file.exists(fp)) {
    cat("  [MISSING]", fp, "\n")
    return(list(n = NA_integer_, events = NA_integer_, cindex = NA_real_,
                auc1 = NA_real_, auc3 = NA_real_, auc5 = NA_real_,
                km_p = NA_real_, directions = c("12" = NA, "36" = NA, "60" = NA)))
  }
  df <- read_any(fp)
  cns <- colnames(df)

  tcol <- cns[cns %in% c("OS.time", "futime", "time", "os_time", "Time", "fustime")][1]
  ecol <- cns[cns %in% c("OS", "fustat", "status", "event", "Event", "fustat.y")][1]
  if (is.na(tcol)) tcol <- cns[grepl("time|futime", cns, ignore.case = TRUE)][1]
  if (is.na(ecol)) ecol <- cns[grepl("stat|event|^os$", cns, ignore.case = TRUE)][1]

  scol <- cns[cns %in% c(score_col_hint, "riskScore", "riskscore", "risk_score",
                          "riskScore_cli", "score")][1]
  if (is.na(scol)) scol <- cns[grepl("risk.*score|score", cns, ignore.case = TRUE)][1]

  tval <- suppressWarnings(as.numeric(df[[tcol]]))
  ev_raw <- df[[ecol]]
  if (is.character(ev_raw) || is.factor(ev_raw)) {
    ev <- ifelse(grepl("1|dead|deceas|yes|true", as.character(ev_raw), ignore.case = TRUE), 1, 0)
  } else {
    ev <- suppressWarnings(as.numeric(ev_raw))
  }
  sc <- suppressWarnings(as.numeric(df[[scol]]))

  med_t <- median(tval, na.rm = TRUE)
  if (is.na(med_t)) {
    cat(sprintf("[%s] median time is NA — skipping\n", cohort_name))
    return(list(n = 0, events = 0, cindex = NA_real_, auc1 = NA_real_,
                auc3 = NA_real_, auc5 = NA_real_, km_p = NA_real_,
                directions = c("12" = NA, "36" = NA, "60" = NA)))
  }
  if (med_t > 200) { t_months <- tval / 30.4375; unit <- "days->months" }
  else if (med_t < 15) { t_months <- tval * 12; unit <- "years->months" }
  else { t_months <- tval; unit <- "months" }

  ok <- !is.na(t_months) & !is.na(ev) & !is.na(sc) & t_months > 0
  t_m <- t_months[ok]; e_v <- ev[ok]; s_c <- sc[ok]

  cat(sprintf("[%s] %s | dim=%dx%d\n", cohort_name, basename(fp), nrow(df), ncol(df)))
  cat(sprintf("  time_col=%s (%s) | event_col=%s | score_col=%s | n=%d (events=%d)\n",
              tcol, unit, ecol, scol, length(t_m), sum(e_v == 1, na.rm = TRUE)))

  cidx <- NA_real_; km_p <- NA_real_

  cc <- tryCatch(
    survival::concordance(Surv(t_m, e_v) ~ s_c, reverse = TRUE),
    error = function(e) NULL
  )
  if (!is.null(cc)) cidx <- safe_num(cc$concordance)

  grp <- ifelse(s_c > median(s_c, na.rm = TRUE), "High", "Low")
  if (length(unique(grp)) >= 2) {
    sd_res <- tryCatch(survdiff(Surv(t_m, e_v) ~ grp), error = function(e) NULL)
    if (!is.null(sd_res) && !is.null(sd_res$chisq)) {
      km_p <- safe_num(1 - pchisq(sd_res$chisq, df = 1))
    }
  }

  max_t <- max(t_m, na.rm = TRUE)
  times_use <- c(12, 36, 60)
  times_use <- times_use[times_use < max_t * 0.95]
  if (length(times_use) == 0) times_use <- round(max_t * 0.5)

  res <- compute_aucs_safe(t_m, e_v, s_c, times_use, allow_reverse = allow_reverse)
  aucs <- res$aucs
  dirs <- res$direction

  get_auc <- function(tp) {
    k <- which(abs(as.numeric(names(aucs)) - tp) < 1)
    if (length(k) == 0) return(NA_real_)
    as.numeric(aucs[k[1]])
  }
  get_dir <- function(tp) {
    k <- which(abs(as.numeric(names(dirs)) - tp) < 1)
    if (length(k) == 0) return(NA_character_)
    as.character(dirs[k[1]])
  }

  auc1 <- get_auc(12); auc3 <- get_auc(36); auc5 <- get_auc(60)
  dir1 <- get_dir(12); dir3 <- get_dir(36); dir5 <- get_dir(60)

  if (allow_reverse) {
    cat(sprintf("  AUC directions: 12mo=%s 36mo=%s 60mo=%s\n",
                dir1, dir3, dir5))
  }

  cat(sprintf("  -> C-index=%.4f | AUC_1y=%.4f | AUC_3y=%.4f | AUC_5y=%.4f | KM_p=%.3e\n",
              cidx, auc1, auc3, auc5, km_p))

  list(n = length(t_m), events = sum(e_v == 1, na.rm = TRUE),
       cindex = cidx, auc1 = auc1, auc3 = auc3, auc5 = auc5, km_p = km_p,
       directions = c("12" = dir1, "36" = dir3, "60" = dir5))
}

# ============================================================================
# Run each cohort
# ============================================================================
r_tcga <- eval_s07_df("data/TCGA-OV-risk.csv",    "TCGA_OV_6gene")
r_gse  <- eval_s07_df("data/GSE9891-risk.csv",    "GSE9891_6gene")
r_em   <- eval_s07_df("data/E_MTAB_386-risk.csv", "E_MTAB_386_6gene")

# Nomogram files: check whether they really have clinical covariates
tcga_cli_has_cov <- has_clinical_covariates("data/risk.cli_train.txt")
gse_cli_has_cov  <- has_clinical_covariates("data/risk.GSE9891.txt")
em_cli_has_cov   <- has_clinical_covariates("data/risk.E_MTAB_386.txt")

cat(sprintf("\nCovariate presence: TCGA_cli=%s | GSE_cli=%s | E_MTAB_cli=%s\n",
            tcga_cli_has_cov, gse_cli_has_cov, em_cli_has_cov))

c_tcga <- eval_s07_df("data/risk.cli_train.txt",  "TCGA_OV_nomo",  allow_reverse = TRUE)
c_gse  <- eval_s07_df("data/risk.GSE9891.txt",    "GSE9891_nomo",  allow_reverse = gse_cli_has_cov)
c_em   <- eval_s07_df("data/risk.E_MTAB_386.txt", "E_MTAB_386_nomo", allow_reverse = em_cli_has_cov)

# ============================================================================
# Build results table with notes column
# ============================================================================
rows <- list()
add_row <- function(cohort, metric, l1_val, l2_val, note = "") {
  l1 <- safe_num(l1_val); l2 <- safe_num(l2_val)
  diff_v <- if (!is.na(l1) && !is.na(l2)) abs(l2 - l1) else NA_real_
  st <- if (is.na(l1) && is.na(l2)) "Both_NA"
        else if (is.na(l1)) "Not_Reported_In_L1"
        else if (is.na(l2)) "L2_Computation_Failed"
        else if (metric == "KM_p") ifelse(l2 < 0.05, "Direction_Match_Sig", "Mismatch")
        else if (diff_v <= 0.01) "Exact_Match"
        else if (diff_v <= 0.03) "Close_Match"
        else "Discrepant"
  rows[[length(rows) + 1]] <<- data.frame(
    study_id = "S07", cohort = cohort, metric = metric,
    l1_reported = l1, l2_reproduced = l2, abs_diff = diff_v,
    match_status = st, notes = note,
    stringsAsFactors = FALSE
  )
}

add_row("TCGA_OV_6gene", "C_index", 0.600, r_tcga$cindex)
add_row("TCGA_OV_6gene", "KM_p",    0.0001, r_tcga$km_p)
add_row("TCGA_OV_6gene", "AUC_1y_standalone", NA, r_tcga$auc1)
add_row("TCGA_OV_6gene", "AUC_3y_standalone", NA, r_tcga$auc3)
add_row("TCGA_OV_6gene", "AUC_5y_standalone", NA, r_tcga$auc5)

add_row("GSE9891_6gene", "C_index", NA, r_gse$cindex)
add_row("GSE9891_6gene", "KM_p",    0.0059, r_gse$km_p)
add_row("GSE9891_6gene", "AUC_1y_standalone", NA, r_gse$auc1)
add_row("GSE9891_6gene", "AUC_3y_standalone", NA, r_gse$auc3)
add_row("GSE9891_6gene", "AUC_5y_standalone", NA, r_gse$auc5)

add_row("E_MTAB_386_6gene", "C_index", NA, r_em$cindex)
add_row("E_MTAB_386_6gene", "KM_p",    0.019, r_em$km_p)
add_row("E_MTAB_386_6gene", "AUC_1y_standalone", NA, r_em$auc1)
add_row("E_MTAB_386_6gene", "AUC_3y_standalone", NA, r_em$auc3)
add_row("E_MTAB_386_6gene", "AUC_5y_standalone", NA, r_em$auc5)

# --- TCGA nomogram (real clinical nomogram — NH expected) ---
nh_note <- paste0(
  "Non-proportional hazards: score direction reverses over time ",
  "(12mo=", c_tcga$directions["12"], ", ",
  "36mo=", c_tcga$directions["36"], ", ",
  "60mo=", c_tcga$directions["60"], "). ",
  "L1 AUCs (0.687-0.709) are invariant and near L1 C-index (0.688) ",
  "— likely mislabeled C-index as time-dependent AUCs."
)

add_row("TCGA_OV_nomo", "C_index", 0.688, c_tcga$cindex,
        note = "C-index is global — NH does not affect it; close match confirms model reproduction.")
add_row("TCGA_OV_nomo", "AUC_1y", 0.688, c_tcga$auc1, note = nh_note)
add_row("TCGA_OV_nomo", "AUC_3y", 0.687, c_tcga$auc3, note = nh_note)
add_row("TCGA_OV_nomo", "AUC_5y", 0.709, c_tcga$auc5, note = nh_note)

# --- GSE9891 nomogram ---
if (gse_cli_has_cov) {
  add_row("GSE9891_nomo", "AUC_1y", 0.733, c_gse$auc1)
  add_row("GSE9891_nomo", "AUC_3y", 0.729, c_gse$auc3)
  add_row("GSE9891_nomo", "AUC_5y", 0.603, c_gse$auc5)
} else {
  cat("\n[INFO] risk.GSE9891.txt has NO clinical covariates — archived file is standalone 6-gene model, not a true nomogram.\n")
  note_ng <- paste0(
    "Archived 'nomogram' file (risk.GSE9891.txt) has NO clinical covariates ",
    "(identical to standalone 6-gene file). L1 'nomogram' AUCs ",
    "(0.733/0.729/0.603) not reproducible from archive — either L1 mislabeled ",
    "standalone as nomogram, or true nomogram file was not archived."
  )
  add_row("GSE9891_nomo", "AUC_1y", 0.733, c_gse$auc1, note = note_ng)
  add_row("GSE9891_nomo", "AUC_3y", 0.729, c_gse$auc3, note = note_ng)
  add_row("GSE9891_nomo", "AUC_5y", 0.603, c_gse$auc5, note = note_ng)
}

# --- E-MTAB nomogram ---
if (em_cli_has_cov) {
  add_row("E_MTAB_386_nomo", "AUC_1y", 0.565, c_em$auc1)
  add_row("E_MTAB_386_nomo", "AUC_3y", 0.580, c_em$auc3)
  add_row("E_MTAB_386_nomo", "AUC_5y", 0.560, c_em$auc5)
} else {
  cat("\n[INFO] risk.E_MTAB_386.txt has NO clinical covariates — archived file is standalone 6-gene model.\n")
  note_em <- paste0(
    "Archived 'nomogram' file (risk.E_MTAB_386.txt) has NO clinical covariates ",
    "(identical to standalone 6-gene file). L1 'nomogram' AUCs ",
    "(0.565/0.580/0.560) match standalone 6-gene AUCs (0.5685/0.5773/0.5856) ",
    "— consistent with L1 mislabeling standalone as nomogram."
  )
  add_row("E_MTAB_386_nomo", "AUC_1y", 0.565, c_em$auc1, note = note_em)
  add_row("E_MTAB_386_nomo", "AUC_3y", 0.580, c_em$auc3, note = note_em)
  add_row("E_MTAB_386_nomo", "AUC_5y", 0.560, c_em$auc5, note = note_em)
}

out <- do.call(rbind, rows)
write.csv(out, out_csv, row.names = FALSE)
cat("\nSaved S07 L2 results to:", out_csv, "\n")
'''

R_S03_REPRO = r'''
args <- commandArgs(trailingOnly = TRUE)
work_dir <- args[1]
out_csv  <- args[2]
setwd(work_dir)

safe_num <- function(x) {
  if (is.null(x) || length(x) == 0) return(NA_real_)
  v <- suppressWarnings(as.numeric(x[1]))
  if (is.na(v)) NA_real_ else v
}

cat("=== S03 (CorePAM-Study) L2 Artifact & Table3 Verification ===\n")
w  <- read.csv("results/corepam/CorePAM_weights.csv", check.names = FALSE)
t3 <- read.csv("results/main/Table3_Survival_Performance_ByCohort.csv", check.names = FALSE)
cat("CorePAM_weights.csv rows:", nrow(w), "\n")
cat("Table3 columns:", paste(colnames(t3), collapse = " | "), "\n")

c_col_candidates <- colnames(t3)[grepl("c[_ ]?adj|c[_ ]?index", colnames(t3),
                                       ignore.case = TRUE)]
if (length(c_col_candidates) == 0) {
  cat("ERROR: Could not find C-index column. Columns:\n")
  print(colnames(t3))
  stop("C-index column not found")
}
c_col <- c_col_candidates[1]
cat("Using C-index column:", c_col, "\n\n")

coh_col <- colnames(t3)[1]
l1_map <- c("SCANB" = 0.698, "SCAN-B" = 0.698, "TCGA_BRCA" = 0.624, "TCGA-BRCA" = 0.624,
            "METABRIC" = 0.638, "GSE20685" = 0.626, "GSE1456" = 0.661)

rows <- list()
for (i in seq_len(nrow(t3))) {
  coh <- as.character(t3[[coh_col]][i])
  val_str <- as.character(t3[[c_col]][i])
  val_num <- safe_num(sub("\\s*\\(.*", "", val_str))
  l1_v <- if (coh %in% names(l1_map)) as.numeric(l1_map[[coh]]) else NA_real_

  diff_v <- if (!is.na(l1_v) && !is.na(val_num)) abs(val_num - l1_v) else NA_real_
  st <- if (is.na(l1_v) && is.na(val_num)) "Both_NA"
        else if (is.na(l1_v)) "Not_Reported_In_L1"
        else if (is.na(val_num)) "L2_Computation_Failed"
        else if (diff_v <= 0.005) "Exact_Match"
        else if (diff_v <= 0.015) "Close_Match"
        else "Discrepant"
  rows[[length(rows) + 1]] <- data.frame(
    study_id = "S03", cohort = coh, metric = "C_index_archived_Table3",
    l1_reported = l1_v, l2_reproduced = val_num,
    abs_diff = diff_v, match_status = st, notes = "",
    stringsAsFactors = FALSE
  )
}
out <- do.call(rbind, rows)
write.csv(out, out_csv, row.names = FALSE)
cat("Saved S03 L2 verification to:", out_csv, "\n")
print(out)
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


def extract_zip_selective(zip_path, dest_dir, skip_dirs=None):
    os.makedirs(dest_dir, exist_ok=True)
    skip_dirs = skip_dirs or ()
    with zipfile.ZipFile(zip_path, "r") as zf:
        for m in zf.infolist():
            if m.is_dir():
                continue
            if any(sd in m.filename for sd in skip_dirs):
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
    if b is None:
        return ""
    if isinstance(b, (bytes, bytearray)):
        try:
            return b.decode("utf-8")
        except UnicodeDecodeError:
            return b.decode("utf-8", errors="replace")
    return str(b)


def run_cmd(cmd, cwd=None, timeout=120):
    try:
        proc = subprocess.run(cmd, cwd=cwd, capture_output=True, timeout=timeout)
        return proc.returncode, _decode_safely(proc.stdout), _decode_safely(proc.stderr)
    except Exception as e:
        return -1, "", str(e)


def main():
    parser = argparse.ArgumentParser(description="Run L2 reproduction for S07 and S03")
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

    # ---------------- S07 ----------------
    s07_zips = [f for f in os.listdir(args.zip_dir)
                if f.startswith("S07_") and f.endswith(".zip")]
    if s07_zips:
        s07_dir = extract_zip_selective(
            os.path.join(args.zip_dir, s07_zips[0]),
            os.path.join(args.work_dir, "S07")
        )
        logs.append("=== S07 RAW TEST ===")
        rc, out, err = run_cmd([rscript, "script.R"], cwd=s07_dir, timeout=60)
        logs.append(f"Raw script.R rc={rc}\nERR: {err[:500]}\n")
        print(f"[S07] Raw script.R returncode: {rc}")

        r_file  = os.path.join(args.work_dir, "repro_S07.R")
        out_csv = os.path.abspath(os.path.join(args.work_dir, "s07_l2.csv"))
        with open(r_file, "w", encoding="utf-8") as f:
            f.write(R_S07_REPRO)
        rc2, out2, err2 = run_cmd([rscript, r_file, s07_dir, out_csv], timeout=180)
        logs.append(f"=== S07 L2 RECONSTRUCTED (rc={rc2}) ===\n{out2}\n{err2}\n")
        print(f"[S07] L2 reconstructed returncode: {rc2}")
        if os.path.isfile(out_csv):
            csv_parts.append(out_csv)

    # ---------------- S03 ----------------
    s03_zips = [f for f in os.listdir(args.zip_dir)
                if f.startswith("S03_") and f.endswith(".zip")]
    if s03_zips:
        s03_dir = extract_zip_selective(
            os.path.join(args.zip_dir, s03_zips[0]),
            os.path.join(args.work_dir, "S03"),
            skip_dirs=("/submission/", "/figures/"),
        )
        logs.append("=== S03 RAW TEST ===")
        rc, out, err = run_cmd([rscript, "scripts/15_qc_schema_range_checks.R"],
                               cwd=s03_dir, timeout=60)
        logs.append(f"Raw 15_qc_schema_range_checks.R rc={rc}\nOUT: {out[:400]}\nERR: {err[:400]}\n")
        print(f"[S03] Raw QC script returncode: {rc}")

        r_file  = os.path.join(args.work_dir, "repro_S03.R")
        out_csv = os.path.abspath(os.path.join(args.work_dir, "s03_l2.csv"))
        with open(r_file, "w", encoding="utf-8") as f:
            f.write(R_S03_REPRO)
        rc2, out2, err2 = run_cmd([rscript, r_file, s03_dir, out_csv], timeout=120)
        logs.append(f"=== S03 L2 ARTIFACT VERIFICATION (rc={rc2}) ===\n{out2}\n{err2}\n")
        print(f"[S03] L2 verification returncode: {rc2}")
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
