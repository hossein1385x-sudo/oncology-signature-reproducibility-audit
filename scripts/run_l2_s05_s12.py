#!/usr/bin/env python3
# -*- coding: utf-8 -*-
'''
Phase L2 Empirical Reproduction Runner for S05 (LUAD-lncRNA) & S12 (DNA-damage-repair-genes-of-CCRCC)
-----------------------------------------------------------------------------------------------------
Lightweight runner (safe for 8 GB RAM) that:
  1. S05: Tests RAW execution of Figure3 glmnet.R & Figure4.ROC.R, then runs LIMITED L2
     reproduction on archived sample_risk.txt (DFS outcome matched L1).
  2. S12: Tests RAW execution of Workflow的副本.R, then inspects & runs LIMITED L2
     reproduction on archived LASSO_rs.RData (training + testing datasets, OS outcome,
     C-index + 1/3/5-year AUCs + KM_p with timeROC->survivalROC fallback).

Outputs:
  - l2_s05_s12_reproduction_results.csv
  - l2_s05_s12_log.txt

Usage:
    python run_l2_s05_s12.py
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
DEFAULT_WORK    = os.path.join(DATA_DIR, "l2_exec_s05_s12")
DEFAULT_RESULT  = os.path.join(CODEBOOK_DIR, "l2_s05_s12_reproduction_results.csv")
DEFAULT_LOG     = os.path.join(CODEBOOK_DIR, "l2_s05_s12_log.txt")

R_S05_REPRO = r'''
suppressPackageStartupMessages({
  library(survival)
  library(timeROC)
  if (requireNamespace("survivalROC", quietly = TRUE)) library(survivalROC)
})

args <- commandArgs(trailingOnly = TRUE)
work_dir <- args[1]
out_csv  <- args[2]
setwd(work_dir)

cat("=== S05 (LUAD-lncRNA) L2 Reproduction ===\n")
rt <- read.table("sample_risk.txt", header = TRUE, sep = "\t",
                 check.names = FALSE, stringsAsFactors = FALSE)
cat("sample_risk.txt dim:", nrow(rt), "x", ncol(rt), "\n")
cat("Columns:", paste(colnames(rt), collapse=", "), "\n")

cns <- colnames(rt)
tcol <- cns[grepl("month|time|futime|surv", cns, ignore.case = TRUE) &
            !grepl("stat|event|vital", cns, ignore.case = TRUE)][1]
ecol <- cns[grepl("stat|event|vital|fustat", cns, ignore.case = TRUE)][1]
scol <- cns[grepl("risk", cns, ignore.case = TRUE)][1]

tval <- as.numeric(rt[[tcol]])
ev_raw <- rt[[ecol]]
if (is.character(ev_raw) || is.factor(ev_raw)) {
  ev <- ifelse(grepl("1|dead|deceas|yes", as.character(ev_raw), ignore.case = TRUE), 1, 0)
} else {
  ev <- as.numeric(ev_raw)
}
sc <- as.numeric(rt[[scol]])

med_t <- median(tval, na.rm = TRUE)
if (med_t > 200) {
  t_years <- tval / 365.25; unit <- "days->years"
} else if (med_t > 10) {
  t_years <- tval / 12.0; unit <- "months->years"
} else {
  t_years <- tval; unit <- "years"
}

ok <- !is.na(t_years) & !is.na(ev) & !is.na(sc) & t_years > 0
t_y <- t_years[ok]; e_v <- ev[ok]; s_c <- sc[ok]
cat(sprintf("time_col=%s (%s, med=%.2f) | event_col=%s | score_col=%s | n=%d (events=%d)\n",
            tcol, unit, med_t, ecol, scol, length(t_y), sum(e_v == 1)))

cc <- survival::concordance(Surv(t_y, e_v) ~ s_c, reverse = TRUE)
cidx <- as.numeric(cc$concordance)

compute_aucs_safe <- function(t_y, e_v, s_c, times_use) {
  aucs <- setNames(rep(NA_real_, length(times_use)), as.character(times_use))
  roc <- tryCatch(
    timeROC::timeROC(T = t_y, delta = e_v, marker = s_c, cause = 1,
                     times = times_use, ROC = TRUE),
    error = function(e) { cat("  [WARN] timeROC:", conditionMessage(e), "\n"); NULL }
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
      tp <- times_use[j]
      sroc <- tryCatch(
        survivalROC::survivalROC(Stime = t_y, status = e_v, marker = s_c,
                                  predict.time = tp, method = "KM"),
        error = function(e) NULL
      )
      if (!is.null(sroc) && !is.null(sroc$AUC))
        aucs[j] <- suppressWarnings(as.numeric(sroc$AUC[1]))
    }
  }
  aucs
}

times_use <- c(1, 3, 5, 7)
aucs <- compute_aucs_safe(t_y, e_v, s_c, times_use)
auc1 <- as.numeric(aucs["1"]); auc3 <- as.numeric(aucs["3"])
auc5 <- as.numeric(aucs["5"]); auc7 <- as.numeric(aucs["7"])

grp <- ifelse(s_c > median(s_c), "High", "Low")
km_p <- 1 - pchisq(survdiff(Surv(t_y, e_v) ~ grp)$chisq, df = 1)

cat(sprintf("-> C-index=%.4f | AUC_1y=%.4f | AUC_3y=%.4f | AUC_5y=%.4f | AUC_7y=%.4f | KM_p=%.3e\n",
            cidx, auc1, auc3, auc5, auc7, km_p))

out <- data.frame(
  study_id = "S05",
  cohort = "TCGA_LUAD_entire_archived",
  metric = c("C_index_L2_only", "AUC_1y_L2_only", "AUC_3y_L2_only",
             "AUC_5y_L2_only", "AUC_7y", "KM_p"),
  l1_reported = c(NA, NA, NA, NA, 0.735, 0.001),
  l2_reproduced = c(cidx, auc1, auc3, auc5, auc7, km_p),
  stringsAsFactors = FALSE
)
out$abs_diff <- abs(out$l2_reproduced - out$l1_reported)
out$match_status <- ifelse(
  is.na(out$l1_reported), "Not_Reported_In_L1",
  ifelse(out$metric == "KM_p",
         ifelse(out$l2_reproduced < 0.001, "Exact_Match",
                ifelse(out$l2_reproduced < 0.05, "Direction_Match_Sig", "Mismatch")),
         ifelse(out$abs_diff <= 0.01, "Exact_Match",
                ifelse(out$abs_diff <= 0.03, "Close_Match", "Discrepant")))
)
out$notes <- sprintf("Outcome: %s (%s); n=%d; events=%d; med_t=%.2f",
                     ecol, tcol, length(t_y), sum(e_v == 1), med_t)
write.csv(out, out_csv, row.names = FALSE)
cat("Saved S05 L2 results to:", out_csv, "\n")
'''

R_S12_REPRO = r'''
suppressPackageStartupMessages({
  library(survival)
  library(timeROC)
  if (requireNamespace("survivalROC", quietly = TRUE)) library(survivalROC)
})

args <- commandArgs(trailingOnly = TRUE)
work_dir <- args[1]
out_csv  <- args[2]
setwd(work_dir)

cat("=== S12 (DNA-damage-repair-genes-of-CCRCC) L2 Reproduction ===\n")

env <- new.env()
rdata_files <- list.files(work_dir, pattern = "\\.(RData|rda)$",
                           ignore.case = TRUE, full.names = TRUE)
if (length(rdata_files) == 0) stop("No .RData files found in ", work_dir)
for (rf in rdata_files) {
  cat("Loading", basename(rf), "...\n")
  tryCatch(load(rf, envir = env), error = function(e) cat("  err:", e$message, "\n"))
}

objs <- ls(env)
cat("Objects loaded:", paste(objs, collapse=", "), "\n\n")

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

# Pair candidates — OS preferred, then PFI/PFS, then generic fallbacks
pair_candidates <- list(
  c("OStime", "OS"), c("OS.time", "OS"), c("OS_Time", "OS"), c("os_time", "OS"),
  c("os_time", "os"), c("os.time", "os"),
  c("PFItime", "PFI"), c("PFS.time", "PFS"), c("PFI_Time", "PFI"),
  c("futime", "fustat"), c("futime", "fustat.y"),
  c("time", "status"), c("time", "event"),
  c("Time", "Event"), c("Time", "Status"),
  c("survival_time", "OS"), c("survival_time", "status"),
  c("OS_MONTHS", "OS"), c("OS_MONTHS", "OS_STATUS"),
  c("OS_YEARS", "OS")
)

rows <- list()
add_row <- function(cohort, metric, l1_val, l2_val, note = "") {
  diff_v <- if (!is.na(l1_val) && !is.na(l2_val)) abs(l2_val - l1_val) else NA
  st <- if (is.na(l1_val)) {
    "Not_Reported_In_L1"
  } else if (metric == "KM_p") {
    ifelse(l2_val < 0.001, "Exact_Match",
           ifelse(l2_val < 0.05, "Direction_Match_Sig", "Mismatch"))
  } else if (!is.na(diff_v) && diff_v <= 0.01) {
    "Exact_Match"
  } else if (!is.na(diff_v) && diff_v <= 0.03) {
    "Close_Match"
  } else {
    "Discrepant"
  }
  rows[[length(rows) + 1]] <<- data.frame(
    study_id = "S12", cohort = cohort, metric = metric,
    l1_reported = l1_val, l2_reproduced = l2_val,
    abs_diff = diff_v, match_status = st, notes = note,
    stringsAsFactors = FALSE
  )
}

for (nm in objs) {
  obj <- get(nm, envir = env)
  if (!is.data.frame(obj) && !is.matrix(obj)) next
  df <- as.data.frame(obj)
  cns <- colnames(df)
  cat(sprintf("\n  obj=%s | dim=%dx%d\n", nm, nrow(df), ncol(df)))
  cat(sprintf("    cols: %s\n", paste(cns, collapse=", ")))

  # --- Find time/event pair ---
  tcol <- NA_character_; ecol <- NA_character_
  for (pair in pair_candidates) {
    if (all(pair %in% cns)) {
      tcol <- pair[1]; ecol <- pair[2]; break
    }
  }

  # Case-insensitive fallback
  if (is.na(tcol)) {
    cns_low <- tolower(cns)
    for (pair in pair_candidates) {
      if (all(tolower(pair) %in% cns_low)) {
        tcol <- cns[match(tolower(pair[1]), cns_low)]
        ecol <- cns[match(tolower(pair[2]), cns_low)]
        break
      }
    }
  }

  if (is.na(tcol)) {
    cat(sprintf("    [SKIP] no time/event pair matched for %s\n", nm))
    next
  }

  # --- Find score column ---
  scol <- cns[grepl("^score$|^rs$|risk.*score|riskscore|^riskscore$",
                    cns, ignore.case = TRUE)][1]
  if (is.na(scol)) {
    cat(sprintf("    [SKIP] no score col matched for %s\n", nm))
    next
  }

  cat(sprintf("    -> tcol=%s | ecol=%s | scol=%s\n", tcol, ecol, scol))

  tval <- suppressWarnings(as.numeric(df[[tcol]]))
  ev_raw <- df[[ecol]]
  if (is.character(ev_raw) || is.factor(ev_raw)) {
    ev <- ifelse(grepl("1|dead|deceas|yes|true", as.character(ev_raw), ignore.case = TRUE), 1, 0)
  } else {
    ev <- suppressWarnings(as.numeric(ev_raw))
  }
  sc <- suppressWarnings(as.numeric(df[[scol]]))

  med_t <- median(tval, na.rm = TRUE)
  if (is.na(med_t)) { cat("    median time NA — skip\n"); next }

  if (med_t > 200) {
    t_years <- tval / 365.25; unit <- "days->years"
  } else if (med_t > 15) {
    t_years <- tval / 12.0; unit <- "months->years"
  } else {
    t_years <- tval; unit <- "years"
  }

  ok <- !is.na(t_years) & !is.na(ev) & !is.na(sc) & t_years > 0
  t_y <- t_years[ok]; e_v <- ev[ok]; s_c <- sc[ok]

  cat(sprintf("    unit=%s | med_t=%.2f | n=%d (events=%d)\n",
              unit, med_t, length(t_y), sum(e_v == 1)))
  if (length(t_y) < 10) { cat("    too few obs — skip\n"); next }

  cc <- survival::concordance(Surv(t_y, e_v) ~ s_c, reverse = TRUE)
  cidx <- as.numeric(cc$concordance)

  times_use <- c(1, 3, 5)
  max_t <- max(t_y, na.rm = TRUE)
  times_use <- times_use[times_use < max_t * 0.95]
  if (length(times_use) == 0) times_use <- round(max_t * 0.5)

  aucs <- compute_aucs_safe(t_y, e_v, s_c, times_use)
  auc1 <- if (1 %in% times_use) as.numeric(aucs[as.character(1)]) else NA_real_
  auc3 <- if (3 %in% times_use) as.numeric(aucs[as.character(3)]) else NA_real_
  auc5 <- if (5 %in% times_use) as.numeric(aucs[as.character(5)]) else NA_real_

  grp <- ifelse(s_c > median(s_c, na.rm = TRUE), "High", "Low")
  km_p <- 1 - pchisq(survdiff(Surv(t_y, e_v) ~ grp)$chisq, df = 1)

  outcome_lbl <- paste0(ecol, " (", tcol, ")")
  note_str <- sprintf("Outcome: %s; unit=%s; n=%d; events=%d; med_t=%.2f",
                       outcome_lbl, unit, length(t_y), sum(e_v == 1), med_t)

  cat(sprintf("    -> C=%.4f | AUC1=%.4f | AUC3=%.4f | AUC5=%.4f | KM_p=%.3e\n",
              cidx, auc1, auc3, auc5, km_p))

  add_row(nm, "C_index_L2_only", NA, cidx, note_str)
  add_row(nm, "AUC_1y_L2_only",  NA, auc1, note_str)
  add_row(nm, "AUC_3y_L2_only",  NA, auc3, note_str)
  add_row(nm, "AUC_5y_L2_only",  NA, auc5, note_str)
  add_row(nm, "KM_p",            0.0001, km_p, note_str)
}

if (length(rows) > 0) {
  out <- do.call(rbind, rows)
  write.csv(out, out_csv, row.names = FALSE)
  cat("\nSaved S12 L2 results to:", out_csv, "\n")
} else {
  cat("\nNo survival+risk data.frame matched automatically in any .RData file.\n")
}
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
    parser = argparse.ArgumentParser(description="Run L2 reproduction for S05 and S12")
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

    # ---------------- S05 ----------------
    s05_zips = [f for f in os.listdir(args.zip_dir)
                if f.startswith("S05_") and f.endswith(".zip")]
    if s05_zips:
        s05_dir = extract_zip(
            os.path.join(args.zip_dir, s05_zips[0]),
            os.path.join(args.work_dir, "S05")
        )
        logs.append("=== S05 RAW TEST ===")
        rc, out, err = run_cmd([rscript, "Figure3 glmnet.R"], cwd=s05_dir, timeout=60)
        logs.append(f"Raw Figure3 glmnet.R rc={rc}\nERR: {err[:400]}\n")
        print(f"[S05] Raw Figure3 glmnet.R returncode: {rc}")

        r_file  = os.path.join(args.work_dir, "repro_S05.R")
        out_csv = os.path.abspath(os.path.join(args.work_dir, "s05_l2.csv"))
        with open(r_file, "w", encoding="utf-8") as f:
            f.write(R_S05_REPRO)
        rc2, out2, err2 = run_cmd([rscript, r_file, s05_dir, out_csv], timeout=120)
        logs.append(f"=== S05 L2 RECONSTRUCTED (rc={rc2}) ===\n{out2}\n{err2}\n")
        print(f"[S05] L2 reconstructed returncode: {rc2}")
        if os.path.isfile(out_csv):
            csv_parts.append(out_csv)

    # ---------------- S12 ----------------
    s12_zips = [f for f in os.listdir(args.zip_dir)
                if f.startswith("S12_") and f.endswith(".zip")]
    if s12_zips:
        s12_dir = extract_zip(
            os.path.join(args.zip_dir, s12_zips[0]),
            os.path.join(args.work_dir, "S12")
        )
        logs.append("=== S12 RAW TEST ===")
        wf_files = [f for f in os.listdir(s12_dir)
                    if f.startswith("Workflow") and f.endswith(".R")]
        if wf_files:
            rc, out, err = run_cmd([rscript, wf_files[0]], cwd=s12_dir, timeout=60)
            logs.append(f"Raw {wf_files[0]} rc={rc}\nERR: {err[:400]}\n")
            print(f"[S12] Raw {wf_files[0]} returncode: {rc}")

        r_file  = os.path.join(args.work_dir, "repro_S12.R")
        out_csv = os.path.abspath(os.path.join(args.work_dir, "s12_l2.csv"))
        with open(r_file, "w", encoding="utf-8") as f:
            f.write(R_S12_REPRO)
        rc2, out2, err2 = run_cmd([rscript, r_file, s12_dir, out_csv], timeout=120)
        logs.append(f"=== S12 L2 RECONSTRUCTED (rc={rc2}) ===\n{out2}\n{err2}\n")
        print(f"[S12] L2 reconstructed returncode: {rc2}")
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
