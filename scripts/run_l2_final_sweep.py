#!/usr/bin/env python3
# -*- coding: utf-8 -*-
'''
L2 Final Fix — GitHub packages + pandoc force + S03 freeze-guard analysis
-------------------------------------------------------------------------
Tries to install the 4 stubborn packages that failed from CRAN:
  - RisktypeProfiler (GitHub-only)
  - gbm (CRAN; may need Rtools)
  - estimate (CRAN; may need Rtools)
  - plsRcox (GitHub: kechen759/plsRcox)

Also:
  - Force TinyTeX/pandoc (tinytex::install_tinytex(force=TRUE))
  - Inspect S03 archive for analysis_freeze.csv (pre-registration guard)
  - Re-run only the 6 affected studies: S01, S02, S08, S15, S19 + S03
'''

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import time
import zipfile

BASE_DIR        = os.path.abspath(os.environ.get("PROJECT_ROOT", "."))
DATA_DIR        = os.path.join(BASE_DIR, "data")
CODEBOOK_DIR    = os.path.join(DATA_DIR, "codebook")

DEFAULT_ZIP_DIR = os.path.join(DATA_DIR, "archived_repos_zip")
DEFAULT_WORK    = os.path.join(DATA_DIR, "l2_final_fix")
DEFAULT_RESULT  = os.path.join(CODEBOOK_DIR, "l2_final_fix_results.csv")
DEFAULT_LOG     = os.path.join(CODEBOOK_DIR, "l2_final_fix_log.txt")

# Studies that still failed and could be fixed with GitHub installs / pandoc
FOCUS_STUDIES = [
    ("S01", "R",   "20241125_BRCA.R"),
    ("S02", "RMD", "data_analysis.Rmd"),
    ("S08", "R",   "main"),
    ("S15", "R",   "scripts/20230913_BRCA.R"),
    ("S19", "R",   "bulk_pipeline.R"),
]

# ────────────────────────────────────────────────────────────────────────────
# R script: install GitHub-only packages + force TinyTeX
# ────────────────────────────────────────────────────────────────────────────
R_INSTALL_GITHUB = r'''
log_msg <- function(...) {
  cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")))
  cat(..., "\n", sep = "")
  flush.console()
}

cran_repos <- "https://cloud.r-project.org"

# Ensure remotes
if (!requireNamespace("remotes", quietly = TRUE)) {
  log_msg("Installing remotes ...")
  install.packages("remotes", repos = cran_repos)
}

# ─────────────────────────────────────────────────────────────
# 1. GitHub-only packages
# ─────────────────────────────────────────────────────────────
github_pkgs <- list(
  RisktypeProfiler = "chunyuhe2020/RisktypeProfiler",   # try multiple; fallback below
  plsRcox          = "kechen759/plsRcox"
)

for (p in names(github_pkgs)) {
  if (requireNamespace(p, quietly = TRUE)) {
    log_msg("  ", p, " already installed")
    next
  }
  repo <- github_pkgs[[p]]
  log_msg("GitHub: installing ", p, " from ", repo, " ...")
  t0 <- Sys.time()
  tryCatch({
    remotes::install_github(repo, upgrade = "never", quiet = FALSE)
    ok <- requireNamespace(p, quietly = TRUE)
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    log_msg("  ", if (ok) "OK " else "FAIL ", p, " (", round(el, 1), " min)")
  }, error = function(e) {
    log_msg("  GitHub FAIL ", p, ": ", conditionMessage(e))
  })
}

# ─────────────────────────────────────────────────────────────
# 2. CRAN packages that need compilation — try source install
# ─────────────────────────────────────────────────────────────
for (p in c("gbm", "estimate")) {
  if (requireNamespace(p, quietly = TRUE)) {
    log_msg("  ", p, " already installed")
    next
  }
  log_msg("CRAN: trying binary then source for ", p, " ...")
  ok <- tryCatch({
    install.packages(p, repos = cran_repos, type = "binary")
    requireNamespace(p, quietly = TRUE)
  }, error = function(e) FALSE)
  if (!ok) {
    ok <- tryCatch({
      install.packages(p, repos = cran_repos, type = "source")
      requireNamespace(p, quietly = TRUE)
    }, error = function(e) FALSE)
  }
  log_msg("  ", if (ok) "OK " else "FAIL ", p)
}

# ─────────────────────────────────────────────────────────────
# 3. Force TinyTeX / pandoc
# ─────────────────────────────────────────────────────────────
if (requireNamespace("rmarkdown", quietly = TRUE) && !rmarkdown::pandoc_available()) {
  log_msg("PANDOC: force-installing TinyTeX ...")
  tryCatch({
    if (!requireNamespace("tinytex", quietly = TRUE)) {
      install.packages("tinytex", repos = cran_repos)
    }
    tinytex::install_tinytex(force = TRUE)
    log_msg("  pandoc available: ", rmarkdown::pandoc_available())
  }, error = function(e) {
    log_msg("  TinyTeX force install FAIL: ", conditionMessage(e))
  })
} else if (requireNamespace("rmarkdown", quietly = TRUE)) {
  log_msg("  pandoc already available")
}

# ─────────────────────────────────────────────────────────────
# 4. Final status
# ─────────────────────────────────────────────────────────────
cat("\n===PACKAGE_STATUS_JSON===\n")
for (p in c("RisktypeProfiler", "plsRcox", "gbm", "estimate")) {
  cat(sprintf("PKG|%s|%s\n", p,
              if (requireNamespace(p, quietly = TRUE)) "OK" else "MISSING"))
}
if (requireNamespace("rmarkdown", quietly = TRUE)) {
  cat(sprintf("PKG|%s|%s\n", "pandoc",
              if (rmarkdown::pandoc_available()) "OK" else "MISSING"))
}
cat("===END_PACKAGE_STATUS===\n")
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


def extract_light(zip_path, dest_dir):
    os.makedirs(dest_dir, exist_ok=True)
    with zipfile.ZipFile(zip_path, "r") as zf:
        for m in zf.infolist():
            if m.is_dir():
                continue
            ext = os.path.splitext(m.filename)[1].lower()
            if ext in {".tif", ".tiff", ".jpg", ".jpeg", ".png", ".pdf",
                       ".docx", ".pptx", ".mp4"}:
                continue
            if m.file_size > 15 * 1024 * 1024:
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


def run_cmd_streaming(cmd, cwd=None, timeout=300, quiet=False):
    if not quiet:
        print(f"\n>>> CMD: {' '.join(str(c) for c in cmd)}\n")
        sys.stdout.flush()
    try:
        proc = subprocess.Popen(
            cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=False, bufsize=1,
        )
        full_out = []
        deadline = time.time() + timeout
        for raw_line in iter(proc.stdout.readline, b""):
            if time.time() > deadline:
                proc.kill()
                return -2, "".join(full_out), f"TimeoutExpired ({timeout}s)"
            s = _decode_safely(raw_line)
            full_out.append(s)
            if not quiet:
                sys.stdout.write(s); sys.stdout.flush()
        proc.wait()
        return proc.returncode, "".join(full_out), ""
    except Exception as e:
        return -1, "", str(e)


def inspect_s03_freeze_guard(zip_dir):
    """
    Inspect S03 archive for analysis_freeze.csv — the pre-registration guard
    file that the study's own code requires.
    """
    print("\n" + "=" * 72)
    print("  S03 FREEZE-GUARD INSPECTION")
    print("=" * 72)
    sys.stdout.flush()

    s03_zips = [f for f in os.listdir(zip_dir)
                if f.startswith("S03_") and f.endswith(".zip")]
    if not s03_zips:
        print("  S03 zip NOT FOUND")
        return

    zpath = os.path.join(zip_dir, s03_zips[0])
    with zipfile.ZipFile(zpath, "r") as zf:
        all_files = zf.namelist()

    # Look for freeze-related files
    freeze_hits = [f for f in all_files
                   if "freeze" in f.lower() or "registry" in f.lower()]
    print(f"  Archive: {s03_zips[0]}")
    print(f"  Total files: {len(all_files)}")
    print(f"  Freeze/registry-related files: {len(freeze_hits)}")

    if freeze_hits:
        print("  Found:")
        for h in freeze_hits[:20]:
            print(f"    - {h}")
    else:
        print("  ⚠️  NO freeze/registry files found — analysis_freeze.csv was NOT archived")
        print("  → The guard is in the code but the required file is missing")
        print("  → This is a REPRODUCIBILITY STRENGTH (guard exists)")
        print("    BUT the required file wasn't archived → blocks reproduction")

    # Look for any "freeze" mention in R scripts
    r_files = [f for f in all_files if f.endswith(".R")]
    for rf in r_files[:5]:  # check first 5
        try:
            with zipfile.ZipFile(zpath, "r") as zf:
                content = zf.read(rf).decode("utf-8", errors="replace")
            if "analysis_freeze" in content.lower() or "freeze" in content.lower():
                # Find the line(s) mentioning it
                for line in content.splitlines():
                    if "analysis_freeze" in line.lower() or "freeze" in line.lower():
                        print(f"\n  Script {rf}:")
                        print(f"    {line.strip()[:120]}")
                        break
                break
        except Exception:
            pass


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--zip_dir", default=DEFAULT_ZIP_DIR)
    parser.add_argument("--work_dir", default=DEFAULT_WORK)
    parser.add_argument("--result_csv", default=DEFAULT_RESULT)
    parser.add_argument("--log_file", default=DEFAULT_LOG)
    parser.add_argument("--timeout", type=int, default=300)
    parser.add_argument("--skip_github_install", action="store_true")
    args = parser.parse_args()

    rscript = find_rscript()
    if not rscript:
        print("[ERROR] Rscript not found.")
        return

    print("=" * 72)
    print("  L2 FINAL FIX — GitHub packages + pandoc force")
    print("=" * 72)
    print(f"  Rscript: {rscript}")
    print(f"  Timeout: {args.timeout}s")
    print("=" * 72)
    sys.stdout.flush()

    os.makedirs(args.work_dir, exist_ok=True)
    os.makedirs(os.path.dirname(args.result_csv), exist_ok=True)
    os.makedirs(os.path.dirname(args.log_file), exist_ok=True)

    logs = []

    # ─────────────────────────────────────────────────────────────
    # STEP 1: Inspect S03 freeze guard
    # ─────────────────────────────────────────────────────────────
    inspect_s03_freeze_guard(args.zip_dir)

    # ─────────────────────────────────────────────────────────────
    # STEP 2: Install GitHub packages + pandoc force
    # ─────────────────────────────────────────────────────────────
    if not args.skip_github_install:
        print("\n" + "=" * 72)
        print("  STEP 2: Installing GitHub-only packages + force pandoc")
        print("=" * 72)
        sys.stdout.flush()

        r_file = os.path.join(args.work_dir, "_install_github.R")
        with open(r_file, "w", encoding="utf-8") as f:
            f.write(R_INSTALL_GITHUB)

        t0 = time.time()
        rc, out, err = run_cmd_streaming(
            [rscript, r_file], timeout=1800, quiet=False,
        )
        elapsed = time.time() - t0
        print(f"\n>>> Install finished in {elapsed/60:.1f} min (rc={rc})")
        logs.append(f"=== GITHUB + PANDOC INSTALL (rc={rc}) ===\n{out}\n{err}\n")

    # ─────────────────────────────────────────────────────────────
    # STEP 3: Re-run focus studies
    # ─────────────────────────────────────────────────────────────
    print("\n" + "=" * 72)
    print(f"  STEP 3: Re-running {len(FOCUS_STUDIES)} studies")
    print("=" * 72)
    sys.stdout.flush()

    results = {}
    for sid, kind, target in FOCUS_STUDIES:
        zips = [f for f in os.listdir(args.zip_dir)
                if f.startswith(f"{sid}_") and f.endswith(".zip")]
        if not zips:
            continue

        sdir = extract_light(
            os.path.join(args.zip_dir, zips[0]),
            os.path.join(args.work_dir, sid)
        )

        if kind == "R":
            cmd = [rscript, target]; display = target
        elif kind == "RMD":
            cmd = [rscript, "-e", f"rmarkdown::render('{target}')"]
            display = f"rmarkdown::render('{target}')"
        else:
            cmd = [rscript, target]; display = target

        print(f"\n[{sid}] {display}")
        sys.stdout.flush()

        t0 = time.time()
        rc, out, err = run_cmd_streaming(cmd, cwd=sdir, timeout=args.timeout, quiet=True)
        el = time.time() - t0

        combined = err + "\n" + out
        # Categorize
        m = re.search(r"there is no package called ['\"]([A-Za-z0-9._]+)['\"]", combined)
        if m:
            cat = "PACKAGE_MISSING"; detail = f"missing: {m.group(1)}"
        elif "pandoc version" in combined:
            cat = "PANDOC_MISSING"; detail = "pandoc still missing"
        else:
            cat = "OTHER" if rc != 0 else "PASS"
            detail = next((ln.strip() for ln in combined.splitlines()
                           if "error" in ln.lower()), combined[:180])

        icon = "PASS ✓" if rc == 0 else f"FAIL ({cat})"
        print(f"  -> {icon} rc={rc} in {el:.1f}s | {detail[:120]}")
        sys.stdout.flush()

        results[sid] = {
            "study_id": sid,
            "command": display,
            "timeout_sec": args.timeout,
            "elapsed_sec": round(el, 1),
            "raw_returncode": rc,
            "pass": 1 if rc == 0 else 0,
            "category": cat,
            "detail": detail[:250],
        }
        logs.append(f"=== {sid} ===\nrc={rc} | {cat} | {detail[:200]}\n{out[:300]}\n")

    # ─────────────────────────────────────────────────────────────
    # STEP 4: Write outputs
    # ─────────────────────────────────────────────────────────────
    rows = list(results.values())
    if rows:
        with open(args.result_csv, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"\n>>> Saved: {args.result_csv}")

    with open(args.log_file, "w", encoding="utf-8") as f:
        f.write("\n".join(logs))
    print(f">>> Saved: {args.log_file}")

    # ─────────────────────────────────────────────────────────────
    # STEP 5: Final summary
    # ─────────────────────────────────────────────────────────────
    if rows:
        print("\n" + "=" * 72)
        print("  FINAL")
        print("=" * 72)
        n_pass = sum(r["pass"] for r in rows)
        print(f"\n  Passed: {n_pass} / {len(rows)}\n")
        print(f"  {'SID':<5} {'PASS':<6} {'CATEGORY':<16} {'DETAIL':<60}")
        print(f"  {'-'*5} {'-'*6} {'-'*16} {'-'*60}")
        for r in rows:
            icon = "✓" if r["pass"] else "✗"
            print(f"  {r['study_id']:<5} {icon:<6} {r['category']:<16} {r['detail'][:60]}")


if __name__ == "__main__":
    main()
