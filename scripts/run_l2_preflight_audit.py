#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Phase L2 Automated Preflight & Raw-Syntax Reproducibility Audit (S01-S20)
-------------------------------------------------------------------------
Scans all 20 archived GitHub repository ZIPs on your local machine:
  1. Extracts only code & small metadata files (skips heavy .tif/.jpg/.png/.pdf images
     to stay lightweight on 8 GB RAM).
  2. Runs R `parse(file=...)` on every .R/.r script (if Rscript is on PATH) and
     Python `ast.parse()` on every .py script to empirically verify fatal syntax errors.
  3. Detects hardcoded local paths (C:\\, D:\\, E:/, /Users/, etc.), seed declarations,
     and required R/Python packages.
  4. Outputs:
       - l2_automated_preflight_report.csv  (per-study empirical L2 summary)
       - l2_syntax_and_path_errors.txt      (exact file & line error log)

Usage:
    python run_l2_preflight_audit.py
    python run_l2_preflight_audit.py --zip_dir "path/to/archived_repos_zip"
"""

import argparse
import ast
import csv
import os
import re
import shutil
import subprocess
import zipfile

# --- Base directory (defaults to repo root; override via PROJECT_ROOT env var) ---
BASE_DIR        = os.path.abspath(os.environ.get("PROJECT_ROOT", "."))
DATA_DIR        = os.path.join(BASE_DIR, "data")
CODEBOOK_DIR    = os.path.join(DATA_DIR, "codebook")
SANDBOX_DIR     = os.path.join(DATA_DIR, "l2_sandbox")

DEFAULT_ZIP_DIR = os.path.join(DATA_DIR, "archived_repos_zip")
DEFAULT_REPORT  = os.path.join(CODEBOOK_DIR, "l2_automated_preflight_report.csv")
DEFAULT_ERRLOG  = os.path.join(CODEBOOK_DIR, "l2_syntax_and_path_errors.txt")

SKIP_EXTS = {".tif", ".tiff", ".jpg", ".jpeg", ".png", ".pdf", ".docx", ".pptx", ".mp4"}
CODE_EXTS = {".r", ".rmd", ".qmd", ".py", ".pl", ".sh"}

HARDCODED_PATH_RE = re.compile(
    r"""(['"])(?:[A-Za-z]:\\|[A-Za-z]:/|/Users/|/home/|/Volumes/|\\\\)""",
    re.IGNORECASE,
)
SEED_RE = re.compile(r"\b(set\.seed|random_state|np\.random\.seed|torch\.manual_seed|seed\s*=)\b", re.IGNORECASE)
R_PKG_RE = re.compile(r"\b(?:library|require)\s*\(\s*['\"]?([A-Za-z0-9._]+)['\"]?")
PY_PKG_RE = re.compile(r"^\s*(?:import|from)\s+([A-Za-z0-9_]+)", re.MULTILINE)


def find_rscript():
    r_bin = shutil.which("Rscript")
    if r_bin:
        return r_bin
    # Common Windows R installation fallback
    r_root = r"C:\Program Files\R"
    if os.path.isdir(r_root):
        vers = sorted(os.listdir(r_root), reverse=True)
        for v in vers:
            cand = os.path.join(r_root, v, "bin", "Rscript.exe")
            if os.path.isfile(cand):
                return cand
    return None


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


def check_r_syntax(rscript_bin, filepath):
    """
    Run R's parse() on the given R file.
    Uses text=False (binary capture) and UTF-8 decoding with errors='replace'
    to avoid Windows cp1252 UnicodeDecodeError when R emits non-ASCII output.
    """
    if not rscript_bin:
        return None, "Rscript_Not_Found"

    fp_norm = filepath.replace("\\", "/")
    cmd = [rscript_bin, "-e", f'parse(file="{fp_norm}")']

    try:
        # text=False -> capture raw bytes (avoids cp1252 decode crash in reader thread)
        proc = subprocess.run(cmd, capture_output=True, timeout=15)

        if proc.returncode == 0:
            return True, ""

        err_bytes = proc.stderr if proc.stderr else proc.stdout
        err = _decode_safely(err_bytes).strip()
        if not err:
            err = "Unknown R parse error"
        return False, err.splitlines()[0][:200]

    except Exception as e:
        return False, f"SubprocessError: {e}"


def check_py_syntax(filepath):
    try:
        with open(filepath, "r", encoding="utf-8", errors="replace") as f:
            src = f.read()
        ast.parse(src, filename=filepath)
        return True, ""
    except SyntaxError as e:
        return False, f"SyntaxError line {e.lineno}: {e.msg}"
    except Exception as e:
        return False, str(e)


def main():
    parser = argparse.ArgumentParser(description="L2 Preflight Reproducibility Audit")
    parser.add_argument("--zip_dir", default=DEFAULT_ZIP_DIR,
                        help="Folder containing S01..S20 zip files")
    parser.add_argument("--sandbox_dir", default=SANDBOX_DIR,
                        help="Output sandbox for extracted code")
    parser.add_argument("--report_csv", default=DEFAULT_REPORT,
                        help="Output path for the CSV report")
    parser.add_argument("--error_log", default=DEFAULT_ERRLOG,
                        help="Output path for the text error log")
    args = parser.parse_args()

    # Ensure output folders exist
    os.makedirs(os.path.dirname(args.report_csv), exist_ok=True)
    os.makedirs(os.path.dirname(args.error_log), exist_ok=True)
    os.makedirs(args.sandbox_dir, exist_ok=True)

    if not os.path.isdir(args.zip_dir):
        print(f"[ERROR] Zip directory not found: {args.zip_dir}")
        print('Run with: python run_l2_preflight_audit.py --zip_dir "YOUR_PATH"')
        return

    rscript_bin = find_rscript()
    print(f"Rscript detected: {rscript_bin or 'NOT FOUND (R syntax checks will be skipped)'}")

    zips = sorted(f for f in os.listdir(args.zip_dir)
                  if f.lower().endswith(".zip") and re.match(r"^S\d\d_", f))
    print(f"Found {len(zips)} study ZIP archives in {args.zip_dir}\n")

    report_rows = []
    error_logs = []

    for zf_name in zips:
        sid = zf_name[:3]
        zpath = os.path.join(args.zip_dir, zf_name)
        study_dir = os.path.join(args.sandbox_dir, sid)
        os.makedirs(study_dir, exist_ok=True)

        n_r = n_py = n_other_code = 0
        r_parse_fail = 0
        py_parse_fail = 0
        hardcoded_hits = 0
        seed_hits = 0
        pkgs = set()
        study_errs = []

        with zipfile.ZipFile(zpath, "r") as zf:
            for member in zf.infolist():
                if member.is_dir():
                    continue
                ext = os.path.splitext(member.filename)[1].lower()
                if ext in SKIP_EXTS:
                    continue
                # Extract code files + small text files (< 2 MB)
                is_code = ext in CODE_EXTS or os.path.basename(member.filename) in {"main", "code.txt"}
                if not is_code and member.file_size > 2 * 1024 * 1024:
                    continue

                target_path = os.path.join(study_dir, member.filename)
                os.makedirs(os.path.dirname(target_path), exist_ok=True)
                try:
                    with zf.open(member) as src, open(target_path, "wb") as dst:
                        shutil.copyfileobj(src, dst)
                except Exception as e:
                    study_errs.append(f"  [EXTRACT_ERR] {member.filename}: {e}")
                    continue

                if not is_code:
                    continue

                try:
                    with open(target_path, "r", encoding="utf-8", errors="replace") as f:
                        content = f.read()
                except Exception:
                    continue

                # Scan hardcoded paths & seeds
                if HARDCODED_PATH_RE.search(content):
                    hardcoded_hits += 1
                    study_errs.append(f"  [HARDCODED_PATH] {member.filename}")
                if SEED_RE.search(content):
                    seed_hits += 1

                if ext == ".r" or os.path.basename(member.filename) in {"main", "code.txt"}:
                    n_r += 1
                    pkgs.update(R_PKG_RE.findall(content))
                    ok, msg = check_r_syntax(rscript_bin, target_path)
                    if ok is False:
                        r_parse_fail += 1
                        study_errs.append(f"  [R_PARSE_FAIL] {member.filename} -> {msg}")
                elif ext == ".py":
                    n_py += 1
                    pkgs.update(PY_PKG_RE.findall(content))
                    ok, msg = check_py_syntax(target_path)
                    if ok is False:
                        py_parse_fail += 1
                        study_errs.append(f"  [PY_PARSE_FAIL] {member.filename} -> {msg}")
                else:
                    n_other_code += 1
                    if ext in {".rmd", ".qmd"}:
                        pkgs.update(R_PKG_RE.findall(content))

        parse_status = "PASS" if (r_parse_fail == 0 and py_parse_fail == 0) else "FAIL_SYNTAX"
        print(
            f"[{sid}] R={n_r:2d} (fail={r_parse_fail}) | Py={n_py:2d} (fail={py_parse_fail}) | "
            f"HardcodedPaths={hardcoded_hits:2d} | Seeds={seed_hits:2d} | {parse_status}"
        )

        report_rows.append({
            "study_id": sid,
            "zip_file": zf_name,
            "n_r_scripts": n_r,
            "r_parse_failures": r_parse_fail,
            "n_py_scripts": n_py,
            "py_parse_failures": py_parse_fail,
            "n_other_code": n_other_code,
            "scripts_with_hardcoded_paths": hardcoded_hits,
            "scripts_with_seed": seed_hits,
            "empirical_raw_parse_pass": 1 if (r_parse_fail == 0 and py_parse_fail == 0) else 0,
            "n_unique_packages": len(pkgs),
            "packages_detected": "; ".join(sorted(pkgs))[:500],
        })

        if study_errs:
            error_logs.append(f"=== {sid} ({zf_name}) ===\n" + "\n".join(study_errs) + "\n")

    # --- Write outputs to the absolute paths ---
    if report_rows:
        with open(args.report_csv, "w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(report_rows[0].keys()))
            writer.writeheader()
            writer.writerows(report_rows)
    else:
        print("[WARN] No report rows; CSV not written.")

    with open(args.error_log, "w", encoding="utf-8") as f:
        f.write("\n".join(error_logs))

    print("\n" + "=" * 75)
    print(f"Saved: {args.report_csv}")
    print(f"Saved: {args.error_log}")
    print(f"Sandbox: {args.sandbox_dir}")
    print("=" * 75)


if __name__ == "__main__":
    main()
