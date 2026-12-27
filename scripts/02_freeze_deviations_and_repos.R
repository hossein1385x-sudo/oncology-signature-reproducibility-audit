# ==============================================================================
# 02_freeze_deviations_and_repos.R
# Pre-Audit Freeze:
#   1) Write standardized deviations_log.csv (4 operational screening deviations)
#   2) Shallow-clone all 20 included GitHub repos & record exact HEAD commit_hash
#   3) Build full file inventory (all extensions, including .txt/extensionless)
# ==============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(stringr)
})

# Paths ------------------------------------------------------------------------

MASTER_FILE <- "data/codebook/included_studies_20_master.csv"
DEV_FILE    <- "data/codebook/deviations_log.csv"
INV_FILE    <- "data/codebook/repo_inventory_20.csv"
REPO_DIR    <- "data/archived_repos"

dir.create("data/codebook/backups", recursive = TRUE, showWarnings = FALSE)
dir.create(REPO_DIR, recursive = TRUE, showWarnings = FALSE)

# 1) Create pre-audit deviations_log.csv ---------------------------------------

today_utc <- format(Sys.time(), "%Y-%m-%d", tz = "UTC")

deviations <- tibble(
  deviation_id = c("DEV-01", "DEV-02", "DEV-03", "DEV-04"),
  date_utc = rep(today_utc, 4),
  stage = c(
    "Screening",
    "Screening",
    "Eligibility / Benchmarking",
    "Screening Metadata"
  ),
  preregistered_plan = c(
    # DEV-01
    "Manual full-text screening of all 1,000 Phase 1 PubMed records, including non-PMC paywalled records (146/1,000).",
    # DEV-02
    "Phase 2 sequential screening capped at random_rank = 2,500 if fewer than 20 eligible studies were found in Phase 1.",
    # DEV-03
    "Exclude studies failing to execute within a 45-minute technical debugging cap (E7_NotExecutable45m).",
    # DEV-04
    "PubMed search window restricted to publication years 2020-2026."
  ),
  actual_deviation = c(
    # DEV-01
    "Restricted operational screening frame to PubMed records with verifiable PMC full-text XML (E0_NoPMCFullText; 85.4% in Phase 1), using automated full-text URL/keyword scanning in ascending random_rank order plus a locked-seed manual QA audit of 30 scan-negative PMC articles to estimate false-negative rate.",
    # DEV-02
    "Extended sequential screening within the same frozen randomized PMID list (seed = 20261221) in 500-record blocks from rank 2,501 to rank 4,182, stopping immediately upon reaching the target N = 20 eligible studies (ranks 4,183-4,500 marked Not_Screened_TargetReached).",
    # DEV-03
    "Converted the 45-minute executability threshold from an exclusion criterion into a reported reproducibility outcome (l2_executable_45m) so that all studies with complete model-training code and accessible data are retained for static leakage auditing and clean Nested CV (L3) benchmarking.",
    # DEV-04
    "Retained exact frozen Entrez query output; 3 Phase 1 records carried electronic/ahead-of-print pub_year metadata tags outside 2020-2026 (one 2019, two 2027) and were flagged in audit_notes (0/3 entered the 20-study included cohort)."
  ),
  rationale = c(
    # DEV-01
    "Single-author feasibility without institutional paywall access; prevents unscalable manual PDF retrieval while preserving unbiased probability sampling.",
    # DEV-02
    "True prevalence of pure bulk RNA-seq survival models with study-specific training code was lower than anticipated (~0.48% of screened ranks); extending the same randomized list preserved unbiased selection to achieve the preregistered N = 20 target.",
    # DEV-03
    "Preserves rare complete-code studies for primary leakage and Nested CV analyses while quantifying real-world execution failure as an explicit meta-research finding rather than discarding informative cases.",
    # DEV-04
    "Maintains exact 1:1 traceability with the frozen Entrez PMID list without post-hoc record deletion."
  ),
  timing_relative_to_analysis = rep(
    "Prior to repository freezing, static code auditing, and L2/L3 benchmarking",
    4
  )
)

write_csv(deviations, DEV_FILE)
message("Saved pre-audit deviations log to: ", DEV_FILE)

# 2) Clone all 20 repositories & capture HEAD commit_hash ----------------------

git_bin <- Sys.which("git")
if (!nzchar(git_bin)) {
  stop("Git is not installed or not on PATH. Install Git and re-run.")
}

inc <- read_csv(MASTER_FILE, show_col_types = FALSE) %>%
  mutate(
    commit_hash = as.character(commit_hash),
    l2_executable_45m = as.character(l2_executable_45m)
  )

# Safety backup before modifying master file
ts <- format(Sys.time(), "%Y%m%d_%H%M%S")
file.copy(
  MASTER_FILE,
  sprintf("data/codebook/backups/included_studies_20_master_%s.csv", ts)
)

if (!"access_date_utc" %in% names(inc)) inc$access_date_utc <- NA_character_
if (!"clone_status" %in% names(inc)) inc$clone_status <- NA_character_
if (!"local_repo_path" %in% names(inc)) inc$local_repo_path <- NA_character_

inv_rows <- vector("list", nrow(inc))

for (i in seq_len(nrow(inc))) {
  sid  <- inc$study_id[i]
  pmid <- inc$pmid[i]
  slug <- trimws(inc$repo_slug[i])
  url  <- sprintf("https://github.com/%s.git", slug)
  dest <- file.path(REPO_DIR, sprintf("%s_%s", sid, pmid))

  message(sprintf("[%02d/%02d] %s | %s", i, nrow(inc), sid, slug))

  # Clone only if not already present -----------------------------------------
  if (!dir.exists(file.path(dest, ".git"))) {
    clone_args <- c(
      "clone", "--depth", "1",
      "-c", "core.longpaths=true",
      "-c", "core.quotepath=false",
      url, dest
    )
    status <- system2(
      git_bin,
      args = clone_args,
      stdout = TRUE,
      stderr = TRUE,
      env = c("GIT_TERMINAL_PROMPT=0")
    )
    exit_code <- attr(status, "status")
    ok <- is.null(exit_code) || exit_code == 0
  } else {
    message("   Already cloned locally; reading HEAD commit hash...")
    ok <- TRUE
  }

  # Record hash and file inventory --------------------------------------------
  if (ok && dir.exists(file.path(dest, ".git"))) {
    sha <- system2(
      git_bin,
      args = c("-C", dest, "rev-parse", "HEAD"),
      stdout = TRUE,
      stderr = TRUE
    )
    inc$commit_hash[i]     <- trimws(sha[1])
    inc$access_date_utc[i] <- today_utc
    inc$clone_status[i]    <- "OK"
    inc$local_repo_path[i] <- dest

    # Full file inventory (excluding .git internals)
    all_f <- list.files(dest, recursive = TRUE, all.files = FALSE)
    exts <- tolower(tools::file_ext(all_f))
    exts[exts == ""] <- "(no_ext)"
    ext_tbl <- sort(table(exts), decreasing = TRUE)
    ext_str <- paste(
      sprintf("%s:%d", names(ext_tbl), as.integer(ext_tbl)),
      collapse = "; "
    )

    inv_rows[[i]] <- tibble(
      study_id      = sid,
      pmid          = pmid,
      repo_slug     = slug,
      commit_hash   = inc$commit_hash[i],
      n_total_files = length(all_f),
      extensions    = ext_str,
      files_list    = paste(head(all_f, 150), collapse = " | ")
    )
  } else {
    inc$clone_status[i] <- "FAILED_CHECK_NETWORK_OR_ACCESS"
    warning(sprintf(
      "Clone failed for %s (%s). Re-run script after checking connection.",
      sid, url
    ))
    inv_rows[[i]] <- tibble(
      study_id      = sid,
      pmid          = pmid,
      repo_slug     = slug,
      commit_hash   = NA_character_,
      n_total_files = NA_integer_,
      extensions    = NA_character_,
      files_list    = NA_character_
    )
  }
}

# Save outputs -----------------------------------------------------------------

write_csv(inc, MASTER_FILE)
write_csv(bind_rows(inv_rows), INV_FILE)

cat("\n==================== FREEZE COMPLETE ====================\n")
print(inc %>% select(study_id, pmid, repo_slug, clone_status, commit_hash))
cat("\nUpdated master :", MASTER_FILE, "\n")
cat("Deviations log :", DEV_FILE, "\n")
cat("File inventory :", INV_FILE, "\n")
cat("=========================================================\n")
