# ==============================================================================
# 01b_interactive_screening_helper.R
# Fast, audit-safe screening helper for Phase 1 (ranks 1-1000)
# ==============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(tibble)
})

# --- Base directory (defaults to repo root; override via PROJECT_ROOT env var) ---
BASE_DIR      <- Sys.getenv("PROJECT_ROOT", unset = ".")
RAW_FILE      <- file.path(BASE_DIR, "data", "raw", "pubmed_sample_enriched_1000.csv")
LOG_FILE      <- file.path(BASE_DIR, "data", "codebook", "screening_log.csv")
QA_FILE       <- file.path(BASE_DIR, "data", "codebook", "qa_nocode_sample30.csv")
BACKUP_DIR    <- file.path(BASE_DIR, "data", "codebook", "backups")

# --- Helper: safe backup before any write ---
backup_log <- function() {
  dir.create(BACKUP_DIR, recursive = TRUE, showWarnings = FALSE)
  ts <- format(Sys.time(), "%Y%m%d_%H%M%S")
  file.copy(LOG_FILE, file.path(BACKUP_DIR, sprintf("screening_log_%s.csv", ts)))
}

# --- Helper: load & join metadata with screening log ---
load_screening_data <- function() {
  raw <- read_csv(RAW_FILE, show_col_types = FALSE)
  log <- read_csv(LOG_FILE, show_col_types = FALSE)
  
  # Ensure standard character/numeric types to prevent NA type conflicts
  char_cols <- intersect(c("inclusion_status", "exclusion_reason", "notes"), names(log))
  for (cc in char_cols) log[[cc]] <- as.character(log[[cc]])
  
  list(raw = raw, log = log)
}

# ==============================================================================
# STEP 1 (RUN ONCE): Auto-assign verified PMC non-code papers to E3_NoCode
#                    + export 30-paper random QA sample for reviewer validation
# ==============================================================================
run_auto_nocode <- function(seed = 20261221) {
  d <- load_screening_data()
  raw <- d$raw
  log <- d$log
  
  # --- FIX: screening_log.csv already has auto_repo_detected & auto_code_mention.
  #     Joining them again from `raw` creates _x/_y suffixes and breaks the
  #     filter. Only join pmc_checked from raw (it is not in the log).
  joined <- log %>%
    left_join(
      raw %>% select(pmid, pmc_checked),
      by = "pmid"
    )
  
  idx <- which(
    is.na(joined$inclusion_status) &
      !is.na(joined$pmc_checked)        & joined$pmc_checked        == 1 &
      !is.na(joined$auto_repo_detected) & joined$auto_repo_detected == 0 &
      !is.na(joined$auto_code_mention)  & joined$auto_code_mention  == 0
  )
  
  if (length(idx) == 0) {
    message("No eligible unscreened PMC-verified no-code rows left to auto-assign.")
    return(invisible(NULL))
  }
  
  backup_log()
  
  log$inclusion_status[idx]  <- "Excluded"
  log$exclusion_reason[idx]  <- "E3_NoCode"
  if ("code_link_present" %in% names(log)) log$code_link_present[idx] <- 0
  if ("notes" %in% names(log)) {
    log$notes[idx] <- "Auto-excluded: PMC full-text XML verified, 0 repo URLs & 0 code mentions"
  }
  
  write_csv(log, LOG_FILE)
  message(sprintf("Done: %d PMC-verified no-code rows marked as E3_NoCode.", length(idx)))
  
  # Create 30-paper random QA verification file (once)
  if (!file.exists(QA_FILE)) {
    set.seed(seed)
    qa_n <- min(30, length(idx))
    qa_idx <- sort(sample(idx, qa_n))
    qa_df <- raw %>%
      filter(pmid %in% log$pmid[qa_idx]) %>%
      select(any_of(c("random_rank", "pmid", "doi", "pmcid", "title"))) %>%
      mutate(qa_manual_code_found = NA_integer_, qa_notes = NA_character_)
    write_csv(qa_df, QA_FILE)
    message(sprintf("Saved %d-paper QA validation sample to: %s", qa_n, QA_FILE))
  }
}

# ==============================================================================
# STEP 2: Interactive console screener for remaining rows (in random_rank order)
# ==============================================================================
screen_interactive <- function() {
  d <- load_screening_data()
  raw <- d$raw
  log <- d$log
  backup_log()
  
  # Modality regex only for visual HINT (never auto-excludes)
  non_bulk_regex <- regex(
    "microarray|single[- ]cell|scrna|snrna|methylation|radiomics|proteomic|metabolomic|whole[- ]slide|wsi|multi[- ]omics",
    ignore_case = TRUE
  )
  
  todo_idx <- which(is.na(log$inclusion_status))
  if (length(todo_idx) == 0) {
    message("All rows in screening_log.csv are already screened!")
    return(invisible(NULL))
  }
  
  # Sort strictly by random_rank
  if ("random_rank" %in% names(log)) {
    todo_idx <- todo_idx[order(log$random_rank[todo_idx])]
  }
  
  message(sprintf("\nRemaining rows to screen manually: %d\n", length(todo_idx)))
  
  for (pos in seq_along(todo_idx)) {
    i <- todo_idx[pos]
    cur_pmid <- log$pmid[i]
    meta <- raw %>% filter(pmid == cur_pmid) %>% slice(1)
    
    title_txt <- if ("title" %in% names(meta)) meta$title else meta$title_short
    abs_txt   <- if ("abstract" %in% names(meta)) meta$abstract else "(No abstract column)"
    hint_hits <- unique(unlist(str_extract_all(paste(title_txt, abs_txt), non_bulk_regex)))
    
    cat("\n====================================================================\n")
    cat(sprintf("[%d/%d] Rank: %s | PMID: %s | Year: %s | Journal: %s\n",
                pos, length(todo_idx),
                log$random_rank[i], cur_pmid,
                meta$pub_year, meta$journal))
    cat("--------------------------------------------------------------------\n")
    cat("TITLE:\n", str_wrap(title_txt, width = 76), "\n\n", sep = "")
    cat("ABSTRACT:\n", str_wrap(str_trunc(as.character(abs_txt), 1100), width = 76), "\n\n", sep = "")
    cat(sprintf("PMC checked: %s | Auto Repo: %s | Code Mention: %s | Needs Manual FT: %s\n",
                meta$pmc_checked, meta$auto_repo_detected,
                meta$auto_code_mention, meta$needs_manual_fulltext_check))
    if (!is.na(meta$auto_repo_urls) && nzchar(meta$auto_repo_urls)) {
      cat("AUTO URLS: ", meta$auto_repo_urls, "\n", sep = "")
    }
    if (length(hint_hits) > 0) {
      cat(">>> MODALITY HINT (verify): ", paste(hint_hits, collapse = ", "), "\n", sep = "")
    }
    cat("--------------------------------------------------------------------\n")
    cat("[1] E1_OffTopic   [2] E2_WrongModality  [3] E3_NoCode   [4] E4_DeadLink\n")
    cat("[5] E5_Incomplete [6] E6_NoData         [7] E7_Fail45m  [i] INCLUDED\n")
    cat("[d] Open DOI      [p] Open PubMed       [r] Open Repo   [s] Skip   [q] Quit\n")
    
    repeat {
      ans <- tolower(trimws(readline("Action > ")))
      
      if (ans == "d") {
        if (!is.na(meta$doi) && nzchar(meta$doi)) {
          browseURL(paste0("https://doi.org/", meta$doi))
        } else message("No DOI available; press 'p' for PubMed.")
        next
      }
      if (ans == "p") {
        browseURL(paste0("https://pubmed.ncbi.nlm.nih.gov/", cur_pmid, "/"))
        next
      }
      if (ans == "r") {
        if (!is.na(meta$auto_repo_urls) && nzchar(meta$auto_repo_urls)) {
          first_url <- trimws(str_split(meta$auto_repo_urls, ";|\\||,|\\s+")[[1]][1])
          browseURL(first_url)
        } else message("No auto-detected repo URL for this row.")
        next
      }
      if (ans == "s") {
        message("Skipped.")
        break
      }
      if (ans == "q") {
        message("Progress saved. Exiting.")
        return(invisible(NULL))
      }
      
      if (ans %in% c("1", "2", "3", "4", "5", "6", "7", "i")) {
        # Set hierarchical columns safely if they exist in screening_log.csv
        set_col <- function(col, val) {
          if (col %in% names(log)) log[[col]][i] <<- val
        }
        
        if (ans == "1") {
          set_col("topic_eligible", 0)
          set_col("inclusion_status", "Excluded")
          set_col("exclusion_reason", "E1_OffTopic")
        } else if (ans == "2") {
          set_col("topic_eligible", 1); set_col("modality_eligible", 0)
          set_col("inclusion_status", "Excluded")
          set_col("exclusion_reason", "E2_WrongModality")
        } else if (ans == "3") {
          set_col("topic_eligible", 1); set_col("modality_eligible", 1); set_col("code_link_present", 0)
          set_col("inclusion_status", "Excluded")
          set_col("exclusion_reason", "E3_NoCode")
        } else if (ans == "4") {
          set_col("topic_eligible", 1); set_col("modality_eligible", 1)
          set_col("code_link_present", 1); set_col("code_accessible", 0)
          set_col("inclusion_status", "Excluded")
          set_col("exclusion_reason", "E4_DeadLink")
        } else if (ans == "5") {
          set_col("topic_eligible", 1); set_col("modality_eligible", 1)
          set_col("code_link_present", 1); set_col("code_accessible", 1); set_col("code_complete", 0)
          set_col("inclusion_status", "Excluded")
          set_col("exclusion_reason", "E5_IncompleteOrHardcoded")
        } else if (ans == "6") {
          set_col("topic_eligible", 1); set_col("modality_eligible", 1)
          set_col("code_link_present", 1); set_col("code_accessible", 1)
          set_col("code_complete", 1); set_col("data_accessible", 0)
          set_col("inclusion_status", "Excluded")
          set_col("exclusion_reason", "E6_NoData")
        } else if (ans == "7") {
          mins <- suppressWarnings(as.numeric(readline("debug_minutes (e.g., 45): ")))
          set_col("topic_eligible", 1); set_col("modality_eligible", 1)
          set_col("code_link_present", 1); set_col("code_accessible", 1)
          set_col("code_complete", 1); set_col("data_accessible", 1)
          set_col("reproducible_45m", 0); set_col("debug_minutes", mins)
          set_col("inclusion_status", "Excluded")
          set_col("exclusion_reason", "E7_NotExecutable45m")
        } else if (ans == "i") {
          mins <- suppressWarnings(as.numeric(readline("debug_minutes (0-45): ")))
          note <- readline("Short note (repo URL / study_id, optional): ")
          set_col("topic_eligible", 1); set_col("modality_eligible", 1)
          set_col("code_link_present", 1); set_col("code_accessible", 1)
          set_col("code_complete", 1); set_col("data_accessible", 1)
          set_col("reproducible_45m", 1); set_col("debug_minutes", mins)
          set_col("inclusion_status", "Included")
          set_col("exclusion_reason", NA_character_)
          if (nzchar(note)) set_col("notes", note)
        }
        
        write_csv(log, LOG_FILE)
        break
      } else {
        message("Invalid key. Choose 1-7, i, d, p, r, s, or q.")
      }
    }
  }
  message("\nFinished all remaining rows!")
}

# ==============================================================================
# STEP 3: Quick progress dashboard
# ==============================================================================
screening_progress <- function() {
  log <- read_csv(LOG_FILE, show_col_types = FALSE)
  cat("\n--- SCREENING PROGRESS ---\n")
  cat(sprintf("Total rows: %d | Screened: %d | Remaining: %d\n\n",
              nrow(log),
              sum(!is.na(log$inclusion_status)),
              sum(is.na(log$inclusion_status))))
  print(log %>% count(inclusion_status, exclusion_reason, sort = TRUE))
}