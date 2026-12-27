# ==============================================================================
# 01c_pmc_fast_repo_scanner.R
# Option 1 Workflow: PMC Full-Text Sampling Frame + Fast Candidate Extractor
# Uses ONLY pre-installed packages (rentrez, xml2, dplyr, readr, stringr, tibble)
# ==============================================================================

suppressPackageStartupMessages({
  library(rentrez)
  library(xml2)
  library(stringr)
  library(dplyr)
  library(tibble)
  library(readr)
})

# --- Base directory (defaults to repo root; override via PROJECT_ROOT env var) ---
BASE_DIR      <- Sys.getenv("PROJECT_ROOT", unset = ".")
RAW_DIR       <- file.path(BASE_DIR, "data", "raw")
CODEBOOK_DIR  <- file.path(BASE_DIR, "data", "codebook")

UNIVERSE_FILE <- file.path(RAW_DIR, "all_pmids_randomized.csv")
PHASE1_FILE   <- file.path(RAW_DIR, "pubmed_sample_enriched_1000.csv")
LOG_FILE      <- file.path(CODEBOOK_DIR, "screening_log.csv")
OUT_DIR       <- CODEBOOK_DIR

# Optional: set your NCBI API key if you have one for 3x faster Phase 2 scanning
# Sys.setenv(ENTREZ_KEY = "YOUR_KEY_HERE")

# Sanity check: ensure required inputs exist before running any function
if (!file.exists(UNIVERSE_FILE)) warning("UNIVERSE_FILE not found: ", UNIVERSE_FILE)
if (!file.exists(PHASE1_FILE))   warning("PHASE1_FILE not found:   ", PHASE1_FILE)
if (!file.exists(LOG_FILE))      warning("LOG_FILE not found:      ", LOG_FILE)

REPO_REGEX <- regex(
  "https?://(?:www\\.)?(?:github\\.com|gitlab\\.com|zenodo\\.org|osf\\.io|bitbucket\\.org|codeocean\\.com|figshare\\.com|sourceforge\\.net|gitee\\.com)/[^\\s\\)\\]\\}<>\"',;]+",
  ignore_case = TRUE
)

THIRD_PARTY_PKG_REGEX <- regex(
  "satijalab/seurat|BioinformaticsFMRP/TCGAbiolinks|YuLab-SMU/clusterProfiler|IOBR/IOBR|l-magnificence/Mime|cole-trapnell-lab|broadinstitute|bioconductor|cBioPortal|tidyverse|rstudio|scverse",
  ignore_case = TRUE
)

NON_BULK_HINT_REGEX <- regex(
  "microarray|single[- ]cell|scrna|snrna|methylation|radiomics|proteomic|metabolomic|whole[- ]slide|wsi|multi[- ]omics",
  ignore_case = TRUE
)

with_retry <- function(expr, tries = 3, wait = 2) {
  env <- parent.frame()  # evaluate in the caller, where ids / batch_pmc live
  for (k in seq_len(tries)) {
    res <- tryCatch(eval(expr, env), error = function(e) e)
    if (!inherits(res, "error")) return(res)
    if (k < tries) Sys.sleep(wait * k)
  }
  stop(res)
}

# 1 = every detected URL is a known third-party package; checked URL by URL
is_third_party_only <- function(x) {
  vapply(x, function(u) {
    if (is.na(u)) return(0L)
    parts <- str_split(u, "\\||;|\\s+")[[1]]
    parts <- parts[nzchar(parts)]
    as.integer(length(parts) > 0 && all(str_detect(parts, THIRD_PARTY_PKG_REGEX)))
  }, integer(1), USE.NAMES = FALSE)
}

# ==============================================================================
# 1) INSTANT PHASE 1 EXTRACTOR (Reuses pubmed_sample_enriched_1000.csv)
# ==============================================================================
extract_phase1_pmc_candidates <- function(seed = 20261221) {
  raw <- read_csv(PHASE1_FILE, show_col_types = FALSE)
  
  n_total   <- nrow(raw)
  n_pmc     <- sum(raw$pmc_checked == 1, na.rm = TRUE)
  n_non_pmc <- n_total - n_pmc
  
  pmc_df <- raw %>% filter(pmc_checked == 1)
  
  # Candidates: verified PMC full-text with repo URL detected
  candidates <- pmc_df %>%
    filter(auto_repo_detected == 1) %>%
    mutate(
      likely_3rd_party_only = is_third_party_only(auto_repo_urls),
      modality_hint = vapply(
        paste(coalesce(title, ""), coalesce(abstract, "")),
        function(x) paste(unique(unlist(str_extract_all(x, NON_BULK_HINT_REGEX))), collapse = "; "),
        character(1)
      )
    ) %>%
    arrange(random_rank) %>%
    select(any_of(c(
      "random_rank", "pmid", "pmcid", "pub_year", "journal", "doi",
      "title", "auto_repo_urls", "likely_3rd_party_only", "modality_hint"
    )))
  
  cand_path <- file.path(OUT_DIR, "pmc_candidates_1_1000.csv")
  write_csv(candidates, cand_path)
  
  # Export 30-paper random QA sample from PMC scan-negative papers (for FNR check)
  qa_path <- file.path(OUT_DIR, "qa_nocode_pmc_sample30.csv")
  if (!file.exists(qa_path)) {
    neg_pmc <- pmc_df %>%
      filter(auto_repo_detected == 0 & auto_code_mention == 0)
    set.seed(seed)
    qa_df <- neg_pmc %>%
      slice_sample(n = min(30, nrow(neg_pmc))) %>%
      arrange(random_rank) %>%
      select(any_of(c("random_rank", "pmid", "pmcid", "doi", "title"))) %>%
      mutate(qa_manual_code_found = NA_integer_, qa_notes = NA_character_)
    write_csv(qa_df, qa_path)
  }
  
  # Summary report
  cat("\n================ PHASE 1 PMC FRAME SUMMARY ================\n")
  cat(sprintf("Total Phase 1 PubMed records       : %d\n", n_total))
  cat(sprintf("Verified PMC full-text XML         : %d (%.1f%%)\n", n_pmc, 100 * n_pmc / n_total))
  cat(sprintf("Excluded (No PMC full-text XML)    : %d (%.1f%%)\n", n_non_pmc, 100 * n_non_pmc / n_total))
  cat(sprintf("PMC records with Repo URL detected : %d (%.2f%% of PMC)\n",
              nrow(candidates), 100 * nrow(candidates) / n_pmc))
  cat(sprintf("  - Likely 3rd-party pkg links only: %d\n", sum(candidates$likely_3rd_party_only == 1)))
  cat(sprintf("  - Priority author-repo candidates: %d\n", sum(candidates$likely_3rd_party_only == 0)))
  cat("Saved candidates to :", cand_path, "\n")
  cat("Saved 30-paper QA to:", qa_path, "\n")
  cat("===========================================================\n")
  
  invisible(candidates)
}

# ==============================================================================
# 2) PHASE 2 BLOCK SCANNER (Run ONLY if Phase 1 yields < 20 executable repos)
#    Scans exact 500-record blocks from frozen all_pmids_randomized.csv
# ==============================================================================
scan_pmc_block <- function(rank_start = 1001, rank_end = 1500, batch_size = 20) {
  uni <- read_csv(UNIVERSE_FILE, show_col_types = FALSE) %>%
    filter(random_rank >= rank_start, random_rank <= rank_end) %>%
    arrange(random_rank)
  
  message(sprintf("Scanning ranks %d-%d (%d PMIDs) via NCBI PMC...",
                  rank_start, rank_end, nrow(uni)))
  
  # Step A: Map PMID -> PMCID in batches of 100
  pmid_to_pmc <- list()
  link_batches <- split(as.character(uni$pmid), ceiling(seq_len(nrow(uni)) / 100))
  
  for (b in seq_along(link_batches)) {
    ids <- link_batches[[b]]
    el <- with_retry(quote(
      entrez_link(dbfrom = "pubmed", db = "pmc", id = ids, by_id = TRUE)
    ))
    if (inherits(el, "elink")) el <- list(el)
    for (j in seq_along(ids)) {
      pmcs <- el[[j]]$links$pubmed_pmc
      if (!is.null(pmcs) && length(pmcs) > 0) {
        pmid_to_pmc[[ids[j]]] <- paste0("PMC", pmcs[1])
      }
    }
    Sys.sleep(0.35)
  }
  
  uni <- uni %>%
    mutate(pmcid = unname(vapply(
      as.character(pmid),
      function(x) if (!is.null(pmid_to_pmc[[x]])) pmid_to_pmc[[x]] else NA_character_,
      character(1)
    )))
  
  pmc_sub <- uni %>% filter(!is.na(pmcid))
  message(sprintf("Found %d/%d records with PMCID. Fetching XML in batches of %d...",
                  nrow(pmc_sub), nrow(uni), batch_size))
  
  # Step B: Fetch PMC XML in small memory-safe batches & scan <body>
  results <- list()
  xml_batches <- split(seq_len(nrow(pmc_sub)), ceiling(seq_len(nrow(pmc_sub)) / batch_size))
  
  for (b in seq_along(xml_batches)) {
    idx <- xml_batches[[b]]
    batch_pmc <- str_remove(pmc_sub$pmcid[idx], "^PMC")
    
    xml_txt <- with_retry(quote(
      entrez_fetch(db = "pmc", id = batch_pmc, rettype = "xml")
    ))
    
    doc <- tryCatch(read_xml(xml_txt), error = function(e) NULL)
    if (!is.null(doc)) {
      articles <- xml_find_all(doc, ".//article")
      for (art in articles) {
        art_pmid  <- xml_text(xml_find_first(art, ".//article-id[@pub-id-type='pmid']"))
        art_pmcid <- xml_text(xml_find_first(art, ".//article-id[@pub-id-type='pmc' or @pub-id-type='pmcid']"))
        art_doi   <- xml_text(xml_find_first(art, ".//article-id[@pub-id-type='doi']"))
        art_title <- str_squish(xml_text(xml_find_first(art, ".//article-title")))
        has_body  <- !is.na(xml_find_first(art, ".//body"))
        
        urls <- character(0)
        if (has_body) {
          full_txt <- paste(xml_text(xml_find_all(art, ".//text()")), collapse = " ")
          hrefs <- xml_attr(xml_find_all(art, ".//*[@xlink:href]"), "href")
          combined <- paste(full_txt, paste(hrefs, collapse = " "), collapse = " ")
          urls <- unique(unlist(str_extract_all(combined, REPO_REGEX)))
          urls <- str_remove(urls, "[\\.,;:]+$")
        }
        
        results[[length(results) + 1]] <- tibble(
          pmid               = suppressWarnings(as.numeric(art_pmid)),
          pmcid              = ifelse(is.na(art_pmcid), NA_character_, paste0("PMC", str_remove(art_pmcid, "^PMC"))),
          doi                = art_doi,
          title              = art_title,
          pmc_checked        = as.integer(has_body),
          auto_repo_detected = as.integer(length(urls) > 0),
          auto_repo_urls     = paste(urls, collapse = " | ")
        )
      }
    }
    
    rm(xml_txt, doc)
    if (b %% 5 == 0) {
      gc(FALSE)
      message(sprintf("  Processed batch %d / %d", b, length(xml_batches)))
    }
    Sys.sleep(0.4)
  }
  
  res_df <- bind_rows(results) %>%
    distinct(pmid, .keep_all = TRUE) %>%
    right_join(uni %>% select(random_rank, pmid), by = "pmid") %>%
    mutate(
      pmc_checked        = coalesce(pmc_checked, 0L),
      auto_repo_detected = coalesce(auto_repo_detected, 0L)
    ) %>%
    arrange(random_rank)
  
  full_out <- file.path(RAW_DIR, sprintf("pmc_block_%d_%d.csv", rank_start, rank_end))
  cand_out <- file.path(OUT_DIR,  sprintf("pmc_candidates_%d_%d.csv", rank_start, rank_end))
  
  write_csv(res_df, full_out)
  
  cands <- res_df %>%
    filter(pmc_checked == 1, auto_repo_detected == 1) %>%
    mutate(
      likely_3rd_party_only = is_third_party_only(auto_repo_urls)
    )
  
  write_csv(cands, cand_out)
  
  cat(sprintf("\nBlock %d-%d complete: %d PMC verified | %d repo candidates saved to %s\n",
              rank_start, rank_end, sum(res_df$pmc_checked == 1), nrow(cands), cand_out))
  invisible(cands)
}

# ==============================================================================
# 3) FAST INTERACTIVE REVIEWER (ONLY for the ~40-60 candidate rows!)
# ==============================================================================
review_candidates <- function(cand_csv = file.path(CODEBOOK_DIR, "pmc_candidates_1_1000.csv")) {
  if (!interactive()) stop("review_candidates() needs an interactive R session.")
  cands <- read_csv(cand_csv, show_col_types = FALSE) %>%
    arrange(random_rank)
  
  if (!"manual_status" %in% names(cands)) {
    cands$manual_status <- NA_character_
    cands$exclusion_reason <- NA_character_
    cands$debug_minutes <- NA_real_
    cands$verified_repo_url <- NA_character_
  }
  
  todo <- which(is.na(cands$manual_status))
  if (length(todo) == 0) {
    message("All candidates in this file are already reviewed!")
    return(invisible(cands))
  }
  
  message(sprintf("Candidates remaining to review: %d", length(todo)))
  
  for (k in seq_along(todo)) {
    i <- todo[k]
    cat("\n====================================================================\n")
    cat(sprintf("[%d/%d] Rank: %d | PMID: %s | PMCID: %s\n",
                k, length(todo), cands$random_rank[i], cands$pmid[i], cands$pmcid[i]))
    cat("TITLE: ", str_wrap(cands$title[i], width = 76), "\n", sep = "")
    cat("URLS : ", cands$auto_repo_urls[i], "\n", sep = "")
    if ("likely_3rd_party_only" %in% names(cands) && cands$likely_3rd_party_only[i] == 1) {
      cat(">>> HINT: Looks like 3rd-party package link only (verify quickly)\n")
    }
    if ("modality_hint" %in% names(cands) && !is.na(cands$modality_hint[i]) && nzchar(cands$modality_hint[i])) {
      cat(">>> MODALITY HINT: ", cands$modality_hint[i], "\n", sep = "")
    }
    cat("--------------------------------------------------------------------\n")
    cat("[r] Open Repo  [d] Open DOI  [p] Open PMC\n")
    cat("[1] E1_OffTopic  [2] E2_WrongModality  [3] E3_NoCode(3rdParty)\n")
    cat("[4] E4_DeadLink  [5] E5_Incomplete     [6] E6_NoData  [7] E7_Fail45m\n")
    cat("[i] INCLUDED     [s] Skip              [q] Quit\n")
    
    repeat {
      ans <- tolower(trimws(readline("Action > ")))
      if (ans == "r") {
        u <- trimws(str_split(cands$auto_repo_urls[i], "\\||;|\\s+")[[1]][1])
        browseURL(u); next
      }
      if (ans == "d" && !is.na(cands$doi[i])) {
        browseURL(paste0("https://doi.org/", cands$doi[i])); next
      }
      if (ans == "p" && !is.na(cands$pmcid[i])) {
        browseURL(paste0("https://pmc.ncbi.nlm.nih.gov/articles/", cands$pmcid[i], "/")); next
      }
      if (ans == "s") break
      if (ans == "q") { write_csv(cands, cand_csv); return(invisible(cands)) }
      
      code_map <- c(
        "1" = "E1_OffTopic", "2" = "E2_WrongModality", "3" = "E3_NoCode",
        "4" = "E4_DeadLink", "5" = "E5_IncompleteOrHardcoded",
        "6" = "E6_NoData",   "7" = "E7_NotExecutable45m"
      )
      
      if (ans %in% names(code_map)) {
        cands$manual_status[i] <- "Excluded"
        cands$exclusion_reason[i] <- unname(code_map[ans])
        if (ans == "7") cands$debug_minutes[i] <- suppressWarnings(as.numeric(readline("debug_minutes: ")))
        write_csv(cands, cand_csv)
        break
      } else if (ans == "i") {
        cands$manual_status[i] <- "Included"
        cands$exclusion_reason[i] <- NA_character_
        cands$debug_minutes[i] <- suppressWarnings(as.numeric(readline("debug_minutes (0-45): ")))
        cands$verified_repo_url[i] <- trimws(readline("Verified repo URL: "))
        write_csv(cands, cand_csv)
        break
      }
    }
  }
  invisible(cands)
}