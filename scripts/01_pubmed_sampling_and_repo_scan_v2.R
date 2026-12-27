# ==============================================================================
# Script: 01_pubmed_sampling_and_repo_scan.R
# Purpose: Preregistered random sampling of Bulk RNA-seq cancer survival
#          signature studies from PubMed, automated public repository detection
#          (Abstract + PMC Full-Text XML), and codebook CSV initialization.
# Master Seed: 20261221
# Version: 2
#   - Date-range splitting to stay under PubMed's 10,000-record limit
#   - PMIDs sorted before sampling; randomized list frozen after first run
#   - PMC records without <body> are not counted as full-text checked
#   - code_link_present is left for manual screening
#   - Existing output files are never overwritten
#   - Failed API requests are retried
# ==============================================================================

# 1. Load Required Packages ----------------------------------------------------
required_pkgs <- c("rentrez", "xml2", "stringr", "dplyr", "tibble", "readr", "purrr")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Please install missing packages first: ", paste(missing_pkgs, collapse = ", "))
}

library(rentrez)
library(xml2)
library(stringr)
library(dplyr)
library(tibble)
library(readr)
library(purrr)

# 2. Configuration & Preregistered Parameters ----------------------------------
MASTER_SEED <- 20261221L
MAX_SCREEN  <- 1000L          # Preregistered stopping rule cap
BATCH_SIZE  <- 50L            # Safe batch size for low-RAM & NCBI stability

# Optional: Insert your free NCBI API key for 10 req/sec (otherwise 3 req/sec)
NCBI_API_KEY <- Sys.getenv("ENTREZ_KEY", unset = "")
if (nzchar(NCBI_API_KEY)) {
  set_entrez_key(NCBI_API_KEY)
  SLEEP_SEC <- 0.12
} else {
  SLEEP_SEC <- 0.36
}

# Create reproducible directory structure
dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("data/codebook", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

# Preregistered PubMed Boolean Query (Bulk RNA-seq Cancer Survival Signatures)
PUBMED_QUERY <- paste(
  '("cancer"[tiab] OR "carcinoma"[tiab] OR "tumor"[tiab] OR "tumour"[tiab] OR "neoplasm"[tiab] OR "glioblastoma"[tiab] OR "melanoma"[tiab] OR "leukemia"[tiab] OR "sarcoma"[tiab])',
  'AND ("prognostic signature"[tiab] OR "prognostic model"[tiab] OR "survival signature"[tiab] OR "risk score"[tiab] OR "risk signature"[tiab] OR "prognostic risk"[tiab])',
  'AND ("RNA-seq"[tiab] OR "RNA sequencing"[tiab] OR "transcriptome"[tiab] OR "TCGA"[tiab] OR "miRNA"[tiab] OR "lncRNA"[tiab] OR "mRNA"[tiab])',
  'AND ("C-index"[tiab] OR "concordance index"[tiab] OR "time-dependent ROC"[tiab] OR "Cox regression"[tiab] OR "LASSO"[tiab] OR "machine learning"[tiab])',
  'NOT ("Retracted Publication"[pt] OR "Retraction of Publication"[pt] OR "Review"[pt] OR "Meta-Analysis"[pt] OR "Systematic Review"[pt])'
)

DATE_FROM <- as.Date("2020-01-01")
DATE_TO   <- as.Date("2026-12-20")

add_date_filter <- function(from, to) {
  sprintf('%s AND ("%s"[dp] : "%s"[dp])',
          PUBMED_QUERY, format(from, "%Y/%m/%d"), format(to, "%Y/%m/%d"))
}

# Regex for Public Code/Data Repositories (case-insensitive)
REPO_URL_REGEX <- "(?i)(?:https?://)?(?:www\\.)?(?:github\\.com|gitlab\\.com|zenodo\\.org|osf\\.io|bitbucket\\.org|codeocean\\.com|figshare\\.com|sourceforge\\.net|gitee\\.com)/[A-Za-z0-9_\\-\\.\\~/]+"

# Regex for Explicit Code Availability Mentions (even if URL is omitted/broken)
CODE_MENTION_REGEX <- "(?i)(code availability|scripts? (?:are|is) available|github\\.com|gitlab\\.com|zenodo|osf\\.io|bitbucket|codeocean|gitee\\.com)"

# Helper: Extract and clean unique repository URLs from text
extract_repo_urls <- function(text_vec) {
  if (is.na(text_vec) || !nzchar(text_vec)) return(NA_character_)
  matches <- str_extract_all(text_vec, REPO_URL_REGEX)[[1]]
  if (length(matches) == 0) return(NA_character_)
  # Clean trailing punctuation often caught in sentences/XML
  matches <- str_replace(matches, "[\\.,;:!\\)\\]\\}]+$", "")
  matches <- unique(matches)
  paste(matches, collapse = "; ")
}

# Helper: Safe first 5 words of title
short_title <- function(x) {
  if (is.na(x) || !nzchar(x)) return(NA_character_)
  clean_x <- str_squish(x)
  n_words <- str_count(clean_x, "\\S+")
  word(clean_x, 1, min(5L, n_words))
}

# Helper: retry an API call before giving up (returns NULL on final failure)
with_retry <- function(fun, tries = 3L) {
  for (k in seq_len(tries)) {
    Sys.sleep(SLEEP_SEC * k)
    out <- tryCatch(fun(), error = function(e) {
      message("  Attempt ", k, " failed: ", conditionMessage(e))
      NULL
    })
    if (!is.null(out)) return(out)
  }
  NULL
}

# Helper: never overwrite an existing file (protects manual screening work)
write_if_absent <- function(df, path) {
  if (file.exists(path)) {
    message("  Kept existing file (not overwritten): ", path)
  } else {
    write_csv(df, path)
  }
}

# 3. Search PubMed & Retrieve Complete Universe of PMIDs -----------------------
# Splits the date range in half until each slice is below the 10,000 limit
fetch_pmids <- function(from, to) {
  res <- with_retry(function() {
    entrez_search(db = "pubmed", term = add_date_filter(from, to), retmax = 9999)
  })
  if (is.null(res)) stop("PubMed search failed for ", from, " to ", to)

  if (res$count > 9999) {
    if (from >= to) stop("More than 9999 hits on a single day: ", from)
    mid <- from + as.integer(to - from) %/% 2L
    return(c(fetch_pmids(from, mid), fetch_pmids(mid + 1, to)))
  }
  if (length(res$ids) != res$count) stop("Incomplete ID list for ", from, " to ", to)
  as.character(res$ids)
}

UNIVERSE_FILE <- "data/raw/all_pmids_randomized.csv"

if (file.exists(UNIVERSE_FILE)) {
  # 4a. Reuse the frozen list so the sample never changes between runs
  message("[1-2/5] Reusing frozen randomized list: ", UNIVERSE_FILE)
  universe_df <- read_csv(UNIVERSE_FILE, col_types = cols(random_rank = col_integer(),
                                                          pmid = col_character()))
  randomized_pmids <- universe_df$pmid[order(universe_df$random_rank)]
} else {
  message("[1/5] Querying PubMed...")
  all_pmids <- unique(fetch_pmids(DATE_FROM, DATE_TO))
  if (length(all_pmids) == 0) stop("No PubMed records returned. Check query syntax.")

  # Sort so that the sample does not depend on the order PubMed returns IDs
  all_pmids <- as.character(sort(as.integer(all_pmids)))
  message("Retrieved ", length(all_pmids), " unique PMIDs.")

  # 4b. Randomize PMIDs with Locked Master Seed --------------------------------
  message("[2/5] Randomizing PMIDs with MASTER_SEED = ", MASTER_SEED, "...")
  set.seed(MASTER_SEED, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  randomized_pmids <- sample(all_pmids, size = length(all_pmids), replace = FALSE)

  universe_df <- tibble(random_rank = seq_along(randomized_pmids), pmid = randomized_pmids)
  write_csv(universe_df, UNIVERSE_FILE)
}
total_hits <- length(randomized_pmids)

# Select top MAX_SCREEN records per stopping rule
target_pmids <- head(randomized_pmids, min(MAX_SCREEN, length(randomized_pmids)))
message("Selected top ", length(target_pmids), " randomized PMIDs for metadata & repo scan.")

# 5. Fetch PubMed Metadata & Abstracts in Batches ------------------------------
message("[3/5] Fetching PubMed XML metadata in batches of ", BATCH_SIZE, "...")

parse_pubmed_batch <- function(pmid_chunk) {
  doc <- with_retry(function() {
    read_xml(entrez_fetch(db = "pubmed", id = pmid_chunk, rettype = "xml", parsed = FALSE))
  })
  if (is.null(doc)) stop("PubMed batch failed after retries. Run the script again.")

  articles <- xml_find_all(doc, ".//PubmedArticle")
  map_dfr(articles, function(art) {
    pmid <- xml_text(xml_find_first(art, ".//MedlineCitation/PMID"))
    pmcid <- xml_text(xml_find_first(art, ".//PubmedData/ArticleIdList/ArticleId[@IdType='pmc']"))
    doi <- xml_text(xml_find_first(art, ".//PubmedData/ArticleIdList/ArticleId[@IdType='doi']"))

    yr <- xml_text(xml_find_first(art, ".//Journal/JournalIssue/PubDate/Year"))
    if (is.na(yr) || !nzchar(yr)) {
      med_date <- xml_text(xml_find_first(art, ".//Journal/JournalIssue/PubDate/MedlineDate"))
      yr <- str_extract(med_date, "\\d{4}")
    }

    journal <- xml_text(xml_find_first(art, ".//Journal/ISOAbbreviation"))
    if (is.na(journal) || !nzchar(journal)) {
      journal <- xml_text(xml_find_first(art, ".//Journal/Title"))
    }

    title <- xml_text(xml_find_first(art, ".//ArticleTitle"))
    abs_nodes <- xml_find_all(art, ".//Abstract/AbstractText")
    abstract <- if (length(abs_nodes) > 0) paste(xml_text(abs_nodes), collapse = " ") else NA_character_

    tibble(
      pmid        = pmid,
      pmcid       = ifelse(nzchar(pmcid), pmcid, NA_character_),
      doi         = ifelse(nzchar(doi), doi, NA_character_),
      pub_year    = suppressWarnings(as.integer(yr)),
      journal     = journal,
      title       = str_squish(title),
      title_short = short_title(title),
      abstract    = str_squish(abstract)
    )
  })
}

pmid_batches <- split(target_pmids, ceiling(seq_along(target_pmids) / BATCH_SIZE))
meta_df <- map_dfr(seq_along(pmid_batches), function(i) {
  message(sprintf("  PubMed batch %d / %d", i, length(pmid_batches)))
  parse_pubmed_batch(pmid_batches[[i]])
})

# Preserve exact randomized order
meta_df <- tibble(random_rank = seq_along(target_pmids), pmid = target_pmids) %>%
  left_join(meta_df, by = "pmid")

n_missing <- sum(is.na(meta_df$title))
if (n_missing > 0) warning(n_missing, " sampled PMIDs have no metadata; check them manually.")

# 6. Automated Public Repository Differentiation (Abstract + PMC Full Text) ----
message("[4/5] Scanning Abstracts and PMC Full-Text XMLs for public repositories...")

# Step 6a: Scan Abstracts
meta_df <- meta_df %>%
  mutate(
    repo_urls_abstract    = map_chr(abstract, extract_repo_urls),
    code_mention_abstract = as.integer(str_detect(coalesce(abstract, ""), CODE_MENTION_REGEX))
  )

# Step 6b: Scan PMC Full-Text XMLs (low-RAM: process 1 article at a time & discard XML)
scan_pmc_fulltext <- function(pmcid_val) {
  if (is.na(pmcid_val) || !nzchar(pmcid_val)) {
    return(tibble(repo_urls_pmc = NA_character_, code_mention_pmc = NA_integer_, pmc_checked = 0L))
  }
  pmc_id <- str_remove(pmcid_val, "^PMC")
  pmc_xml_txt <- with_retry(function() {
    entrez_fetch(db = "pmc", id = pmc_id, rettype = "xml", parsed = FALSE)
  })
  if (is.null(pmc_xml_txt) || !nzchar(pmc_xml_txt)) {
    return(tibble(repo_urls_pmc = NA_character_, code_mention_pmc = NA_integer_, pmc_checked = 0L))
  }

  # Some publishers return front matter only: that is NOT a full-text check
  has_body <- tryCatch(
    length(xml_find_all(read_xml(pmc_xml_txt), ".//body")) > 0,
    error = function(e) FALSE
  )

  urls_found <- extract_repo_urls(pmc_xml_txt)
  mention_found <- as.integer(str_detect(pmc_xml_txt, CODE_MENTION_REGEX))
  rm(pmc_xml_txt) # Immediately free memory

  tibble(
    repo_urls_pmc    = urls_found,
    code_mention_pmc = mention_found,
    pmc_checked      = as.integer(has_body)
  )
}

pmc_results <- map_dfr(seq_len(nrow(meta_df)), function(i) {
  if (i %% 50 == 0) message(sprintf("  PMC full-text check: %d / %d", i, nrow(meta_df)))
  scan_pmc_fulltext(meta_df$pmcid[i])
})

meta_enriched <- bind_cols(meta_df, pmc_results) %>%
  mutate(
    # Merge unique URLs found in Abstract and/or PMC Full Text
    auto_repo_urls = map2_chr(repo_urls_abstract, repo_urls_pmc, function(a, b) {
      vals <- na.omit(c(a, b))
      if (length(vals) == 0) return(NA_character_)
      unique_urls <- unique(unlist(str_split(vals, ";\\s*")))
      paste(unique_urls, collapse = "; ")
    }),
    auto_repo_detected = as.integer(!is.na(auto_repo_urls)),
    auto_repo_source = case_when(
      !is.na(repo_urls_abstract) & !is.na(repo_urls_pmc) ~ "Both_Abstract_PMC",
      !is.na(repo_urls_abstract)                         ~ "Abstract_Only",
      !is.na(repo_urls_pmc)                              ~ "PMC_FullText_Only",
      pmc_checked == 1L                                  ~ "None_Found_In_PMC",
      TRUE                                               ~ "Unknown_No_PMC_Access"
    ),
    auto_code_mention = as.integer(coalesce(code_mention_abstract, 0L) == 1L | coalesce(code_mention_pmc, 0L) == 1L),
    needs_manual_fulltext_check = as.integer(auto_repo_detected == 0L & pmc_checked == 0L)
  )

# Save full raw metadata with abstracts for audit trail
write_if_absent(meta_enriched, "data/raw/pubmed_sample_enriched_1000.csv")

# 7. Generate Pre-Populated screening_log.csv & Empty Codebook Templates -------
message("[5/5] Writing OSF codebook CSV files...")

screening_log <- meta_enriched %>%
  transmute(
    pmid                        = pmid,
    random_rank                 = random_rank,
    pub_year                    = pub_year,
    journal                     = journal,
    doi                         = doi,
    pmcid                       = pmcid,
    title_short                 = title_short,
    # Automated repository differentiation helper columns (for rapid screening)
    auto_repo_detected          = auto_repo_detected,
    auto_repo_source            = auto_repo_source,
    auto_repo_urls              = auto_repo_urls,
    auto_code_mention           = auto_code_mention,
    needs_manual_fulltext_check = needs_manual_fulltext_check,
    # Preregistered manual screening columns (to be filled in exact random_rank order)
    topic_eligible              = NA_integer_,
    modality_eligible           = NA_integer_,
    code_link_present           = NA_integer_,
    code_accessible             = NA_integer_,
    code_complete               = NA_integer_,
    data_accessible             = NA_integer_,
    script_language             = NA_character_,
    reproducible_45m            = NA_integer_,
    debug_minutes               = NA_real_,
    inclusion_status            = NA_character_,
    exclusion_reason            = NA_character_
  )

write_if_absent(screening_log, "data/codebook/screening_log.csv")

# Empty template 2: study_metadata.csv
write_if_absent(tibble(
  study_id = character(), pmid = character(), repo_url_archived = character(),
  cancer_type = character(), rna_biotype = character(), primary_cohort = character(),
  matrix_scale = character(), endpoint = character(), n_train_total = integer(),
  n_events_total = integer(), censoring_rate = double(), n_candidate_features = integer(),
  n_final_signature = integer(), epv_candidate = double(), epv_final = double(),
  has_external_val = integer(), external_cohort_ids = character(), validation_design = character()
), "data/codebook/study_metadata.csv")

# Empty template 3: complexity_blind.csv
write_if_absent(tibble(
  study_id = character(), blind_timestamp = character(), complexity_tier = character(),
  n_algorithms_screened = integer(), uses_101ml_template = integer(),
  n_fs_stages = integer(), uses_hyperparam_tuning = integer(),
  pipeline_complexity_index = double()
), "data/codebook/complexity_blind.csv")

# Empty template 4: audit_leakage_probast.csv
write_if_absent(tibble(
  study_id = character(), leak_dea_presplit = integer(), leak_fs_univar_presplit = integer(),
  leak_norm_batch_presplit = integer(), leak_impute_presplit = integer(),
  leak_model_select_test = integer(), leak_cutoff_test = integer(),
  leak_duplicate_patients = integer(), err_seed_cherrypick = character(),
  err_hardcoded_mismatch = integer(), leakage_count = integer(),
  leakage_severity = character(), probast_d4_rob = character(),
  probast_overall_rob = character(), tripod_calibration_reported = integer(),
  text_code_mismatch = integer(), audit_notes_line_ref = character()
), "data/codebook/audit_leakage_probast.csv")

# Empty template 5: benchmark_results.csv
write_if_absent(tibble(
  study_id = character(), eval_scope = character(), experiment_arm = character(),
  uno_c_mean = double(), uno_c_sd = double(), uno_c_se_boot = double(),
  harrell_c_mean = double(), harrell_c_se_boot = double(), ibs_mean = double(),
  dist_from_chance_uno = double(), delta_reported_vs_clean = double(),
  delta_asis_vs_clean = double(), yscram_inflation = double()
), "data/codebook/benchmark_results.csv")

# Empty template 6: deviations_log.csv
write_if_absent(tibble(
  date = character(), study_id = character(), protocol_section = character(),
  deviation_description = character(), justification = character()
), "data/codebook/deviations_log.csv")

# 8. Save Reproducibility Run Log ----------------------------------------------
summary_lines <- c(
  paste("Run Timestamp (UTC):", format(Sys.time(), tz = "UTC", usetz = TRUE)),
  paste("Master Seed:", MASTER_SEED),
  paste("Total Unique PMIDs:", total_hits),
  paste("Sampled for Screening:", nrow(screening_log)),
  paste("PMC Full-Texts Checked:", sum(meta_enriched$pmc_checked == 1L, na.rm = TRUE)),
  paste("Auto-Detected Public Repo URLs:", sum(screening_log$auto_repo_detected == 1L, na.rm = TRUE)),
  paste("Code Keyword Mentions (incl. no URL):", sum(screening_log$auto_code_mention == 1L, na.rm = TRUE)),
  paste("Requires Manual Full-Text Check (No PMC):", sum(screening_log$needs_manual_fulltext_check == 1L, na.rm = TRUE)),
  "",
  "PubMed Query:",
  add_date_filter(DATE_FROM, DATE_TO),
  "",
  "R Session Info:",
  capture.output(sessionInfo())
)
log_file <- sprintf("logs/01_sampling_run_%s.txt", format(Sys.time(), "%Y%m%d_%H%M%S"))
writeLines(summary_lines, log_file)

message("Done! Summary:")
message("  - Auto-detected public repo URLs: ", sum(screening_log$auto_repo_detected == 1L, na.rm = TRUE))
message("  - PMC full-texts scanned: ", sum(meta_enriched$pmc_checked == 1L, na.rm = TRUE))
message("  - Files saved in data/codebook/ and ", log_file)
