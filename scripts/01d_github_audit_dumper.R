# ==============================================================================
# 01d_github_audit_dumper.R
# Extracts Abstract + GitHub Folders/Files + README for ALL GitHub candidates
# Packages used: readr, dplyr, stringr, tibble, rentrez, xml2, httr, jsonlite
# ==============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(tibble)
  library(rentrez)
  library(xml2)
  library(httr)
  library(jsonlite)
})

# --- Paths --------------------------------------------------------------------

CAND_FILES <- c(
  "data/codebook/pmc_candidates_1_1000.csv",
  "data/codebook/pmc_candidates_1001_1500.csv",
  "data/codebook/pmc_candidates_1501_2000.csv"
)
PHASE1_RAW <- "data/raw/pubmed_sample_enriched_1000.csv"
OUT_MD <- "data/codebook/github_audit_report.md"
OUT_CSV <- "data/codebook/github_audit_summary.csv"

# Optional: Set a free GitHub token to raise API limit from 60/hr to 5000/hr:
# Sys.setenv(GITHUB_PAT = "ghp_your_token_here")

# --- 0) Helpers ---------------------------------------------------------------

gh_headers <- function(raw_accept = FALSE) {
  tok <- Sys.getenv("GITHUB_PAT", unset = "")
  hdrs <- c("User-Agent" = "R-meta-research-github-audit")

  if (raw_accept) {
    hdrs <- c(hdrs, "Accept" = "application/vnd.github.raw")
  }
  if (nzchar(tok)) {
    hdrs <- c(hdrs, "Authorization" = paste("Bearer", tok))
  }

  add_headers(.headers = hdrs)
}

# --- 1) Load candidate files & extract GitHub owner/repo pairs ----------------

load_github_candidates <- function(files = CAND_FILES) {
  existing <- files[file.exists(files)]
  if (length(existing) == 0) {
    stop("No pmc_candidates_*.csv files found in data/codebook/")
  }

  all_cands <- bind_rows(lapply(existing, function(f) {
    df <- read_csv(f, show_col_types = FALSE)
    df$pmid <- as.character(df$pmid)
    df$random_rank <- as.integer(df$random_rank)
    df$source_file <- basename(f)
    df
  })) %>%
    arrange(random_rank)

  # Extract every github.com URL per row
  gh_regex <- regex(
    "https?://(?:www\\.)?github\\.com/[^\\s\\|\\)\\]\\}<>\"',;]+",
    ignore_case = TRUE
  )

  rows <- list()
  for (i in seq_len(nrow(all_cands))) {
    urls <- unique(unlist(
      str_extract_all(coalesce(all_cands$auto_repo_urls[i], ""), gh_regex)
    ))
    urls <- str_remove(urls, "[\\.,;:]+$")
    if (length(urls) == 0) next

    for (u in urls) {
      m <- str_match(
        u,
        regex(
          "github\\.com/([A-Za-z0-9_.-]+)/([A-Za-z0-9_.-]+)",
          ignore_case = TRUE
        )
      )
      owner <- m[2]
      repo <- if (!is.na(m[3])) str_remove(m[3], "\\.git$") else NA_character_

      # Value of a column in row i, or NA if the column does not exist
      get_col <- function(col) {
        if (col %in% names(all_cands)) {
          as.character(all_cands[[col]][i])
        } else {
          NA_character_
        }
      }

      rows[[length(rows) + 1]] <- tibble(
        random_rank      = all_cands$random_rank[i],
        pmid             = all_cands$pmid[i],
        pmcid            = get_col("pmcid"),
        doi              = get_col("doi"),
        title            = get_col("title"),
        manual_status    = get_col("manual_status"),
        exclusion_reason = get_col("exclusion_reason"),
        github_url       = u,
        gh_owner         = owner,
        gh_repo          = repo
      )
    }
  }

  bind_rows(rows) %>%
    distinct(pmid, gh_owner, gh_repo, .keep_all = TRUE) %>%
    arrange(random_rank)
}

# --- 2) Attach abstracts (local Phase 1 + PubMed API for missing ones) --------

attach_abstracts <- function(df) {
  df$abstract <- NA_character_

  if (file.exists(PHASE1_RAW)) {
    p1 <- read_csv(PHASE1_RAW, show_col_types = FALSE) %>%
      mutate(pmid = as.character(pmid)) %>%
      select(any_of(c("pmid", "abstract"))) %>%
      distinct(pmid, .keep_all = TRUE)

    if ("abstract" %in% names(p1)) {
      df <- df %>%
        select(-abstract) %>%
        left_join(p1, by = "pmid")
    }
  }

  missing_pmids <- unique(df$pmid[is.na(df$abstract) | !nzchar(df$abstract)])

  if (length(missing_pmids) > 0) {
    message(sprintf(
      "Fetching %d missing abstracts from PubMed...",
      length(missing_pmids)
    ))

    abs_map <- list()
    batches <- split(missing_pmids, ceiling(seq_along(missing_pmids) / 50))

    for (b in batches) {
      xml_txt <- tryCatch(
        entrez_fetch(db = "pubmed", id = b, rettype = "xml"),
        error = function(e) NULL
      )

      if (!is.null(xml_txt)) {
        doc <- tryCatch(read_xml(xml_txt), error = function(e) NULL)

        if (!is.null(doc)) {
          arts <- xml_find_all(doc, ".//PubmedArticle")

          for (art in arts) {
            pid <- xml_text(xml_find_first(art, ".//MedlineCitation/PMID"))
            ab_nodes <- xml_find_all(art, ".//Abstract/AbstractText")
            if (length(ab_nodes) > 0) {
              abs_map[[pid]] <- paste(xml_text(ab_nodes), collapse = " ")
            }
          }
        }
      }
      Sys.sleep(0.35)
    }

    for (i in seq_len(nrow(df))) {
      is_missing <- is.na(df$abstract[i]) || !nzchar(df$abstract[i])
      if (is_missing && !is.null(abs_map[[df$pmid[i]]])) {
        df$abstract[i] <- str_squish(abs_map[[df$pmid[i]]])
      }
    }
  }

  df
}

# --- 3) Query GitHub API for repo tree (folders/files) & README ---------------

inspect_github_repo <- function(owner, repo) {
  if (is.na(owner) || is.na(repo)) {
    return(list(
      status       = "Profile-only URL (no repo name)",
      folders      = "",
      code_files   = "",
      n_code_files = 0L,
      readme       = "(No repository specified in URL)"
    ))
  }

  # Result returned when the tree cannot be inspected
  empty_result <- function(status, n_code_files, readme) {
    list(
      status       = status,
      folders      = "",
      code_files   = "",
      n_code_files = n_code_files,
      readme       = readme
    )
  }

  # 3a. Get full file/folder tree (1 API call)
  tree_url <- sprintf(
    "https://api.github.com/repos/%s/%s/git/trees/HEAD?recursive=1",
    owner, repo
  )
  res_tree <- tryCatch(
    GET(tree_url, gh_headers(FALSE), timeout(15)),
    error = function(e) NULL
  )

  if (is.null(res_tree)) {
    return(empty_result("Network Error", NA_integer_, ""))
  }

  rem <- headers(res_tree)[["x-ratelimit-remaining"]]
  if (!is.null(rem) && as.integer(rem) == 0) {
    stop(
      "GitHub API rate limit reached (60/hr without token). ",
      "Set Sys.setenv(GITHUB_PAT = '...') and re-run."
    )
  }

  sc <- status_code(res_tree)
  if (sc == 404) {
    return(empty_result("404 Not Found / Private", 0L, "(404)"))
  } else if (sc == 409) {
    return(empty_result("409 Empty Repository", 0L, "(Empty repo)"))
  } else if (sc != 200) {
    return(empty_result(paste("HTTP", sc), NA_integer_, ""))
  }

  tree_json <- fromJSON(
    content(res_tree, as = "text", encoding = "UTF-8"),
    flatten = TRUE
  )
  items <- tree_json$tree

  folders <- character(0)
  code_files <- character(0)
  if (is.data.frame(items) && nrow(items) > 0) {
    folders <- items$path[items$type == "tree"]
    all_files <- items$path[items$type == "blob"]
    code_pattern <- regex(
      "\\.(R|Rmd|qmd|py|ipynb|sh|pl|m|jl)$",
      ignore_case = TRUE
    )
    code_files <- all_files[str_detect(all_files, code_pattern)]
  }

  # 3b. Get raw README (1 API call)
  rm_url <- sprintf("https://api.github.com/repos/%s/%s/readme", owner, repo)
  res_rm <- tryCatch(
    GET(rm_url, gh_headers(TRUE), timeout(15)),
    error = function(e) NULL
  )

  readme_txt <- "(No README found)"
  if (!is.null(res_rm) && status_code(res_rm) == 200) {
    readme_txt <- content(res_rm, as = "text", encoding = "UTF-8")
    readme_txt <- str_trunc(str_trim(readme_txt), width = 3500)
  }

  list(
    status = "200 OK",
    folders = if (length(folders) > 0) {
      paste(head(folders, 40), collapse = ", ")
    } else {
      "(No subfolders)"
    },
    code_files = if (length(code_files) > 0) {
      paste(head(code_files, 50), collapse = ", ")
    } else {
      "(No R/Py/script files)"
    },
    n_code_files = as.integer(length(code_files)),
    readme = readme_txt
  )
}

# --- 4) Main runner -----------------------------------------------------------

run_github_audit_dump <- function() {
  df <- load_github_candidates()
  message(sprintf(
    "Found %d unique GitHub repository links across candidate files.",
    nrow(df)
  ))

  df <- attach_abstracts(df)

  df$gh_status <- NA_character_
  df$gh_folders <- NA_character_
  df$gh_code_files <- NA_character_
  df$n_code_files <- NA_integer_
  df$gh_readme <- NA_character_

  for (i in seq_len(nrow(df))) {
    message(sprintf(
      "[%d/%d] Rank %d | Checking %s/%s ...",
      i, nrow(df), df$random_rank[i], df$gh_owner[i], df$gh_repo[i]
    ))

    info <- inspect_github_repo(df$gh_owner[i], df$gh_repo[i])
    df$gh_status[i] <- info$status
    df$gh_folders[i] <- info$folders
    df$gh_code_files[i] <- info$code_files
    df$n_code_files[i] <- info$n_code_files
    df$gh_readme[i] <- info$readme

    Sys.sleep(0.25)
  }

  # Save tabular CSV summary
  write_csv(df %>% select(-gh_readme), OUT_CSV)

  # Save clean Markdown audit report
  md_lines <- c(
    "# GitHub Candidates Verification Report",
    sprintf(
      "Generated: %s | Total GitHub entries: %d\n",
      Sys.time(), nrow(df)
    ),
    "---"
  )

  for (i in seq_len(nrow(df))) {
    md_lines <- c(
      md_lines,
      sprintf(
        "## [%d] Rank %d | PMID: %s | %s/%s",
        i, df$random_rank[i], df$pmid[i],
        coalesce(df$gh_owner[i], "?"), coalesce(df$gh_repo[i], "?")
      ),
      sprintf("- **Title:** %s", coalesce(df$title[i], "NA")),
      sprintf("- **GitHub URL:** %s", df$github_url[i]),
      sprintf(
        "- **Repo Status:** `%s` | **Code Files Found:** `%s`",
        df$gh_status[i], df$n_code_files[i]
      ),
      sprintf(
        "- **Your Previous Decision:** `%s` (`%s`)",
        coalesce(df$manual_status[i], "Unscreened"),
        coalesce(df$exclusion_reason[i], "None")
      ),
      "",
      "### Abstract",
      coalesce(df$abstract[i], "(No abstract available)"),
      "",
      "### Folders",
      df$gh_folders[i],
      "",
      "### Script / Code Files (`.R`, `.py`, `.Rmd`, `.ipynb`, ...)",
      df$gh_code_files[i],
      "",
      "### README",
      "```markdown",
      coalesce(df$gh_readme[i], "(No README)"),
      "```",
      "\n---\n"
    )
  }

  writeLines(md_lines, OUT_MD, useBytes = TRUE)
  message(sprintf(
    "\nDone!\n- Markdown report saved to: %s\n- CSV summary saved to    : %s",
    OUT_MD, OUT_CSV
  ))

  invisible(df)
}
