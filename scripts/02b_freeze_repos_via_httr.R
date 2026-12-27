# ==============================================================================
# 02b_freeze_repos_via_httr.R
# Pure-R repo freezer (no git.exe required) using httr + jsonlite
# Captures exact HEAD commit_hash, full file inventory, and frozen .zip snapshot
# ==============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(httr)
  library(jsonlite)
})

# Paths (defaults to repo root; override via PROJECT_ROOT env var) -------------
BASE_DIR     <- Sys.getenv("PROJECT_ROOT", unset = ".")
CODEBOOK_DIR <- file.path(BASE_DIR, "data", "codebook")
BACKUP_DIR   <- file.path(CODEBOOK_DIR, "backups")
ZIP_DIR      <- file.path(BASE_DIR, "data", "archived_repos_zip")
REPO_DIR     <- file.path(BASE_DIR, "data", "archived_repos")

MASTER_FILE  <- file.path(CODEBOOK_DIR, "included_studies_20_master.csv")
INV_FILE     <- file.path(CODEBOOK_DIR, "repo_inventory_20.csv")

dir.create(BACKUP_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(ZIP_DIR,    recursive = TRUE, showWarnings = FALSE)
dir.create(REPO_DIR,   recursive = TRUE, showWarnings = FALSE)

# Sanity check: master file must exist
if (!file.exists(MASTER_FILE)) {
  stop("MASTER_FILE not found: ", MASTER_FILE,
       "\nCreate it first (included_studies_20_master.csv) or fix the path.")
}

# Optional (recommended if you hit rate limits):
# Sys.setenv(GITHUB_PAT = "ghp_your_token_here")

gh_api_headers <- function() {
  tok <- Sys.getenv("GITHUB_PAT", unset = "")
  hdrs <- c(
    "User-Agent" = "R-meta-research-freezer",
    "Accept"     = "application/vnd.github+json"
  )
  if (nzchar(tok)) hdrs <- c(hdrs, "Authorization" = paste("Bearer", tok))
  add_headers(.headers = hdrs)
}

today_utc <- format(Sys.time(), "%Y-%m-%d", tz = "UTC")

inc <- read_csv(MASTER_FILE, show_col_types = FALSE) %>%
  mutate(
    commit_hash       = as.character(commit_hash),
    l2_executable_45m = as.character(l2_executable_45m)
  )

# Safety backup of master before modifying
ts <- format(Sys.time(), "%Y%m%d_%H%M%S")
file.copy(
  MASTER_FILE,
  file.path(BACKUP_DIR, sprintf("included_studies_20_master_%s.csv", ts))
)

if (!"access_date_utc" %in% names(inc)) inc$access_date_utc <- NA_character_
if (!"clone_status" %in% names(inc))    inc$clone_status    <- NA_character_
if (!"local_repo_path" %in% names(inc)) inc$local_repo_path <- NA_character_

inv_rows <- vector("list", nrow(inc))

for (i in seq_len(nrow(inc))) {
  sid  <- inc$study_id[i]
  pmid <- inc$pmid[i]
  slug <- trimws(inc$repo_slug[i])
  
  message(sprintf("[%02d/%02d] %s | %s", i, nrow(inc), sid, slug))
  
  # 1) Fetch exact HEAD commit SHA
  commit_url <- sprintf("https://api.github.com/repos/%s/commits/HEAD", slug)
  res_c <- tryCatch(GET(commit_url, gh_api_headers(), timeout(25)), error = function(e) e)
  
  if (inherits(res_c, "error")) {
    msg <- paste("NET_ERR:", conditionMessage(res_c))
    message("   FAILED -> ", msg)
    inc$clone_status[i] <- msg
    inv_rows[[i]] <- tibble(study_id = sid, pmid = pmid, repo_slug = slug,
                            commit_hash = NA_character_, n_total_files = NA_integer_,
                            extensions = NA_character_, files_list = NA_character_)
    next
  }
  
  sc_c <- status_code(res_c)
  if (sc_c != 200) {
    rem <- headers(res_c)[["x-ratelimit-remaining"]]
    msg <- sprintf("HTTP_%d (ratelimit_rem=%s)", sc_c, ifelse(is.null(rem), "?", rem))
    message("   FAILED -> ", msg)
    inc$clone_status[i] <- msg
    inv_rows[[i]] <- tibble(study_id = sid, pmid = pmid, repo_slug = slug,
                            commit_hash = NA_character_, n_total_files = NA_integer_,
                            extensions = NA_character_, files_list = NA_character_)
    next
  }
  
  sha <- fromJSON(content(res_c, as = "text", encoding = "UTF-8"))$sha
  short_sha <- substr(sha, 1, 8)
  inc$commit_hash[i]     <- sha
  inc$access_date_utc[i] <- today_utc
  
  # 2) Fetch complete recursive file tree from GitHub API (never misses .txt/no-ext)
  tree_url <- sprintf("https://api.github.com/repos/%s/git/trees/%s?recursive=1", slug, sha)
  res_t <- tryCatch(GET(tree_url, gh_api_headers(), timeout(30)), error = function(e) NULL)
  
  all_f <- character(0)
  if (!is.null(res_t) && status_code(res_t) == 200) {
    t_json <- fromJSON(content(res_t, as = "text", encoding = "UTF-8"), flatten = TRUE)
    if (is.data.frame(t_json$tree) && nrow(t_json$tree) > 0) {
      all_f <- t_json$tree$path[t_json$tree$type == "blob"]
    }
  }
  
  exts <- tolower(tools::file_ext(all_f))
  exts[exts == ""] <- "(no_ext)"
  ext_str <- if (length(exts) > 0) {
    ext_tbl <- sort(table(exts), decreasing = TRUE)
    paste(sprintf("%s:%d", names(ext_tbl), as.integer(ext_tbl)), collapse = "; ")
  } else {
    "(empty)"
  }
  
  inv_rows[[i]] <- tibble(
    study_id      = sid,
    pmid          = pmid,
    repo_slug     = slug,
    commit_hash   = sha,
    n_total_files = length(all_f),
    extensions    = ext_str,
    files_list    = paste(head(all_f, 200), collapse = " | ")
  )
  
  # 3) Download frozen commit snapshot as .zip (0 API quota) & extract locally
  zip_file <- file.path(ZIP_DIR, sprintf("%s_%s_%s.zip", sid, pmid, short_sha))
  dest_dir <- file.path(REPO_DIR, sprintf("%s_%s", sid, pmid))
  
  if (!file.exists(zip_file) || file.info(zip_file)$size < 100) {
    zip_url <- sprintf("https://github.com/%s/archive/%s.zip", slug, sha)
    res_z <- tryCatch(
      GET(zip_url, add_headers("User-Agent" = "R-meta-research-freezer"),
          write_disk(zip_file, overwrite = TRUE), timeout(180)),
      error = function(e) e
    )
    if (inherits(res_z, "error") || status_code(res_z) != 200) {
      inc$clone_status[i] <- "HASH_OK_ZIP_FAILED"
      message("   Hash OK (", short_sha, "), but ZIP download failed.")
      next
    }
  }
  
  # Extract safely (Windows long paths / Unicode won't crash the loop)
  if (!dir.exists(dest_dir)) {
    dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
    uz <- tryCatch(unzip(zip_file, exdir = dest_dir), warning = function(w) w, error = function(e) e)
    if (inherits(uz, "error")) {
      inc$clone_status[i] <- "OK_ZIP_ARCHIVED_UNZIP_WARN"
    } else {
      inc$clone_status[i] <- "OK"
    }
  } else {
    inc$clone_status[i] <- "OK"
  }
  
  inc$local_repo_path[i] <- dest_dir
  message(sprintf("   OK | %s | %d files", short_sha, length(all_f)))
  Sys.sleep(0.3)
}

write_csv(inc, MASTER_FILE)
write_csv(bind_rows(inv_rows), INV_FILE)

cat("\n==================== FREEZE SUMMARY ====================\n")
print(inc %>% select(study_id, pmid, clone_status, commit_hash))
cat("\nSaved:", MASTER_FILE, "\nSaved:", INV_FILE, "\n")