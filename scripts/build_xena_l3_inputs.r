# Pure-ASCII builder v2 for S09, S14 (TCGA-HNSC) and S01, S15 (TCGA-BRCA) L3 inputs
# Fixes HTTP 403 Forbidden on gencode.v36.annotation.gtf.gene.probemap by using
# local GENCODE annotation files already present in the project data directory (+ optional Ensembl REST
# fallback), and adds resilient survival fallbacks (Xena -> local PanCanAtlas / TCGAbiolinks).

suppressPackageStartupMessages(library(data.table))
options(timeout = 600)

load_local_gene_map <- function(base_dir, target_symbols) {
  candidates <- c(
    file.path(base_dir, "data", "archived_repos", "S15_39119106",
              "My-New-Raw-Data-cd4a3b9fea4919882c0285843528faede88e7fa3",
              "00.origin_datas", "GeneTag.genecode.v32.txt"),
    file.path(base_dir, "data", "group_b_downloads", "S13_OCLR",
              "gene_annotation.csv"),
    file.path(base_dir, "data", "archived_repos", "S12_35656315",
              "DNA-damage-repair-genes-of-CCRCC-4ca58e6fc5537d472b96ad5d485ca5e1e3b25ff6",
              "gencode.v22.annotation.gene.probeMap")
  )

  rows <- list()
  for (fp in candidates) {
    if (!file.exists(fp)) next
    cat("[ANNOT] Reading local file:", basename(fp), "\n")
    df <- tryCatch(
      as.data.frame(fread(fp, data.table = FALSE, showProgress = FALSE)),
      error = function(e) {
        cat("  [WARN] Could not read", basename(fp), ":", conditionMessage(e), "\n")
        NULL
      }
    )
    if (is.null(df) || ncol(df) < 2L || nrow(df) == 0L) next

    # Detect Ensembl ID column and Gene Symbol column by inspecting content
    ensg_col <- NA_integer_
    sym_col  <- NA_integer_
    best_hits <- 0L
    sample_n <- min(500L, nrow(df))

    for (j in seq_len(ncol(df))) {
      vals <- trimws(as.character(df[[j]]))
      if (is.na(ensg_col) && mean(grepl("^ENSG[0-9]{6,}", vals[seq_len(sample_n)]), na.rm = TRUE) > 0.5) {
        ensg_col <- j
      } else {
        hits <- sum(unique(vals) %in% target_symbols, na.rm = TRUE)
        if (hits > best_hits) {
          best_hits <- hits
          sym_col <- j
        }
      }
    }

    if (is.na(ensg_col) || is.na(sym_col) || best_hits == 0L) {
      cat(sprintf("  [SKIP] %s (ensg_col=%s, sym_col=%s, hits=%d)\n",
                  basename(fp), ensg_col, sym_col, best_hits))
      next
    }

    ev <- trimws(as.character(df[[ensg_col]]))
    sv <- trimws(as.character(df[[sym_col]]))
    keep <- !is.na(ev) & !is.na(sv) & grepl("^ENSG[0-9]{6,}", ev) & (sv %in% target_symbols)
    if (any(keep)) {
      sub_df <- data.frame(
        ensg_full   = ev[keep],
        ensg_clean  = sub("\\..*$", "", ev[keep]),
        gene_symbol = sv[keep],
        stringsAsFactors = FALSE
      )
      sub_df <- sub_df[!duplicated(paste(sub_df$ensg_clean, sub_df$gene_symbol)), , drop = FALSE]
      rows[[length(rows) + 1L]] <- sub_df
      cat(sprintf("  [OK] Matched %d unique target symbols in %s\n",
                  length(unique(sub_df$gene_symbol)), basename(fp)))
    }
  }

  pm <- if (length(rows) > 0L) {
    out <- do.call(rbind, rows)
    out[!duplicated(paste(out$ensg_clean, out$gene_symbol)), , drop = FALSE]
  } else {
    data.frame(ensg_full = character(0), ensg_clean = character(0),
               gene_symbol = character(0), stringsAsFactors = FALSE)
  }

  # Optional Ensembl REST fallback for any still-missing symbols
  missing_syms <- setdiff(target_symbols, unique(pm$gene_symbol))
  if (length(missing_syms) > 0L &&
      requireNamespace("httr", quietly = TRUE) &&
      requireNamespace("jsonlite", quietly = TRUE)) {
    cat("[ANNOT] Trying Ensembl REST fallback for:", paste(missing_syms, collapse = ", "), "\n")
    rest_rows <- list()
    for (sym in missing_syms) {
      url <- paste0("https://rest.ensembl.org/lookup/symbol/homo_sapiens/",
                    utils::URLencode(sym, reserved = TRUE), "?content-type=application/json")
      res <- tryCatch(httr::GET(url, httr::timeout(15)), error = function(e) NULL)
      if (!is.null(res) && httr::status_code(res) == 200L) {
        js <- tryCatch(jsonlite::fromJSON(httr::content(res, "text", encoding = "UTF-8")),
                       error = function(e) NULL)
        if (!is.null(js$id) && nzchar(js$id)) {
          rest_rows[[length(rest_rows) + 1L]] <- data.frame(
            ensg_full = js$id, ensg_clean = sub("\\..*$", "", js$id),
            gene_symbol = sym, stringsAsFactors = FALSE
          )
        }
      }
    }
    if (length(rest_rows) > 0L) {
      pm <- rbind(pm, do.call(rbind, rest_rows))
      pm <- pm[!duplicated(paste(pm$ensg_clean, pm$gene_symbol)), , drop = FALSE]
    }
  }

  if (nrow(pm) == 0L) {
    stop("Failed to build gene ID map from local annotation files or Ensembl REST.")
  }
  pm
}

try_download_urls <- function(urls, dest) {
  if (file.exists(dest) && file.info(dest)$size > 1000) {
    cat("[CACHE]", basename(dest), sprintf("(%.2f MB)\n", file.info(dest)$size / 1048576))
    return(TRUE)
  }
  dl_method <- if (isTRUE(capabilities("libcurl"))) "libcurl" else "auto"
  for (u in urls) {
    cat("[DL] Trying:", u, "\n")
    ok <- tryCatch({
      st <- suppressWarnings(download.file(u, destfile = dest, mode = "wb",
                                           method = dl_method, quiet = FALSE))
      st == 0L && file.exists(dest) && file.info(dest)$size > 1000
    }, error = function(e) {
      cat("  [WARN]", conditionMessage(e), "\n")
      FALSE
    })
    if (ok) return(TRUE)
    if (file.exists(dest)) unlink(dest)
  }
  FALSE
}

load_survival_table <- function(project, xena_urls, local_cache, local_fallback_csv = NULL) {
  # 1. Try Xena cache or download
  if (try_download_urls(xena_urls, local_cache)) {
    surv <- tryCatch(as.data.frame(fread(local_cache, showProgress = FALSE)),
                     error = function(e) NULL)
    if (!is.null(surv) && nrow(surv) > 0L) {
      scol <- colnames(surv)[tolower(colnames(surv)) %in% c("sample", "sample_id")][1]
      tcol <- colnames(surv)[tolower(colnames(surv)) %in% c("os.time", "os_time")][1]
      ecol <- colnames(surv)[tolower(colnames(surv)) %in% c("os", "os_status")][1]
      if (!any(is.na(c(scol, tcol, ecol)))) {
        cat("[SURV] Loaded Xena survival:", basename(local_cache), "\n")
        return(data.frame(
          patient_id = substr(gsub("\\.", "-", trimws(as.character(surv[[scol]]))), 1, 12),
          time = suppressWarnings(as.numeric(surv[[tcol]])),
          event = suppressWarnings(as.integer(surv[[ecol]])),
          stringsAsFactors = FALSE
        ))
      }
    }
  }

  # 2. Try local PanCanAtlas clinical TSV (e.g., S01 archived BRCA clinical file)
  if (!is.null(local_fallback_csv) && file.exists(local_fallback_csv)) {
    cat("[SURV] Falling back to local clinical file:", basename(local_fallback_csv), "\n")
    clin <- tryCatch(as.data.frame(fread(local_fallback_csv, showProgress = FALSE)),
                     error = function(e) NULL)
    if (!is.null(clin) && nrow(clin) > 0L) {
      cns <- colnames(clin)
      pcol <- cns[grepl("patient.?id|submitter_id|barcode", cns, ignore.case = TRUE)][1]
      tcol <- cns[grepl("overall survival \\(months\\)|os_months|os\\.time", cns, ignore.case = TRUE)][1]
      ecol <- cns[grepl("overall survival status|os_status|^os$", cns, ignore.case = TRUE)][1]
      if (!any(is.na(c(pcol, tcol, ecol)))) {
        t_raw <- suppressWarnings(as.numeric(clin[[tcol]]))
        if (grepl("month", tcol, ignore.case = TRUE)) t_raw <- t_raw * 30.4375
        e_chr <- as.character(clin[[ecol]])
        e_val <- ifelse(grepl("^1|deceas|dead", e_chr, ignore.case = TRUE), 1L,
                 ifelse(grepl("^0|living|alive", e_chr, ignore.case = TRUE), 0L, NA_integer_))
        return(data.frame(
          patient_id = substr(gsub("\\.", "-", trimws(as.character(clin[[pcol]]))), 1, 12),
          time = t_raw,
          event = e_val,
          stringsAsFactors = FALSE
        ))
      }
    }
  }

  # 3. Try TCGAbiolinks::GDCquery_clinic (official GDC API, already installed)
  if (requireNamespace("TCGAbiolinks", quietly = TRUE)) {
    cat("[SURV] Falling back to TCGAbiolinks::GDCquery_clinic for", project, "...\n")
    clin <- tryCatch(
      as.data.frame(TCGAbiolinks::GDCquery_clinic(project = project, type = "clinical")),
      error = function(e) {
        cat("  [WARN] GDCquery_clinic failed:", conditionMessage(e), "\n")
        NULL
      }
    )
    if (!is.null(clin) && nrow(clin) > 0L) {
      pcol <- if ("submitter_id" %in% colnames(clin)) "submitter_id" else colnames(clin)[1]
      vs   <- tolower(as.character(clin$vital_status))
      ev   <- ifelse(vs == "dead", 1L, ifelse(vs == "alive", 0L, NA_integer_))
      dtd  <- if ("days_to_death" %in% colnames(clin)) suppressWarnings(as.numeric(clin$days_to_death)) else rep(NA_real_, nrow(clin))
      dtlf <- if ("days_to_last_follow_up" %in% colnames(clin)) suppressWarnings(as.numeric(clin$days_to_last_follow_up)) else rep(NA_real_, nrow(clin))
      t_days <- ifelse(!is.na(ev) & ev == 1L & !is.na(dtd), dtd, dtlf)
      return(data.frame(
        patient_id = substr(gsub("\\.", "-", trimws(as.character(clin[[pcol]]))), 1, 12),
        time = t_days,
        event = ev,
        stringsAsFactors = FALSE
      ))
    }
  }

  stop("Could not obtain survival data for ", project,
       " from Xena, local clinical file, or TCGAbiolinks.")
}

run_build_xena <- function(base_dir = Sys.getenv("PROJECT_ROOT", unset = ".")) {
  BASE_DIR <- base_dir
  DL_DIR   <- file.path(BASE_DIR, "data", "group_b_downloads")
  HNSC_DIR <- file.path(DL_DIR, "TCGA_HNSC_XENA")
  BRCA_DIR <- file.path(DL_DIR, "TCGA_BRCA_XENA")
  OUT_DIR  <- file.path(BASE_DIR, "data", "l3_inputs")

  dir.create(HNSC_DIR, showWarnings = FALSE, recursive = TRUE)
  dir.create(BRCA_DIR, showWarnings = FALSE, recursive = TRUE)
  dir.create(OUT_DIR,  showWarnings = FALSE, recursive = TRUE)

  XENA_BASE <- "https://gdc-hub.s3.us-east-1.amazonaws.com/download"

  study_groups <- list(
    HNSC = list(
      project   = "TCGA-HNSC",
      exp_file  = file.path(HNSC_DIR, "TCGA-HNSC.star_counts.tsv.gz"),
      exp_urls  = c(paste0(XENA_BASE, "/TCGA-HNSC.star_counts.tsv.gz")),
      surv_file = file.path(HNSC_DIR, "TCGA-HNSC.survival.tsv.gz"),
      surv_urls = c(paste0(XENA_BASE, "/TCGA-HNSC.survival.tsv.gz"),
                    paste0(XENA_BASE, "/TCGA-HNSC.survival.tsv")),
      local_clin = NULL,
      studies = list(
        S09 = c("ST6GALNAC1", "PXN", "HSPH1", "CDKN2A", "FADD",
                "SCG5", "ITGA5", "SERPINE1", "DSG2", "FUT6", "F2RL1"),
        S14 = c("AC246787.2", "LINC00996", "CDKN2A-DT", "LINC01508",
                "AL359502.2", "Z97653.1", "AC243960.1", "LINC00861", "LINC02384")
      )
    ),
    BRCA = list(
      project   = "TCGA-BRCA",
      exp_file  = file.path(BRCA_DIR, "TCGA-BRCA.star_counts.tsv.gz"),
      exp_urls  = c(paste0(XENA_BASE, "/TCGA-BRCA.star_counts.tsv.gz")),
      surv_file = file.path(BRCA_DIR, "TCGA-BRCA.survival.tsv.gz"),
      surv_urls = c(paste0(XENA_BASE, "/TCGA-BRCA.survival.tsv.gz"),
                    paste0(XENA_BASE, "/TCGA-BRCA.survival.tsv")),
      local_clin = file.path(BASE_DIR, "data", "archived_repos", "S01_40985028",
                             "Raw-data-e571ed1324148e1a0c409391f583498aa620acdb",
                             "00_origin_datas", "brca_tcga_pan_can_atlas_2018",
                             "brca_tcga_pan_can_atlas_2018_clinical_data.tsv"),
      studies = list(
        S01 = c("PSME2", "DACT2", "PIGR", "STX11"),
        S15 = c("FREM1", "NPY1R", "CCL19", "PSCA", "CLIC6")
      )
    )
  )

  # Build combined gene map from local GENCODE files (+ Ensembl REST if needed)
  all_req_genes <- unique(c(
    unlist(lapply(study_groups, function(g) unlist(g$studies))),
    "CDKN2A-AS1"
  ))
  pm <- load_local_gene_map(BASE_DIR, all_req_genes)

  for (grp_name in names(study_groups)) {
    g <- study_groups[[grp_name]]
    cat(sprintf("\n================ %s (%s) ================\n", grp_name, g$project))
    tryCatch({
      # 1. Ensure expression file exists
      if (!try_download_urls(g$exp_urls, g$exp_file)) {
        stop("Expression matrix unavailable: ", g$exp_file)
      }

      # 2. Obtain survival table with fallbacks
      surv_df <- load_survival_table(g$project, g$surv_urls, g$surv_file, g$local_clin)
      surv_df <- surv_df[!is.na(surv_df$patient_id) & nzchar(surv_df$patient_id), , drop = FALSE]
      surv_df <- surv_df[!is.na(surv_df$time) & !is.na(surv_df$event) &
                         surv_df$time > 0 & surv_df$event %in% c(0L, 1L), , drop = FALSE]
      surv_df <- surv_df[!duplicated(surv_df$patient_id), , drop = FALSE]
      rownames(surv_df) <- surv_df$patient_id

      # 3. Load expression matrix and immediately subset to target genes
      cat("--- Reading expression:", basename(g$exp_file), "---\n")
      dt <- fread(g$exp_file, showProgress = FALSE)
      ensg_full  <- trimws(as.character(dt[[1]]))
      ensg_clean <- sub("\\..*$", "", ensg_full)

      grp_targets <- unique(c(unlist(g$studies), "CDKN2A-AS1"))
      pm_sub <- pm[pm$gene_symbol %in% grp_targets, , drop = FALSE]
      keep_idx <- which(ensg_full %in% pm_sub$ensg_full | ensg_clean %in% pm_sub$ensg_clean)
      if (length(keep_idx) == 0L) {
        stop("No target genes matched in ", basename(g$exp_file),
             ". Example IDs: ", paste(head(ensg_full, 5), collapse = ", "))
      }

      dt_sub <- as.data.frame(dt[keep_idx, ])
      rm(dt)
      gc(verbose = FALSE)

      sub_full  <- trimws(as.character(dt_sub[[1]]))
      sub_clean <- sub("\\..*$", "", sub_full)
      sym_vec <- pm_sub$gene_symbol[match(sub_full, pm_sub$ensg_full)]
      na_m <- is.na(sym_vec)
      if (any(na_m)) {
        sym_vec[na_m] <- pm_sub$gene_symbol[match(sub_clean[na_m], pm_sub$ensg_clean)]
      }
      sym_vec[sym_vec == "CDKN2A-AS1"] <- "CDKN2A-DT"

      expr_mat <- as.matrix(dt_sub[, -1, drop = FALSE])
      mode(expr_mat) <- "numeric"
      rownames(expr_mat) <- sym_vec
      colnames(expr_mat) <- gsub("\\.", "-", trimws(colnames(expr_mat)))

      if (any(duplicated(rownames(expr_mat)))) {
        ord <- order(rowMeans(expr_mat, na.rm = TRUE), decreasing = TRUE)
        expr_mat <- expr_mat[ord, , drop = FALSE]
        expr_mat <- expr_mat[!duplicated(rownames(expr_mat)), , drop = FALSE]
      }

      # Filter to primary solid tumors (01) and match deterministically by 12-char patient ID
      is_tumor <- substr(colnames(expr_mat), 14, 15) == "01"
      expr_mat <- expr_mat[, is_tumor, drop = FALSE]
      expr_mat <- expr_mat[, order(colnames(expr_mat)), drop = FALSE]
      p12 <- substr(colnames(expr_mat), 1, 12)
      expr_mat <- expr_mat[, !duplicated(p12), drop = FALSE]
      colnames(expr_mat) <- substr(colnames(expr_mat), 1, 12)

      common <- intersect(colnames(expr_mat), rownames(surv_df))
      if (length(common) == 0L) {
        stop("Zero overlapping patients between expression and survival. ",
             "Expr example: ", colnames(expr_mat)[1],
             " | Surv example: ", rownames(surv_df)[1])
      }

      t_val <- surv_df[common, "time"]
      e_val <- surv_df[common, "event"]

      for (sid in names(g$studies)) {
        genes_req <- g$studies[[sid]]
        avail <- intersect(genes_req, rownames(expr_mat))
        miss  <- setdiff(genes_req, avail)
        X_s <- t(expr_mat[avail, common, drop = FALSE])
        out_df <- data.frame(time = t_val, event = e_val, X_s, check.names = FALSE)
        write.csv(out_df, file.path(OUT_DIR, paste0(sid, ".csv")), row.names = FALSE)
        cat(sprintf("[OK] %s.csv -> n=%d | events=%d | matched=%d/%d",
                    sid, nrow(out_df), sum(e_val == 1L), length(avail), length(genes_req)))
        if (length(miss) > 0L) cat(" | MISSING:", paste(miss, collapse = ","))
        cat("\n")
      }
      gc(verbose = FALSE)
    }, error = function(e) {
      cat(sprintf("[ERROR] %s failed: %s\n", grp_name, conditionMessage(e)))
    })
  }

  cat("\n=== Files now in l3_inputs ===\n")
  print(sort(list.files(OUT_DIR, pattern = "\\.csv$")))
}

run_build_xena()
