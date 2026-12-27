# ==============================================================================
# Build L3 Inputs for S01 (4 genes) and S15 (5 genes) on TCGA-BRCA
# ==============================================================================
# Pure-ASCII, 8 GB RAM safe, multi-source resilient:
#   Source 1: UCSC Xena GDC Hub (TCGA-BRCA.star_counts.tsv.gz / star_tpm.tsv.gz)
#   Source 2: UCSC Xena TCGA Hub (TCGA.BRCA.sampleMap/HiSeqV2.gz, ~20 MB)
#   Source 3: cBioPortal REST API (brca_tcga_pan_can_atlas_2018, 9 genes only, <200 KB)
# Survival:
#   Local archived PanCanAtlas clinical TSV (in S01) -> Xena -> TCGAbiolinks
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

options(timeout = 600)

run_build_brca_s01_s15 <- function(base_dir = Sys.getenv("PROJECT_ROOT", unset = ".")) {
  BASE_DIR <- base_dir
  DL_DIR   <- file.path(BASE_DIR, "data", "group_b_downloads")
  BRCA_DIR <- file.path(DL_DIR, "TCGA_BRCA_XENA")
  OUT_DIR  <- file.path(BASE_DIR, "data", "l3_inputs")

  dir.create(BRCA_DIR, showWarnings = FALSE, recursive = TRUE)
  dir.create(OUT_DIR,  showWarnings = FALSE, recursive = TRUE)

  study_map <- list(
    S01 = c("PSME2", "DACT2", "PIGR", "STX11"),
    S15 = c("FREM1", "NPY1R", "CCL19", "PSCA", "CLIC6")
  )
  all_genes <- unique(unlist(study_map))

  # -------------------- 1. Local Gene Annotation Map --------------------------
  load_gene_map <- function(target_syms) {
    cands <- c(
      file.path(BASE_DIR, "data", "archived_repos", "S15_39119106",
                "My-New-Raw-Data-cd4a3b9fea4919882c0285843528faede88e7fa3",
                "00.origin_datas", "GeneTag.genecode.v32.txt"),
      file.path(BASE_DIR, "data", "group_b_downloads", "S13_OCLR",
                "gene_annotation.csv"),
      file.path(BASE_DIR, "data", "archived_repos", "S12_35656315",
                "DNA-damage-repair-genes-of-CCRCC-4ca58e6fc5537d472b96ad5d485ca5e1e3b25ff6",
                "gencode.v22.annotation.gene.probeMap")
    )
    rows <- list()
    for (fp in cands) {
      if (!file.exists(fp)) next
      df <- tryCatch(as.data.frame(fread(fp, data.table = FALSE, showProgress = FALSE)),
                     error = function(e) NULL)
      if (is.null(df) || ncol(df) < 2L) next
      ensg_col <- NA_integer_; sym_col <- NA_integer_; best_hits <- 0L
      sn <- min(500L, nrow(df))
      for (j in seq_len(ncol(df))) {
        vals <- trimws(as.character(df[[j]]))
        if (is.na(ensg_col) && mean(grepl("^ENSG[0-9]{6,}", vals[seq_len(sn)]), na.rm = TRUE) > 0.5) {
          ensg_col <- j
        } else {
          h <- sum(unique(vals) %in% target_syms, na.rm = TRUE)
          if (h > best_hits) { best_hits <- h; sym_col <- j }
        }
      }
      if (!is.na(ensg_col) && !is.na(sym_col) && best_hits > 0L) {
        ev <- trimws(as.character(df[[ensg_col]]))
        sv <- trimws(as.character(df[[sym_col]]))
        keep <- !is.na(ev) & !is.na(sv) & grepl("^ENSG[0-9]{6,}", ev) & (sv %in% target_syms)
        if (any(keep)) {
          rows[[length(rows) + 1L]] <- data.frame(
            ensg_full = ev[keep],
            ensg_clean = sub("\\..*$", "", ev[keep]),
            gene_symbol = sv[keep],
            stringsAsFactors = FALSE
          )
        }
      }
    }
    if (length(rows) == 0L) return(NULL)
    out <- do.call(rbind, rows)
    out[!duplicated(paste(out$ensg_clean, out$gene_symbol)), , drop = FALSE]
  }

  # -------------------- 2. Survival Data (Local -> Xena -> GDC) ---------------
  load_brca_survival <- function() {
    # 2A. Local PanCanAtlas clinical TSV (already archived in S01)
    local_clin <- file.path(
      BASE_DIR, "data", "archived_repos", "S01_40985028",
      "Raw-data-e571ed1324148e1a0c409391f583498aa620acdb",
      "00_origin_datas", "brca_tcga_pan_can_atlas_2018",
      "brca_tcga_pan_can_atlas_2018_clinical_data.tsv"
    )
    if (file.exists(local_clin)) {
      cat("[SURV] Reading local PanCanAtlas BRCA clinical TSV...\n")
      clin <- tryCatch(as.data.frame(fread(local_clin, showProgress = FALSE)), error = function(e) NULL)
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
          df <- data.frame(
            patient_id = substr(gsub("\\.", "-", trimws(as.character(clin[[pcol]]))), 1, 12),
            time = t_raw, event = e_val, stringsAsFactors = FALSE
          )
          df <- df[!is.na(df$patient_id) & !is.na(df$time) & !is.na(df$event) & df$time > 0, , drop = FALSE]
          df <- df[!duplicated(df$patient_id), , drop = FALSE]
          if (nrow(df) > 500L) {
            cat(sprintf("  [OK] Local BRCA survival: n=%d | events=%d\n", nrow(df), sum(df$event == 1L)))
            rownames(df) <- df$patient_id
            return(df)
          }
        }
      }
    }

    # 2B. Fallback: TCGAbiolinks::GDCquery_clinic
    if (requireNamespace("TCGAbiolinks", quietly = TRUE)) {
      cat("[SURV] Falling back to TCGAbiolinks::GDCquery_clinic('TCGA-BRCA')...\n")
      clin <- as.data.frame(TCGAbiolinks::GDCquery_clinic(project = "TCGA-BRCA", type = "clinical"))
      vs <- tolower(as.character(clin$vital_status))
      ev <- ifelse(vs == "dead", 1L, ifelse(vs == "alive", 0L, NA_integer_))
      dtd  <- suppressWarnings(as.numeric(clin$days_to_death))
      dtlf <- suppressWarnings(as.numeric(clin$days_to_last_follow_up))
      t_days <- ifelse(!is.na(ev) & ev == 1L & !is.na(dtd), dtd, dtlf)
      df <- data.frame(
        patient_id = substr(gsub("\\.", "-", trimws(as.character(clin$submitter_id))), 1, 12),
        time = t_days, event = ev, stringsAsFactors = FALSE
      )
      df <- df[!is.na(df$patient_id) & !is.na(df$time) & !is.na(df$event) & df$time > 0, , drop = FALSE]
      df <- df[!duplicated(df$patient_id), , drop = FALSE]
      rownames(df) <- df$patient_id
      cat(sprintf("  [OK] GDC BRCA survival: n=%d | events=%d\n", nrow(df), sum(df$event == 1L)))
      return(df)
    }

    stop("Failed to load TCGA-BRCA survival data.")
  }

  # -------------------- 3. Expression Matrix (Multi-Source) -------------------
  dl_file <- function(url, dest) {
    if (file.exists(dest) && file.info(dest)$size > 10000) {
      cat("[CACHE]", basename(dest), sprintf("(%.2f MB)\n", file.info(dest)$size / 1048576))
      return(TRUE)
    }
    dl_method <- if (isTRUE(capabilities("libcurl"))) "libcurl" else "auto"
    cat("[DL] Trying:", url, "\n")
    ok <- tryCatch({
      st <- suppressWarnings(download.file(url, destfile = dest, mode = "wb",
                                           method = dl_method, quiet = FALSE))
      st == 0L && file.exists(dest) && file.info(dest)$size > 10000
    }, error = function(e) {
      cat("  [WARN]", conditionMessage(e), "\n")
      FALSE
    })
    if (!ok && file.exists(dest)) unlink(dest)
    ok
  }

  fetch_expr_xena <- function() {
    xena_sources <- list(
      list(
        name = "Xena_GDC_star_counts",
        url  = "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-BRCA.star_counts.tsv.gz",
        dest = file.path(BRCA_DIR, "TCGA-BRCA.star_counts.tsv.gz"),
        is_ensg = TRUE
      ),
      list(
        name = "Xena_GDC_star_tpm",
        url  = "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-BRCA.star_tpm.tsv.gz",
        dest = file.path(BRCA_DIR, "TCGA-BRCA.star_tpm.tsv.gz"),
        is_ensg = TRUE
      ),
      list(
        name = "Xena_TCGA_HiSeqV2",
        url  = "https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/TCGA.BRCA.sampleMap%2FHiSeqV2.gz",
        dest = file.path(BRCA_DIR, "TCGA.BRCA.HiSeqV2.gz"),
        is_ensg = FALSE
      )
    )

    pm <- load_gene_map(all_genes)

    for (src in xena_sources) {
      if (!dl_file(src$url, src$dest)) next
      cat("[EXPR] Reading:", basename(src$dest), "...\n")
      dt <- tryCatch(fread(src$dest, showProgress = FALSE), error = function(e) {
        cat("  [WARN] fread failed:", conditionMessage(e), "\n")
        NULL
      })
      if (is.null(dt) || nrow(dt) == 0L) next

      ids_raw <- trimws(as.character(dt[[1]]))
      if (isTRUE(src$is_ensg)) {
        if (is.null(pm)) { rm(dt); gc(verbose = FALSE); next }
        ids_clean <- sub("\\..*$", "", ids_raw)
        keep_idx <- which(ids_raw %in% pm$ensg_full | ids_clean %in% pm$ensg_clean)
        if (length(keep_idx) == 0L) { rm(dt); gc(verbose = FALSE); next }
        dt_sub <- as.data.frame(dt[keep_idx, ])
        rm(dt); gc(verbose = FALSE)
        sub_raw <- trimws(as.character(dt_sub[[1]]))
        sub_cln <- sub("\\..*$", "", sub_raw)
        sym_vec <- pm$gene_symbol[match(sub_raw, pm$ensg_full)]
        na_m <- is.na(sym_vec)
        if (any(na_m)) sym_vec[na_m] <- pm$gene_symbol[match(sub_cln[na_m], pm$ensg_clean)]
      } else {
        keep_idx <- which(ids_raw %in% all_genes)
        if (length(keep_idx) == 0L) { rm(dt); gc(verbose = FALSE); next }
        dt_sub <- as.data.frame(dt[keep_idx, ])
        rm(dt); gc(verbose = FALSE)
        sym_vec <- trimws(as.character(dt_sub[[1]]))
      }

      expr_mat <- as.matrix(dt_sub[, -1, drop = FALSE])
      mode(expr_mat) <- "numeric"
      rownames(expr_mat) <- sym_vec
      colnames(expr_mat) <- gsub("\\.", "-", trimws(colnames(expr_mat)))

      if (any(duplicated(rownames(expr_mat)))) {
        ord <- order(rowMeans(expr_mat, na.rm = TRUE), decreasing = TRUE)
        expr_mat <- expr_mat[ord, , drop = FALSE]
        expr_mat <- expr_mat[!duplicated(rownames(expr_mat)), , drop = FALSE]
      }

      # Keep primary tumors (01) and collapse to 12-char patient ID
      is_tum <- substr(colnames(expr_mat), 14, 15) == "01"
      expr_mat <- expr_mat[, is_tum, drop = FALSE]
      expr_mat <- expr_mat[, order(colnames(expr_mat)), drop = FALSE]
      p12 <- substr(colnames(expr_mat), 1, 12)
      expr_mat <- expr_mat[, !duplicated(p12), drop = FALSE]
      colnames(expr_mat) <- substr(colnames(expr_mat), 1, 12)

      cat(sprintf("[OK] Loaded expression from %s: %d genes x %d patients\n",
                  src$name, nrow(expr_mat), ncol(expr_mat)))
      return(list(mat = expr_mat, source = src$name))
    }
    NULL
  }

  fetch_expr_cbioportal <- function() {
    if (!requireNamespace("httr", quietly = TRUE) || !requireNamespace("jsonlite", quietly = TRUE)) {
      return(NULL)
    }
    cat("[EXPR] Trying cBioPortal REST API (brca_tcga_pan_can_atlas_2018, 9 genes only)...\n")
    entrez_map <- list()
    for (g in all_genes) {
      r <- tryCatch(httr::GET(paste0("https://www.cbioportal.org/api/genes/", g), httr::timeout(20)),
                    error = function(e) NULL)
      if (!is.null(r) && httr::status_code(r) == 200L) {
        js <- jsonlite::fromJSON(httr::content(r, "text", encoding = "UTF-8"))
        if (!is.null(js$entrezGeneId)) entrez_map[[g]] <- as.integer(js$entrezGeneId)
      }
    }
    if (length(entrez_map) < 5L) return(NULL)

    body_json <- jsonlite::toJSON(list(
      entrezGeneIds = unname(unlist(entrez_map)),
      sampleListId  = "brca_tcga_pan_can_atlas_2018_rna_seq_v2_mrna"
    ), auto_unbox = TRUE)

    res <- tryCatch(
      httr::POST(
        "https://www.cbioportal.org/api/molecular-profiles/brca_tcga_pan_can_atlas_2018_rna_seq_v2_mrna/molecular-data/fetch",
        body = body_json,
        httr::content_type_json(),
        httr::accept_json(),
        httr::timeout(60)
      ),
      error = function(e) NULL
    )
    if (is.null(res) || httr::status_code(res) != 200L) return(NULL)
    dat <- jsonlite::fromJSON(httr::content(res, "text", encoding = "UTF-8"))
    if (!is.data.frame(dat) || nrow(dat) == 0L) return(NULL)

    inv_map <- setNames(names(entrez_map), as.character(unlist(entrez_map)))
    dat$gene <- inv_map[as.character(dat$entrezGeneId)]
    dat$p12  <- substr(as.character(dat$patientId), 1, 12)
    dat$val  <- log2(pmax(as.numeric(dat$value), 0) + 1)

    wide <- dcast(as.data.table(dat), gene ~ p12, value.var = "val", fun.aggregate = mean, fill = NA_real_)
    mat  <- as.matrix(wide[, -1, with = FALSE])
    rownames(mat) <- wide$gene
    cat(sprintf("[OK] Loaded expression from cBioPortal API: %d genes x %d patients\n",
                nrow(mat), ncol(mat)))
    list(mat = mat, source = "cBioPortal_PanCanAtlas_log2RSEM")
  }

  # -------------------- 4. Execute & Write S01.csv & S15.csv ------------------
  surv_df  <- load_brca_survival()
  expr_obj <- fetch_expr_xena()
  if (is.null(expr_obj)) expr_obj <- fetch_expr_cbioportal()
  if (is.null(expr_obj)) {
    stop("All TCGA-BRCA expression sources failed (Xena GDC, Xena HiSeqV2, cBioPortal).")
  }

  expr_mat <- expr_obj$mat
  common <- intersect(colnames(expr_mat), rownames(surv_df))
  if (length(common) < 100L) {
    stop("Too few overlapping BRCA patients: ", length(common))
  }

  t_val <- surv_df[common, "time"]
  e_val <- surv_df[common, "event"]

  for (sid in names(study_map)) {
    req <- study_map[[sid]]
    avail <- intersect(req, rownames(expr_mat))
    miss  <- setdiff(req, avail)
    X_s <- t(expr_mat[avail, common, drop = FALSE])
    out_df <- data.frame(time = t_val, event = e_val, X_s, check.names = FALSE)
    out_fp <- file.path(OUT_DIR, paste0(sid, ".csv"))
    write.csv(out_df, out_fp, row.names = FALSE)
    cat(sprintf("[OK] %s.csv -> n=%d | events=%d | matched=%d/%d | source=%s",
                sid, nrow(out_df), sum(e_val == 1L), length(avail), length(req), expr_obj$source))
    if (length(miss) > 0L) cat(" | MISSING:", paste(miss, collapse = ","))
    cat("\n")
  }

  cat("\n=== Files now in l3_inputs ===\n")
  print(sort(list.files(OUT_DIR, pattern = "\\.csv$")))
}

run_build_brca_s01_s15()
