## Builders for Zenodo v2.0 new full-transcriptome cohorts.
## Sourced from build_full_cohorts.R (expects helpers already in the environment).

assert_expression_scale <- function(expr, claimed_scale, cohort_id) {
  x <- as.numeric(expr)
  x <- x[is.finite(x)]
  if (length(x) == 0L) {
    stop(cohort_id, ": expression matrix has no finite values.", call. = FALSE)
  }
  mn <- min(x)
  md <- stats::median(x)
  mx <- max(x)
  # Double-log heuristic: UQ/log2 immuno matrices sit roughly in [0, ~70];
  # raw counts / high linear TPM push max into hundreds–thousands.
  looks_logged <- mn >= -1e-6 && mx <= 80 && md < 40
  looks_linear_counts <- mx > 500
  inferred <- if (looks_linear_counts) {
    "linear"
  } else if (looks_logged) {
    "log2"
  } else {
    "ambiguous"
  }
  claimed <- as.character(claimed_scale)[1]
  if (identical(inferred, "ambiguous")) {
    # Prefer author/claimed scale when distribution is inconclusive
    message(
      cohort_id, ": scale check inconclusive (min=", signif(mn, 4),
      ", median=", signif(md, 4), ", max=", signif(mx, 4),
      "); keeping claimed scale=\"", claimed, "\"."
    )
  } else if (!identical(claimed, inferred)) {
    # Do not demote a plausible log2 claim to linear solely because max > 50
    if (identical(claimed, "log2") && identical(inferred, "linear") && mx <= 100) {
      message(
        cohort_id, ": keeping claimed scale=\"log2\" despite loose heuristic ",
        "(min=", signif(mn, 4), ", median=", signif(md, 4),
        ", max=", signif(mx, 4), ")."
      )
    } else {
      warning(
        cohort_id, ": claimed scale=\"", claimed,
        "\" but distribution suggests \"", inferred,
        "\" (min=", signif(mn, 4), ", median=", signif(md, 4),
        ", max=", signif(mx, 4), "). Using inferred scale.",
        call. = FALSE
      )
      claimed <- inferred
    }
  }
  list(scale = claimed, min = mn, median = md, max = mx)
}

require_cache_file <- function(path, how) {
  if (!file.exists(path) || file.info(path)$size <= 0) {
    stop(
      "Missing required source file:\n  ", path, "\n\n",
      how, "\n",
      "Refusing to invent data.",
      call. = FALSE
    )
  }
  invisible(path)
}

build_imvigor210_2018 <- function(cache_dir,
                                  protein_coding_symbols,
                                  must_keep_genes) {
  message("=== Full transcriptome: imvigor210_2018 ===")
  tarball <- file.path(cache_dir, "IMvigor210CoreBiologies_1.0.1.tar.gz")
  require_cache_file(
    tarball,
    paste0(
      "Download Genentech package once:\n",
      "  curl -L -o data-raw/cache/IMvigor210CoreBiologies_1.0.1.tar.gz \\\n",
      "    http://research-pub.gene.com/IMvigor210CoreBiologies/packageVersions/IMvigor210CoreBiologies_1.0.1.tar.gz"
    )
  )
  extract_dir <- file.path(cache_dir, "IMvigor210CoreBiologies_extract")
  if (!dir.exists(file.path(extract_dir, "IMvigor210CoreBiologies"))) {
    dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)
    utils::untar(tarball, exdir = extract_dir)
  }
  # Prefer serialized cds without installing Bioconductor deps
  cds_candidates <- list.files(
    extract_dir,
    pattern = "^cds\\.(rda|RData)$",
    recursive = TRUE,
    full.names = TRUE
  )
  if (length(cds_candidates) == 0L) {
    stop(
      "Could not find data/cds.rda inside IMvigor210CoreBiologies tarball.",
      call. = FALSE
    )
  }
  env <- new.env(parent = emptyenv())
  load(cds_candidates[1], envir = env)
  if (!exists("cds", envir = env, inherits = FALSE)) {
    stop("Object 'cds' not found in ", cds_candidates[1], call. = FALSE)
  }
  cds <- env$cds
  # CountDataSet stores assay as "counts" (not "exprs"). Avoid S4 class
  # dispatch (would require DESeq); read slots directly.
  if (is.list(cds) && !is.null(cds$counts)) {
    counts <- cds$counts
    pdata <- as.data.frame(cds$pheno, stringsAsFactors = FALSE)
    fdat <- as.data.frame(cds$feature, stringsAsFactors = FALSE)
  } else {
    counts <- tryCatch(cds@assayData[["counts"]], error = function(e) NULL)
    if (is.null(counts)) {
      counts <- tryCatch(cds@assayData[["exprs"]], error = function(e) NULL)
    }
    pdata <- tryCatch(
      as.data.frame(cds@phenoData@data, stringsAsFactors = FALSE),
      error = function(e) NULL
    )
    fdat <- tryCatch(
      as.data.frame(cds@featureData@data, stringsAsFactors = FALSE),
      error = function(e) NULL
    )
    if (is.null(counts) || is.null(pdata)) {
      stop(
        "Unable to extract counts/pData from IMvigor cds. ",
        "Expected CountDataSet assayData$counts + phenoData.",
        call. = FALSE
      )
    }
  }
  gene_sym <- NULL
  if (!is.null(fdat)) {
    for (cn in c("symbol", "Symbol", "GeneSymbol", "gene_name", "SYMBOL")) {
      if (cn %in% names(fdat)) {
        gene_sym <- as.character(fdat[[cn]])
        break
      }
    }
  }
  if (is.null(gene_sym)) {
    gene_sym <- rownames(counts)
  }
  mat <- as.matrix(counts)
  storage.mode(mat) <- "double"
  mat <- collapse_to_symbols(mat, toupper(gene_sym))

  # Response + OS
  resp_col <- grep("Best Confirmed Overall Response|best.*response|BOR", names(pdata), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(resp_col)) stop("IMvigor210: response column not found in pData.", call. = FALSE)
  os_col <- if ("os" %in% names(pdata)) "os" else grep("^os$", names(pdata), ignore.case = TRUE, value = TRUE)[1]
  cens_col <- if ("censOS" %in% names(pdata)) "censOS" else grep("censOS|os_cens", names(pdata), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(os_col) || is.na(cens_col)) {
    stop("IMvigor210: os/censOS columns not found.", call. = FALSE)
  }
  resp_raw <- toupper(trimws(as.character(pdata[[resp_col]])))
  resp <- ifelse(
    resp_raw %in% c("CR", "PR", "SD", "PD"),
    resp_raw,
    NA_character_
  )
  sid <- colnames(mat)
  if (is.null(sid) || any(!nzchar(sid))) {
    sid <- rownames(pdata)
    colnames(mat) <- sid
  }
  meta <- data.frame(
    sample_id = sid,
    patient_id = if ("ANONPT_ID" %in% names(pdata)) as.character(pdata$ANONPT_ID) else sid,
    response_label = resp[match(sid, rownames(pdata))],
    cancer = "BLCA",
    treatment = "anti-PD-L1",
    timing = "pre",
    os_time = as.numeric(pdata[[os_col]][match(sid, rownames(pdata))]),
    os_event = as.integer(as.numeric(pdata[[cens_col]][match(sid, rownames(pdata))])),
    stringsAsFactors = FALSE
  )
  # censOS: 0=alive, 1=dead (Genentech docs) — already target coding
  meta <- harmonize_survival_na(meta)
  meta <- meta[!is.na(meta$response_label), , drop = FALSE]
  mat <- mat[, meta$sample_id, drop = FALSE]
  sc <- assert_expression_scale(mat, "linear", "imvigor210_2018")
  finalize_full_dataset(
    mat,
    meta,
    info = list(
      cohort = "imvigor210_2018",
      normalization = "raw_counts",
      scale = sc$scale,
      treatment = "anti-PD-L1",
      endpoint_type = "RECIST",
      cancer_type = "urothelial",
      species = "human",
      survival_time_unit = "months",
      source = "IMvigor210CoreBiologies_1.0.1 (Genentech research-pub); Mariathasan et al. Nature 2018",
      license = "Research use; cite Mariathasan et al., Nature 2018; EGA EGAS00001002556",
      citation = "Mariathasan et al., Nature 2018",
      doi = "10.1038/nature25501",
      annotation_version = "",
      expr_min = sc$min,
      expr_median = sc$median,
      expr_max = sc$max
    ),
    protein_coding_symbols = protein_coding_symbols,
    must_keep_genes = must_keep_genes
  )
}

build_braun_2020 <- function(cache_dir,
                             protein_coding_symbols,
                             must_keep_genes) {
  message("=== Full transcriptome: braun_2020 (nivolumab-only) ===")
  xlsx <- file.path(cache_dir, "braun_2020_supplementary.xlsx")
  require_cache_file(
    xlsx,
    paste0(
      "Download Nature Medicine 2020 Supplementary Tables workbook once:\n",
      "  curl -L -o data-raw/cache/braun_2020_supplementary.xlsx \\\n",
      "    \"https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-020-0839-y/MediaObjects/41591_2020_839_MOESM2_ESM.xlsx\"\n",
      "Sheets used: S1_Clinical_and_Immune_Data, S4A_RNA_Expression."
    )
  )
  if (!requireNamespace("readxl", quietly = TRUE)) {
    stop("Install readxl to build braun_2020.", call. = FALSE)
  }
  cli <- as.data.frame(
    readxl::read_xlsx(xlsx, sheet = "S1_Clinical_and_Immune_Data", skip = 1L),
    stringsAsFactors = FALSE
  )
  rna_raw <- as.data.frame(
    readxl::read_xlsx(xlsx, sheet = "S4A_RNA_Expression", skip = 1L, col_types = "text"),
    stringsAsFactors = FALSE
  )
  if (!"gene_name" %in% names(rna_raw)) {
    stop("braun_2020: expected gene_name column in S4A_RNA_Expression.", call. = FALSE)
  }
  sample_cols <- setdiff(names(rna_raw), "gene_name")
  mat <- as.matrix(rna_raw[, sample_cols, drop = FALSE])
  storage.mode(mat) <- "double"
  rownames(mat) <- toupper(as.character(rna_raw$gene_name))
  mat <- collapse_to_symbols(mat, rownames(mat))

  # CRITICAL: nivolumab only
  nivo <- cli[grepl("NIVO", as.character(cli$Arm), ignore.case = TRUE), , drop = FALSE]
  nivo <- nivo[!is.na(nivo$RNA_ID) & nzchar(as.character(nivo$RNA_ID)) & as.character(nivo$RNA_ID) != "NA", , drop = FALSE]
  nivo <- nivo[as.character(nivo$RNA_ID) %in% colnames(mat), , drop = FALSE]
  if (nrow(nivo) == 0L) {
    stop("braun_2020: no nivolumab samples with RNA_ID in expression matrix.", call. = FALSE)
  }
  if (any(grepl("EVER", as.character(nivo$Arm), ignore.case = TRUE))) {
    stop("braun_2020: everolimus rows leaked into nivolumab filter.", call. = FALSE)
  }
  message("  braun_2020 nivolumab+RNA n=", nrow(nivo), " (everolimus excluded)")

  orr <- toupper(trimws(as.character(nivo$ORR)))
  resp <- ifelse(
    orr %in% c("CR", "PR", "PD", "SD"),
    orr,
    ifelse(orr %in% c("CRPR"), "PR", NA_character_)
  )
  meta <- data.frame(
    sample_id = as.character(nivo$RNA_ID),
    patient_id = as.character(nivo$SUBJID),
    response_label = resp,
    cancer = "ccRCC",
    treatment = "anti-PD1",
    timing = "pre",
    cohort_trial = as.character(nivo$Cohort),
    os_time = as.numeric(nivo$OS),
    # OS_CNSR: 1=event (death), 0=censored (verified: event arm has shorter OS)
    os_event = as.integer(as.numeric(nivo$OS_CNSR)),
    pfs_time = as.numeric(nivo$PFS),
    pfs_event = as.integer(as.numeric(nivo$PFS_CNSR)),
    stringsAsFactors = FALSE
  )
  meta <- harmonize_survival_na(meta)
  meta <- meta[!is.na(meta$response_label), , drop = FALSE]
  # one sample per patient
  if (anyDuplicated(meta$patient_id)) {
    meta <- meta[!duplicated(meta$patient_id), , drop = FALSE]
  }
  mat <- mat[, meta$sample_id, drop = FALSE]
  sc <- assert_expression_scale(mat, "log2", "braun_2020")
  finalize_full_dataset(
    mat,
    meta,
    info = list(
      cohort = "braun_2020",
      normalization = "UQ_TPM_log2",
      scale = sc$scale,
      treatment = "anti-PD1",
      endpoint_type = "RECIST",
      cancer_type = "rcc",
      species = "human",
      survival_time_unit = "months",
      source = "Braun et al. Nat Med 2020 Supplementary Tables (MOESM2: S1 clinical + S4A RNA); nivolumab arm only",
      license = "Public research use; cite Braun et al., Nature Medicine 2020",
      citation = "Braun et al., Nature Medicine 2020",
      doi = "10.1038/s41591-020-0839-y",
      annotation_version = "",
      everolimus_excluded = TRUE,
      n_nivolumab_rna = nrow(nivo),
      expr_min = sc$min,
      expr_median = sc$median,
      expr_max = sc$max
    ),
    protein_coding_symbols = protein_coding_symbols,
    must_keep_genes = must_keep_genes
  )
}

build_liu_2019 <- function(cache_dir,
                           protein_coding_symbols,
                           must_keep_genes,
                           van_allen_patient_ids = character(0)) {
  message("=== Full transcriptome: liu_2019 ===")
  tpm_path <- file.path(cache_dir, "liu_2019_TPM.txt")
  clin_path <- file.path(cache_dir, "liu_2019_supplementary_tables.xlsx")
  require_cache_file(
    tpm_path,
    paste0(
      "Download Nature Medicine 2019 Supplementary Data 2 (TPM):\n",
      "  curl -L -o data-raw/cache/liu_2019_TPM.txt \\\n",
      "    \"https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-019-0654-5/MediaObjects/41591_2019_654_MOESM3_ESM.txt\""
    )
  )
  require_cache_file(
    clin_path,
    paste0(
      "Download Nature Medicine 2019 Supplementary Tables:\n",
      "  curl -L -o data-raw/cache/liu_2019_supplementary_tables.xlsx \\\n",
      "    \"https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-019-0654-5/MediaObjects/41591_2019_654_MOESM4_ESM.xlsx\""
    )
  )
  if (!requireNamespace("readxl", quietly = TRUE)) {
    stop("Install readxl to build liu_2019.", call. = FALSE)
  }
  tpm <- utils::read.delim(tpm_path, check.names = FALSE, stringsAsFactors = FALSE)
  # samples x genes; first column patient id
  pids <- as.character(tpm[[1]])
  mat <- t(as.matrix(tpm[, -1, drop = FALSE]))
  storage.mode(mat) <- "double"
  colnames(mat) <- pids
  rownames(mat) <- toupper(rownames(mat))
  mat <- collapse_to_symbols(mat, rownames(mat))

  cli <- as.data.frame(
    readxl::read_xlsx(clin_path, sheet = "Supplemental Table 1", skip = 2L),
    stringsAsFactors = FALSE
  )
  names(cli)[1] <- "patient_id"
  cli$patient_id <- as.character(cli$patient_id)
  idx <- match(colnames(mat), cli$patient_id)
  br <- toupper(trimws(as.character(cli$BR[idx])))
  resp <- ifelse(
    br %in% c("CR", "PR", "PD", "SD"),
    br,
    NA_character_
  )
  meta <- data.frame(
    sample_id = colnames(mat),
    patient_id = colnames(mat),
    response_label = resp,
    cancer = "SKCM",
    treatment = "anti-PD1",
    timing = "pre",
    os_time = days_to_months(cli$OS[idx]),
    os_event = as.integer(as.numeric(cli$dead[idx])),
    pfs_time = days_to_months(cli$PFS[idx]),
    pfs_event = as.integer(as.numeric(cli$progressed[idx])),
    stringsAsFactors = FALSE
  )
  meta <- harmonize_survival_na(meta)
  meta <- meta[!is.na(meta$response_label), , drop = FALSE]
  mat <- mat[, meta$sample_id, drop = FALSE]

  shared <- intersect(as.character(meta$patient_id), as.character(van_allen_patient_ids))
  overlap_note <- paste0(
    "String patient_id overlap with packaged van_allen_2015: ",
    length(shared),
    " (", paste(shared, collapse = ","), "). ",
    "ID schemes differ (Pat* vs Patient*); both studies relate to dbGaP phs000452 — ",
    "zero string overlap does not prove zero biological patient overlap."
  )
  message("  ", overlap_note)

  sc <- assert_expression_scale(mat, "linear", "liu_2019")
  finalize_full_dataset(
    mat,
    meta,
    info = list(
      cohort = "liu_2019",
      normalization = "TPM",
      scale = sc$scale,
      treatment = "anti-PD1",
      endpoint_type = "RECIST",
      cancer_type = "melanoma",
      species = "human",
      survival_time_unit = "months",
      source = "Liu et al. Nat Med 2019 Supplementary Data 2 (TPM) + Supplemental Table 1",
      license = "Public research use; cite Liu et al., Nature Medicine 2019; raw dbGaP phs000452.v3.p1",
      citation = "Liu et al., Nature Medicine 2019",
      doi = "10.1038/s41591-019-0654-5",
      annotation_version = "",
      overlap_van_allen_2015_n = length(shared),
      overlap_van_allen_2015_ids = paste(shared, collapse = ","),
      overlap_van_allen_2015_note = overlap_note,
      expr_min = sc$min,
      expr_median = sc$median,
      expr_max = sc$max
    ),
    protein_coding_symbols = protein_coding_symbols,
    must_keep_genes = must_keep_genes
  )
}
