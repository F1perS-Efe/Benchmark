## Build FULL-transcriptome ICI cohort RDS artifacts for Zenodo / GitHub Releases.
##
## Run from package root (requires network on first run for cache misses):
##   Rscript data-raw/build_full_cohorts.R
##
## Does NOT write into data/ or inst/. Output:
##   data-raw/release_artifacts/*.rds
##   data-raw/release_artifacts/release_manifest.yml
##   data-raw/release_artifacts/cohort_registry_full_blocks.yml
##
## Rules:
## - Same clinical filters / sample IDs as data-raw/prepare_ici_datasets.R
## - HGNC symbol collapse + NCBI type_of_gene == "protein-coding" filter
## - Drop all-zero rows; NEVER add synthetic genes; NEVER subsample top-variable
## - Abort if n_genes not in [15000, 20500] or if sample_id/response diverge from
##   packaged datasets_ici

stopifnot(file.exists("DESCRIPTION"))
stopifnot(requireNamespace("yaml", quietly = TRUE))
stopifnot(requireNamespace("digest", quietly = TRUE))
stopifnot(requireNamespace("withr", quietly = TRUE))
if (!requireNamespace("readxl", quietly = TRUE)) {
  stop("Install readxl to build Hugo 2016 from the GEO xlsx.", call. = FALSE)
}

cache_dir <- file.path("data-raw", "cache")
out_dir <- file.path("data-raw", "release_artifacts")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

N_GENES_MIN <- 15000L
N_GENES_MAX <- 20500L

download_if_missing <- function(url, dest, ...) {
  if (file.exists(dest) && file.info(dest)$size > 0) {
    message("Cache: ", basename(dest))
    return(invisible(dest))
  }
  message("Downloading: ", url)
  utils::download.file(url, destfile = dest, mode = "wb", quiet = FALSE, ...)
  invisible(dest)
}

# Reuse helper definitions from prepare_ici_datasets.R by evaluating the
# helper block (lines between Yardimcilar and Indirmeler).
prep_lines <- readLines("data-raw/prepare_ici_datasets.R", warn = FALSE)
i_help <- which(grepl("^# Yardimcilar", prep_lines))[1]
i_dl <- which(grepl("^# Indirmeler", prep_lines))[1]
if (is.na(i_help) || is.na(i_dl) || i_dl <= i_help) {
  stop("Cannot locate helper block in prepare_ici_datasets.R", call. = FALSE)
}
# Skip TARGET/signature constants already set in prepare; redefine minimal set
cytokine5 <- c("IFNG", "CXCL9", "CXCL13", "IL21", "CCL5")
ifng6 <- c("IDO1", "CXCL9", "CXCL10", "HLA-DRA", "STAT1", "IFNG")
# Literature panels that should be retained when present in the source matrix
gep18 <- c(
  "CCL5", "CD27", "CD274", "CD276", "CD8A", "CMKLR1", "CXCL9", "CXCR6",
  "HLA-DQA1", "HLA-DRB1", "HLA-E", "IDO1", "LAG3", "NKG7", "PDCD1LG2",
  "PSMB10", "STAT1", "TIGIT"
)
chemokine12 <- c(
  "CXCL9", "CXCL10", "CXCL11", "CXCL13", "CCL2", "CCL3", "CCL4",
  "CCL5", "CCL8", "CCL18", "CCL19", "CCL21"
)
random3 <- c("GENA", "GENB", "GENC")
signature_genes <- unique(c(cytokine5, ifng6, gep18, chemokine12, random3))
# Real HGNC signature genes that must survive protein-coding filtering when present
signature_genes_real <- setdiff(
  unique(c(cytokine5, ifng6, gep18, chemokine12)),
  random3
)

eval(parse(text = prep_lines[(i_help + 1L):(i_dl - 1L)]), envir = environment())
source("data-raw/survival_join_helpers.R", local = TRUE)
source("data-raw/build_full_cohorts_new_cohorts.R", local = TRUE)

load_protein_coding_symbols <- function(gene_info_gz) {
  gi <- utils::read.delim(
    gzfile(gene_info_gz),
    header = TRUE,
    sep = "\t",
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  type_col <- if ("type_of_gene" %in% names(gi)) {
    "type_of_gene"
  } else {
    names(gi)[10]
  }
  sym_col <- if ("Symbol" %in% names(gi)) "Symbol" else names(gi)[3]
  is_pc <- tolower(as.character(gi[[type_col]])) == "protein-coding"
  syms <- toupper(as.character(gi[[sym_col]][is_pc]))
  syms <- unique(syms[!is.na(syms) & nzchar(syms) & syms != "-"])
  message(
    "NCBI protein-coding symbols: ", length(syms),
    " (type_of_gene == \"protein-coding\")"
  )
  syms
}

collect_builtin_signature_genes <- function() {
  genes <- signature_genes_real
  if (requireNamespace("SigBenchR", quietly = TRUE)) {
    sigs <- tryCatch(
      SigBenchR::get_builtin_signatures(include_controls = TRUE),
      error = function(e) list()
    )
    for (s in sigs) {
      if (!is.null(s$genes)) genes <- c(genes, as.character(s$genes))
      if (!is.null(s$genes_up)) genes <- c(genes, as.character(s$genes_up))
      if (!is.null(s$genes_down)) genes <- c(genes, as.character(s$genes_down))
      if (!is.null(s$weights) && !is.null(names(s$weights))) {
        genes <- c(genes, names(s$weights))
      }
    }
  }
  unique(toupper(genes[nzchar(genes) & !is.na(genes)]))
}

finalize_full_dataset <- function(expr,
                                  sample_meta,
                                  info,
                                  protein_coding_symbols,
                                  must_keep_genes = signature_genes_real) {
  if ("patient_id" %in% names(sample_meta)) {
    sample_meta$patient_id <- as.character(sample_meta$patient_id)
    dup <- duplicated(sample_meta$patient_id)
    if (any(dup)) {
      message("  Dropping ", sum(dup), " pseudo-replicate patient sample(s).")
      sample_meta <- sample_meta[!dup, , drop = FALSE]
      expr <- expr[, sample_meta$sample_id, drop = FALSE]
    }
  }
  expr <- as.matrix(expr)
  storage.mode(expr) <- "double"
  rownames(expr) <- toupper(rownames(expr))
  # Alias rescue for a few immuno symbols then collapse duplicates
  alias <- c(
    PDL1 = "CD274", PD1 = "PDCD1", "PD-L1" = "CD274", "PD-1" = "PDCD1",
    HLADRA = "HLA-DRA", IDO = "IDO1"
  )
  rn <- rownames(expr)
  hit <- rn %in% names(alias)
  if (any(hit)) rn[hit] <- unname(alias[rn[hit]])
  rownames(expr) <- rn
  if (anyDuplicated(toupper(rownames(expr)))) {
    if (exists("collapse_to_symbols", mode = "function")) {
      expr <- collapse_to_symbols(expr, rownames(expr))
    } else if (requireNamespace("SigBenchR", quietly = TRUE)) {
      expr <- SigBenchR::collapse_duplicate_genes(expr)
    }
  }

  must_keep <- unique(toupper(as.character(must_keep_genes)))
  must_keep <- must_keep[nzchar(must_keep) & !is.na(must_keep)]
  present_before <- intersect(must_keep, rownames(expr))
  pc <- unique(toupper(as.character(protein_coding_symbols)))
  keep_pc <- rownames(expr) %in% pc | rownames(expr) %in% present_before
  n_drop_noncoding <- sum(!keep_pc)
  expr <- expr[keep_pc, , drop = FALSE]
  message(
    "  Protein-coding filter: kept ", nrow(expr),
    " / dropped non-coding or unmapped ", n_drop_noncoding
  )

  # Drop genes that are zero (or non-finite-only) across all samples
  keep <- apply(expr, 1L, function(x) {
    x <- x[is.finite(x)]
    length(x) > 0L && any(x != 0)
  })
  # Never drop must-keep signature genes that are still present
  keep[rownames(expr) %in% present_before] <- TRUE
  expr <- expr[keep, sample_meta$sample_id, drop = FALSE]

  present_after <- intersect(present_before, rownames(expr))
  missing_sig <- setdiff(present_before, present_after)
  if (length(missing_sig) > 0L) {
    stop(
      "Builtin signature genes dropped by filtering: ",
      paste(missing_sig, collapse = ", "),
      call. = FALSE
    )
  }
  # Genes expected by literature panels but absent from the source matrix entirely
  missing_from_source <- setdiff(must_keep, rownames(expr))
  if (length(missing_from_source) > 0L) {
    warning(
      "Source matrix lacks literature-panel genes (cannot retain what was never present): ",
      paste(sort(missing_from_source), collapse = ", "),
      call. = FALSE
    )
    info$missing_signature_genes_from_source <- paste(sort(missing_from_source), collapse = ",")
  } else {
    info$missing_signature_genes_from_source <- ""
  }
  message(
    "  Builtin signature genes retained: ",
    length(present_after), "/", length(present_before),
    " that were present pre-filter; absent from source: ",
    length(missing_from_source)
  )

  lab <- toupper(as.character(sample_meta$response_label))
  info$n <- nrow(sample_meta)
  info$n_pos <- sum(lab %in% c("CR", "PR"), na.rm = TRUE)
  info$n_neg <- sum(lab == "PD", na.rm = TRUE)
  info$n_excluded_sd <- as.integer(sum(lab == "SD", na.rm = TRUE))
  info$is_subset <- FALSE
  info$n_genes <- as.integer(nrow(expr))
  info$gene_universe <- "HGNC_protein_coding"
  info$annotation_version <- "NCBI_Homo_sapiens.gene_info_protein-coding"
  list(expr = expr, sample_meta = sample_meta, info = info)
}

assert_compatible_with_packaged <- function(full_ds,
                                            subset_ds,
                                            cohort_id,
                                            protein_coding_symbols,
                                            must_keep_genes = signature_genes_real) {
  stopifnot(identical(
    as.character(full_ds$sample_meta$sample_id),
    as.character(subset_ds$sample_meta$sample_id)
  ))
  stopifnot(identical(
    as.character(full_ds$sample_meta$response_label),
    as.character(subset_ds$sample_meta$response_label)
  ))
  # Packaged subset may include non-coding / synthetic genes (e.g. Random3);
  # require only protein-coding packaged genes + real signature genes.
  pc <- unique(toupper(as.character(protein_coding_symbols)))
  sub_genes <- toupper(rownames(subset_ds$expr))
  required <- unique(c(
    intersect(sub_genes, pc),
    intersect(toupper(must_keep_genes), sub_genes)
  ))
  miss <- setdiff(required, toupper(rownames(full_ds$expr)))
  if (length(miss) > 0L) {
    stop(
      cohort_id, ": required packaged/signature genes missing from full matrix: ",
      paste(utils::head(miss, 20), collapse = ", "),
      call. = FALSE
    )
  }
  assert_gene_gate(full_ds, cohort_id)
  invisible(TRUE)
}

assert_gene_gate <- function(full_ds, cohort_id) {
  n_g <- nrow(full_ds$expr)
  if (n_g < N_GENES_MIN || n_g > N_GENES_MAX) {
    stop(
      cohort_id, ": n_genes=", n_g,
      " outside [", N_GENES_MIN, ", ", N_GENES_MAX,
      "]. Refusing to publish; inspect gene ID mapping.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# Downloads (same URLs as prepare_ici_datasets.R)
# ---------------------------------------------------------------------------
download_if_missing(
  "https://raw.githubusercontent.com/vanallenlab/VanAllen_CTLA4_Science_RNASeq_TPM/master/TPM_RSEM_VAScience2015.txt",
  file.path(cache_dir, "TPM_RSEM_VAScience2015.txt")
)
download_if_missing(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE78nnn/GSE78220/suppl/GSE78220_PatientFPKM.xlsx",
  file.path(cache_dir, "GSE78220_PatientFPKM.xlsx")
)
download_if_missing(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE78nnn/GSE78220/soft/GSE78220_family.soft.gz",
  file.path(cache_dir, "GSE78220_family.soft.gz")
)
download_if_missing(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE91nnn/GSE91061/suppl/GSE91061_BMS038109Sample.hg19KnownGene.fpkm.csv.gz",
  file.path(cache_dir, "GSE91061_fpkm.csv.gz")
)
download_if_missing(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE91nnn/GSE91061/soft/GSE91061_family.soft.gz",
  file.path(cache_dir, "GSE91061_family.soft.gz")
)
download_if_missing(
  "https://raw.githubusercontent.com/miabioinformatics/Gide_Quek_CancerCell2019/master/cancercell_normalized_counts_genenames.txt",
  file.path(cache_dir, "gide_normalized_counts.txt")
)
download_if_missing(
  "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
  file.path(cache_dir, "Homo_sapiens.gene_info.gz")
)
download_if_missing(
  "https://raw.githubusercontent.com/xmuyulab/ims_gene_signature/main/data/mel_van_cli_data.csv",
  file.path(cache_dir, "mel_van_cli_data.csv")
)
download_if_missing(
  "https://raw.githubusercontent.com/xmuyulab/ims_gene_signature/main/data/mel_gide19_cli_data.csv",
  file.path(cache_dir, "mel_gide19_cli_data.csv")
)
download_if_missing(
  "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB23709&result=read_run&fields=run_accession,sample_alias,sample_title&format=tsv",
  file.path(cache_dir, "gide_ena.tsv")
)

gene_maps <- load_gene_maps(file.path(cache_dir, "Homo_sapiens.gene_info.gz"))
protein_coding_symbols <- load_protein_coding_symbols(
  file.path(cache_dir, "Homo_sapiens.gene_info.gz")
)
must_keep_genes <- collect_builtin_signature_genes()
message("Must-keep builtin signature genes: ", length(must_keep_genes))

# Load packaged subset for integrity checks
pkg_env <- new.env(parent = emptyenv())
load("data/datasets_ici.rda", envir = pkg_env)
datasets_ici_pkg <- pkg_env$datasets_ici

full_cohorts <- list()

# --- Van Allen ---
message("=== Full transcriptome: van_allen_2015 ===")
va <- utils::read.delim(file.path(cache_dir, "TPM_RSEM_VAScience2015.txt"), check.names = FALSE, stringsAsFactors = FALSE)
ens <- sub("\\..*$", "", va[[1]])
va_mat <- as.matrix(va[, -1, drop = FALSE]); storage.mode(va_mat) <- "double"
rownames(va_mat) <- ens; colnames(va_mat) <- colnames(va)[-1]
va_mat <- collapse_to_symbols(va_mat, unname(gene_maps$ensembl[ens]))
va_cli <- utils::read.csv(file.path(cache_dir, "mel_van_cli_data.csv"), row.names = 1, check.names = FALSE)
va_patients <- sub("^MEL-IPI_", "", colnames(va_mat))
keep_va <- va_patients %in% rownames(va_cli)
va_mat <- va_mat[, keep_va, drop = FALSE]; va_patients <- va_patients[keep_va]
va_meta <- data.frame(
  sample_id = colnames(va_mat), patient_id = va_patients,
  response_label = map_binary_response(va_cli[va_patients, "response"]),
  cancer = "SKCM", treatment = "anti-CTLA4", timing = "pre",
  stringsAsFactors = FALSE
)
va_meta <- va_meta[!is.na(va_meta$response_label), , drop = FALSE]
va_mat <- va_mat[, va_meta$sample_id, drop = FALSE]
va_meta <- attach_survival_van_allen(
  va_meta,
  file.path(cache_dir, "skcm_dfci_2015_clinical.csv")
)
assert_survival_join(va_meta, colnames(va_mat), "van_allen_2015", min_os_complete = 40L)
full_cohorts$van_allen_2015 <- finalize_full_dataset(
  va_mat, va_meta,
  info = list(
    cohort = "van_allen_2015", normalization = "TPM", scale = "linear",
    treatment = "anti-CTLA4", endpoint_type = "clinical_benefit", cancer_type = "melanoma",
    species = "human",
    survival_time_unit = "months",
    source = "GitHub vanallenlab/VanAllen_CTLA4_Science_RNASeq_TPM; klinik: xmuyulab mel_van_cli_data.csv; OS: cBioPortal skcm_dfci_2015",
    license = "Original publication / dbGaP phs000452; research use",
    citation = "Van Allen et al., Science 2015",
    doi = "10.1126/science.aad0095",
    annotation_version = ""
  ),
  protein_coding_symbols = protein_coding_symbols,
  must_keep_genes = must_keep_genes
)

# --- Hugo ---
message("=== Full transcriptome: hugo_2016 ===")
hugo_df <- as.data.frame(readxl::read_xlsx(file.path(cache_dir, "GSE78220_PatientFPKM.xlsx")))
hugo_mat <- as.matrix(hugo_df[, -1, drop = FALSE]); storage.mode(hugo_mat) <- "double"
rownames(hugo_mat) <- toupper(as.character(hugo_df[[1]]))
hugo_mat <- collapse_to_symbols(hugo_mat, rownames(hugo_mat))
hugo_soft <- parse_geo_soft_samples(file.path(cache_dir, "GSE78220_family.soft.gz"))
hugo_keep_cols <- colnames(hugo_mat)[!grepl("OnTx|\\.on", colnames(hugo_mat), ignore.case = TRUE)]
if (all(c("Pt27A.baseline", "Pt27B.baseline") %in% hugo_keep_cols)) {
  hugo_keep_cols <- setdiff(hugo_keep_cols, "Pt27B.baseline")
}
hugo_mat <- hugo_mat[, hugo_keep_cols, drop = FALSE]
hugo_patient <- sub("A$", "", sub("\\..*$", "", colnames(hugo_mat)))
resp_map <- setNames(toupper(trimws(hugo_soft$response_raw)), toupper(trimws(hugo_soft$patient_id)))
resp_map <- resp_map[!is.na(names(resp_map)) & !is.na(resp_map)]
hugo_resp_raw <- unname(resp_map[toupper(hugo_patient)])
hugo_resp <- ifelse(
  grepl("COMPLETE", hugo_resp_raw), "CR",
  ifelse(grepl("PARTIAL", hugo_resp_raw), "PR",
         ifelse(grepl("PROGRESSIVE", hugo_resp_raw), "PD",
                ifelse(grepl("STABLE", hugo_resp_raw), "SD", NA_character_)))
)
hugo_meta <- data.frame(
  sample_id = colnames(hugo_mat), patient_id = hugo_patient,
  response_label = hugo_resp, cancer = "SKCM", treatment = "anti-PD1", timing = "pre",
  stringsAsFactors = FALSE
)
hugo_meta <- hugo_meta[!is.na(hugo_meta$response_label), , drop = FALSE]
hugo_mat <- hugo_mat[, hugo_meta$sample_id, drop = FALSE]
hugo_meta <- attach_survival_hugo_soft(hugo_meta, hugo_soft)
assert_survival_join(hugo_meta, colnames(hugo_mat), "hugo_2016", min_os_complete = 24L)
full_cohorts$hugo_2016 <- finalize_full_dataset(
  hugo_mat, hugo_meta,
  info = list(
    cohort = "hugo_2016", normalization = "FPKM", scale = "linear",
    treatment = "anti-PD1", endpoint_type = "RECIST", cancer_type = "melanoma",
    species = "human",
    survival_time_unit = "months",
    source = "GEO GSE78220; OS from soft overall survival (days)/vital status",
    license = "GEO open access; cite original publication",
    citation = "Hugo et al., Cell 2016", doi = "10.1016/j.cell.2016.02.065",
    annotation_version = ""
  ),
  protein_coding_symbols = protein_coding_symbols,
  must_keep_genes = must_keep_genes
)

# --- Riaz ---
message("=== Full transcriptome: riaz_2017 ===")
riaz_df <- utils::read.csv(gzfile(file.path(cache_dir, "GSE91061_fpkm.csv.gz")), check.names = FALSE, stringsAsFactors = FALSE)
entrez_ids <- as.character(riaz_df[[1]])
riaz_mat <- as.matrix(riaz_df[, -1, drop = FALSE]); storage.mode(riaz_mat) <- "double"
rownames(riaz_mat) <- entrez_ids
riaz_mat <- collapse_to_symbols(riaz_mat, unname(gene_maps$entrez[entrez_ids]))
riaz_soft <- parse_geo_soft_samples(file.path(cache_dir, "GSE91061_family.soft.gz"))
riaz_soft$response_use <- ifelse(!is.na(riaz_soft$response_alt), riaz_soft$response_alt, riaz_soft$response_raw)
riaz_soft$visit_use <- ifelse(!is.na(riaz_soft$visit), riaz_soft$visit, riaz_soft$biopsy_time)
title_to_resp <- setNames(toupper(trimws(riaz_soft$response_use)), riaz_soft$title)
title_to_visit <- setNames(toupper(trimws(riaz_soft$visit_use)), riaz_soft$title)
riaz_cols <- colnames(riaz_mat)
is_pre <- grepl("_Pre_", riaz_cols) | grepl("^PRE$", unname(title_to_visit[riaz_cols]), ignore.case = TRUE)
riaz_mat <- riaz_mat[, riaz_cols[is_pre], drop = FALSE]
riaz_resp_raw <- unname(title_to_resp[colnames(riaz_mat)])
riaz_resp <- ifelse(
  riaz_resp_raw %in% c("PRCR", "CR", "PR"),
  ifelse(riaz_resp_raw == "PRCR", "PR", riaz_resp_raw),
  ifelse(riaz_resp_raw %in% c("PD", "SD"), riaz_resp_raw, NA_character_)
)
riaz_resp[riaz_resp_raw %in% c("UNK", "NA", "")] <- NA_character_
riaz_meta <- data.frame(
  sample_id = colnames(riaz_mat), patient_id = sub("_.*$", "", colnames(riaz_mat)),
  response_label = riaz_resp, cancer = "SKCM", treatment = "anti-PD1", timing = "pre",
  stringsAsFactors = FALSE
)
riaz_meta <- riaz_meta[!is.na(riaz_meta$response_label), , drop = FALSE]
riaz_mat <- riaz_mat[, riaz_meta$sample_id, drop = FALSE]
riaz_meta <- attach_survival_riaz_bms038(
  riaz_meta,
  file.path(cache_dir, "bms038_clinical_data.csv")
)
assert_survival_join(riaz_meta, colnames(riaz_mat), "riaz_2017", min_os_complete = 45L)
full_cohorts$riaz_2017 <- finalize_full_dataset(
  riaz_mat, riaz_meta,
  info = list(
    cohort = "riaz_2017", normalization = "FPKM", scale = "linear",
    treatment = "anti-PD1", endpoint_type = "RECIST", cancer_type = "melanoma",
    species = "human",
    survival_time_unit = "months",
    source = "GEO GSE91061; OS/PFS: riazn/bms038_analysis bms038_clinical_data.csv (OS_SOR 0=event)",
    license = "GEO open access; cite original publication",
    citation = "Riaz et al., Cell 2017", doi = "10.1016/j.cell.2017.09.028",
    annotation_version = ""
  ),
  protein_coding_symbols = protein_coding_symbols,
  must_keep_genes = must_keep_genes
)

# --- Gide ---
message("=== Full transcriptome: gide_2019 ===")
gide_df <- utils::read.delim(file.path(cache_dir, "gide_normalized_counts.txt"), check.names = FALSE, stringsAsFactors = FALSE)
gide_sample_cols <- setdiff(colnames(gide_df), c("ID", "Gene", "Description"))
gide_pre_cols <- gide_sample_cols[grepl("_PRE$", gide_sample_cols)]
gide_mat <- as.matrix(gide_df[, gide_pre_cols, drop = FALSE]); storage.mode(gide_mat) <- "double"
rownames(gide_mat) <- toupper(as.character(gide_df[["Gene"]]))
gide_mat <- collapse_to_symbols(gide_mat, rownames(gide_mat))
ena <- utils::read.delim(file.path(cache_dir, "gide_ena.tsv"), stringsAsFactors = FALSE)
alias_to_err <- setNames(as.character(ena$run_accession), as.character(ena$sample_alias))
gide_cli <- utils::read.csv(file.path(cache_dir, "mel_gide19_cli_data.csv"), row.names = 1, check.names = FALSE)
gide_cli_pre <- gide_cli[gide_cli$treatment == "pre", , drop = FALSE]
gide_err <- unname(alias_to_err[colnames(gide_mat)])
keep_g <- !is.na(gide_err) & gide_err %in% rownames(gide_cli_pre)
gide_mat <- gide_mat[, keep_g, drop = FALSE]; gide_err <- gide_err[keep_g]
stopifnot(all(grepl("^PD1_", colnames(gide_mat))))
gide_meta <- data.frame(
  sample_id = colnames(gide_mat),
  patient_id = sub("_PRE$", "", colnames(gide_mat)),
  response_label = map_binary_response(gide_cli_pre[gide_err, "response"]),
  cancer = "SKCM", treatment = "anti-PD1", timing = "pre",
  stringsAsFactors = FALSE
)
gide_meta <- gide_meta[!is.na(gide_meta$response_label), , drop = FALSE]
gide_mat <- gide_mat[, gide_meta$sample_id, drop = FALSE]
gide_err_keep <- unname(alias_to_err[gide_meta$sample_id])
gide_meta <- attach_survival_gide_liulab(
  gide_meta,
  file.path(cache_dir, "gide_2019_liulab_clinic.csv"),
  err_accessions = gide_err_keep
)
assert_survival_join(gide_meta, colnames(gide_mat), "gide_2019", min_os_complete = 40L)
full_cohorts$gide_2019 <- finalize_full_dataset(
  gide_mat, gide_meta,
  info = list(
    cohort = "gide_2019", normalization = "normalized_counts", scale = "linear",
    treatment = "anti-PD1", endpoint_type = "RECIST", cancer_type = "melanoma",
    species = "human",
    survival_time_unit = "months",
    source = "GitHub miabioinformatics/Gide_Quek_CancerCell2019; klinik: xmuyulab + ENA PRJEB23709; OS/PFS: Liulab Gide$clinic",
    license = "ENA PRJEB23709 / original publication; research use",
    citation = "Gide et al., Cancer Cell 2019", doi = "10.1016/j.ccell.2019.01.006",
    annotation_version = ""
  ),
  protein_coding_symbols = protein_coding_symbols,
  must_keep_genes = must_keep_genes
)

# --- New Zenodo v2 cohorts (not in packaged datasets_ici) ---
full_cohorts$imvigor210_2018 <- build_imvigor210_2018(
  cache_dir = cache_dir,
  protein_coding_symbols = protein_coding_symbols,
  must_keep_genes = must_keep_genes
)
full_cohorts$braun_2020 <- build_braun_2020(
  cache_dir = cache_dir,
  protein_coding_symbols = protein_coding_symbols,
  must_keep_genes = must_keep_genes
)
full_cohorts$liu_2019 <- build_liu_2019(
  cache_dir = cache_dir,
  protein_coding_symbols = protein_coding_symbols,
  must_keep_genes = must_keep_genes,
  van_allen_patient_ids = full_cohorts$van_allen_2015$sample_meta$patient_id
)

# ---------------------------------------------------------------------------
# Validate, write RDS, checksums, YAML snippets
# ---------------------------------------------------------------------------
packaged_ids <- names(datasets_ici_pkg)
if (requireNamespace("SigBenchR", quietly = TRUE)) {
  for (nm in names(full_cohorts)) {
    SigBenchR::validate_dataset(full_cohorts[[nm]], name = nm)
  }
}

manifest <- list(
  generated_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  n_cohorts = length(full_cohorts),
  gene_gate = c(N_GENES_MIN, N_GENES_MAX),
  cohorts = list()
)
reg_blocks <- list()
surv_rows <- list()

for (nm in names(full_cohorts)) {
  ds <- full_cohorts[[nm]]
  if (nm %in% packaged_ids) {
    assert_compatible_with_packaged(
      ds,
      datasets_ici_pkg[[nm]],
      nm,
      protein_coding_symbols = protein_coding_symbols,
      must_keep_genes = must_keep_genes
    )
  } else {
    assert_gene_gate(ds, nm)
  }
  assert_survival_join(ds$sample_meta, colnames(ds$expr), nm, require_os = TRUE)
  stopifnot(identical(ds$info$survival_time_unit, "months"))
  cov <- survival_coverage_summary(ds$sample_meta, nm)
  surv_rows[[nm]] <- cov

  dest <- file.path(out_dir, paste0(nm, "_full_transcriptome.rds"))
  saveRDS(ds, file = dest, compress = "xz")
  md5 <- unname(tools::md5sum(dest))
  sha <- digest::digest(file = dest, algo = "sha256")
  sz <- file.info(dest)$size
  message(sprintf(
    "%s: genes=%d samples=%d OS=%d/%d (events=%d) PFS=%d/%d (events=%d) size=%.2f MB md5=%s",
    nm, nrow(ds$expr), ncol(ds$expr),
    cov$n_os, cov$n, cov$n_os_events,
    cov$n_pfs, cov$n, cov$n_pfs_events,
    sz / 1024^2, md5
  ))
  manifest$cohorts[[nm]] <- list(
    file = basename(dest),
    n_genes = as.integer(nrow(ds$expr)),
    n_samples = as.integer(ncol(ds$expr)),
    n_os = as.integer(cov$n_os),
    n_os_events = as.integer(cov$n_os_events),
    n_pfs = as.integer(cov$n_pfs),
    n_pfs_events = as.integer(cov$n_pfs_events),
    cancer_type = as.character(ds$info$cancer_type)[1],
    treatment = as.character(ds$info$treatment)[1],
    scale = as.character(ds$info$scale)[1],
    normalization = as.character(ds$info$normalization)[1],
    bytes = as.integer(sz),
    md5 = md5,
    sha256 = sha,
    gene_universe = ds$info$gene_universe,
    annotation_version = ds$info$annotation_version,
    doi_source = ds$info$doi,
    url = "",
    zenodo_doi = ""
  )
  reg_blocks[[nm]] <- list(
    tier = "full_transcriptome",
    n_samples = as.integer(ncol(ds$expr)),
    n_genes = as.integer(nrow(ds$expr)),
    n_os = as.integer(cov$n_os),
    n_os_events = as.integer(cov$n_os_events),
    n_pfs = as.integer(cov$n_pfs),
    n_pfs_events = as.integer(cov$n_pfs_events),
    gene_universe = "HGNC_protein_coding",
    annotation_version = as.character(ds$info$annotation_version)[1],
    cancer_type = as.character(ds$info$cancer_type)[1],
    treatment = as.character(ds$info$treatment)[1],
    url = "",
    doi = "",
    md5 = md5,
    sha256 = sha,
    bytes = as.integer(sz),
    citation = as.character(ds$info$citation)[1],
    license_note = as.character(ds$info$license)[1]
  )
}

yaml::write_yaml(manifest, file.path(out_dir, "release_manifest.yml"))
yaml::write_yaml(list(full_transcriptome_blocks = reg_blocks), file.path(out_dir, "cohort_registry_full_blocks.yml"))
utils::write.csv(
  do.call(rbind, surv_rows),
  file = file.path(out_dir, "survival_coverage_summary.csv"),
  row.names = FALSE
)

# Document Liu ↔ Van Allen patient-ID overlap note next to artifacts
liu_note <- full_cohorts$liu_2019$info$overlap_van_allen_2015_note
writeLines(
  c(
    "# Liu 2019 ↔ Van Allen 2015 patient overlap",
    "",
    as.character(liu_note)[1],
    "",
    paste0("overlap_n=", full_cohorts$liu_2019$info$overlap_van_allen_2015_n),
    paste0("overlap_ids=", full_cohorts$liu_2019$info$overlap_van_allen_2015_ids)
  ),
  con = file.path(out_dir, "liu_2019_van_allen_overlap.txt")
)

message("Wrote artifacts under ", normalizePath(out_dir))
message("Next: upload *.rds to Zenodo, then paste url/doi into inst/extdata/cohort_registry.yml full_transcriptome blocks (Faz 3).")
