# Constants of the published ESTIMATE-score-to-purity transform.
.estimate_cos_intercept <- 0.6049872018
.estimate_cos_slope <- 0.0001467884

.purity_axis_name <- "Tumor_Purity"

.estimate_gene_cache <- new.env(parent = emptyenv())

#' ESTIMATE gene lists shipped with the package
#'
#' @return List with `stromal`, `immune` and `common` (which includes both sets).
#' @noRd
.estimate_gene_lists <- function() {
  if (is.null(.estimate_gene_cache$lists)) {
    path <- system.file("extdata", "estimate_genes.tsv", package = "SigBenchR")
    if (!nzchar(path)) {
      stop("ESTIMATE gene list not found (extdata/estimate_genes.tsv).", call. = FALSE)
    }
    tab <- utils::read.delim(
      path, colClasses = "character", quote = "", comment.char = "", na.strings = ""
    )
    .estimate_gene_cache$lists <- list(
      stromal = tab$symbol[tab$set == "stromal"],
      immune = tab$symbol[tab$set == "immune"],
      common = tab$symbol
    )
  }
  .estimate_gene_cache$lists
}

#' Single-sample enrichment score on the ESTIMATE scale
#'
#' Within-sample ranks are scaled to 10000 / N; hits are weighted by
#' rank^0.25 and the score is the sum of the running hit-minus-miss difference.
#' The value scales with N, so it is comparable to published scores only on the
#' common-gene universe.
#'
#' @noRd
.estimate_ssgsea <- function(mat, hit_list, alpha = 0.25) {
  n <- nrow(mat)
  out <- vapply(seq_len(ncol(mat)), function(j) {
    r <- rank(mat[, j], ties.method = "average") * 10000 / n
    ord <- order(r, decreasing = TRUE)
    w <- r[ord]^alpha
    vapply(hit_list, function(hit) {
      h <- hit[ord]
      sum(cumsum(w * h) / sum(w[h]) - cumsum(!h) / sum(!h))
    }, numeric(1))
  }, numeric(length(hit_list)))
  matrix(out, nrow = length(hit_list), dimnames = list(names(hit_list), colnames(mat)))
}

#' Detect gene-centred matrices, where within-sample ranks are meaningless
#'
#' In raw or log expression, gene means differ far more than a gene varies
#' between samples. After centring or z-scoring the gene means collapse to 0.
#'
#' @noRd
.is_gene_centred <- function(mat) {
  if (ncol(mat) < 3L || nrow(mat) < 3L) {
    return(FALSE)
  }
  mu <- rowMeans(mat)
  gene_sd <- sqrt(rowSums((mat - mu)^2) / (ncol(mat) - 1L))
  typical_sd <- stats::median(gene_sd)
  is.finite(typical_sd) && typical_sd > 0 && stats::sd(mu) < 0.5 * typical_sd
}

#' Estimate relative tumor purity from expression (ESTIMATE)
#'
#' Computes ESTIMATE stromal, immune and combined scores (Yoshihara et al.
#' 2013) with a base-R implementation of the original single-sample scoring.
#' Genes are first restricted to the ESTIMATE common-gene universe (10391
#' symbols), because the score scales with the number of ranked genes.
#'
#' @section Relative and absolute purity:
#' `purity_score` is `-estimate_score`: higher means relatively purer. It is
#' the value used by all SigBenchR models. It is **not** a fraction, and should
#' be compared within a cohort only.
#'
#' `purity_affy_calibrated` applies the published transform
#' `cos(0.6049872018 + 0.0001467884 * estimate_score)`. That transform was
#' fitted on Affymetrix arrays and is uncalibrated for RNA-seq, so treat it as
#' descriptive there. A value inside \[0, 1\] does not show that it is correct.
#' It is `NA` when fewer than `min_common_coverage` of the common genes are
#' present, or when the score lies outside the range where the transform is
#' monotone and non-negative.
#'
#' @section Limitations:
#' The estimate is derived from the same RNA as the signatures and contains an
#' immune score, so it is not an independent measurement of tumor content.
#' Scores need within-sample gene ranks: gene-centred or z-scored matrices are
#' rejected. Genes with any missing value are dropped for the whole matrix.
#'
#' @param expr Gene x sample numeric matrix with HGNC symbols as row names,
#'   linear or log scale.
#' @param min_coverage Gene-set coverage (0-1) at or above which `status` is
#'   `"ok"`. Default `0.70`.
#' @param invalid_coverage Coverage below which scores are `NA`. Default `0.20`.
#'   The lower of the stromal and immune coverage is used.
#' @param min_common_coverage Common-gene coverage required for
#'   `purity_affy_calibrated`. Default `0.90`.
#'
#' @return List with `scores` (`data.frame`: `sample_id`, `stromal_score`,
#'   `immune_score`, `estimate_score`, `purity_score`,
#'   `purity_affy_calibrated`) and `diagnostics` (one-row `data.frame`:
#'   `status` = `"ok"`, `"low_power"` or `"invalid"`, `reason`,
#'   `stromal_coverage_pct`, `immune_coverage_pct`, `common_coverage_pct`,
#'   `n_common_genes`, `n_genes_dropped_na`).
#' @references Yoshihara K, et al. (2013) Nature Communications 4:2612.
#'   \doi{10.1038/ncomms3612}
#' @examples
#' data(datasets_ici, package = "SigBenchR")
#' # The bundled ~2.8k-gene subset lacks most ESTIMATE genes, so scores are NA
#' estimate_tumor_purity(datasets_ici$hugo_2016$expr)$diagnostics
#' @export
estimate_tumor_purity <- function(expr,
                                  min_coverage = 0.70,
                                  invalid_coverage = 0.20,
                                  min_common_coverage = 0.90) {
  .cohort_cached(
    "purity", list(expr, min_coverage, invalid_coverage, min_common_coverage),
    .estimate_tumor_purity(expr, min_coverage, invalid_coverage, min_common_coverage)
  )
}

.estimate_tumor_purity <- function(expr, min_coverage, invalid_coverage, min_common_coverage) {
  if (!is.matrix(expr)) {
    expr <- as.matrix(expr)
  }
  if (!is.numeric(expr) || is.null(rownames(expr)) || ncol(expr) < 1L) {
    stop("`expr` must be a numeric gene x sample matrix with gene symbols as row names.", call. = FALSE)
  }
  if (anyDuplicated(toupper(rownames(expr))) > 0L) {
    expr <- collapse_duplicate_genes(expr)
  }
  lists <- .estimate_gene_lists()
  mat <- expr[toupper(rownames(expr)) %in% lists$common, , drop = FALSE]
  complete <- rowSums(!is.finite(mat)) == 0L
  n_dropped <- sum(!complete)
  mat <- mat[complete, , drop = FALSE]
  genes <- toupper(rownames(mat))
  hits <- list(stromal = genes %in% lists$stromal, immune = genes %in% lists$immune)

  cov_s <- 100 * sum(hits$stromal) / length(lists$stromal)
  cov_i <- 100 * sum(hits$immune) / length(lists$immune)
  cov_c <- 100 * length(genes) / length(lists$common)
  status <- .classify_coverage(
    min(cov_s, cov_i), ok_threshold = min_coverage, invalid_threshold = invalid_coverage
  )$coverage_status
  reason <- NA_character_
  if (sum(hits$stromal) == 0L || sum(hits$immune) == 0L) {
    status <- "invalid"
  }
  if (identical(status, "invalid")) {
    reason <- sprintf(
      "insufficient ESTIMATE gene coverage (stromal %.0f%%, immune %.0f%%)", cov_s, cov_i
    )
  } else if (all(hits$stromal | hits$immune)) {
    status <- "invalid"
    reason <- "no background genes outside the ESTIMATE gene sets"
  } else if (.is_gene_centred(mat)) {
    status <- "invalid"
    reason <- "gene means do not differ (gene-centred or z-scored matrix); within-sample ranks are not meaningful"
  }

  n <- ncol(expr)
  stromal <- immune <- calibrated <- rep(NA_real_, n)
  if (!identical(status, "invalid")) {
    es <- .estimate_ssgsea(mat, hits)
    stromal <- unname(es["stromal", ])
    immune <- unname(es["immune", ])
    if (cov_c >= 100 * min_common_coverage) {
      angle <- .estimate_cos_intercept + .estimate_cos_slope * (stromal + immune)
      valid <- angle >= 0 & angle <= pi / 2
      calibrated[valid] <- cos(angle[valid])
    }
  }
  est <- stromal + immune
  list(
    scores = data.frame(
      sample_id = if (is.null(colnames(expr))) as.character(seq_len(n)) else colnames(expr),
      stromal_score = stromal,
      immune_score = immune,
      estimate_score = est,
      purity_score = -est,
      purity_affy_calibrated = calibrated,
      stringsAsFactors = FALSE
    ),
    diagnostics = data.frame(
      status = status,
      reason = reason,
      stromal_coverage_pct = cov_s,
      immune_coverage_pct = cov_i,
      common_coverage_pct = cov_c,
      n_common_genes = length(genes),
      n_genes_dropped_na = as.integer(n_dropped),
      stringsAsFactors = FALSE
    )
  )
}

#' Purity scores and response AUC for one prepared cohort
#'
#' `auc` uses a fixed orientation: above 0.5 means responders are relatively
#' purer, below 0.5 relatively less pure.
#'
#' @noRd
.cohort_purity <- function(expr, y = NULL, min_coverage = 0.70, invalid_coverage = 0.20) {
  res <- estimate_tumor_purity(
    expr, min_coverage = min_coverage, invalid_coverage = invalid_coverage
  )
  score <- stats::setNames(res$scores$purity_score, res$scores$sample_id)
  out <- list(
    score = score, diagnostics = res$diagnostics,
    auc = NA_real_, auc_ci_low = NA_real_, auc_ci_high = NA_real_
  )
  if (!is.null(y) && !identical(res$diagnostics$status, "invalid")) {
    ids <- intersect(names(score), names(y))
    ids <- ids[is.finite(score[ids]) & !is.na(y[ids])]
    roc <- if (length(unique(y[ids])) == 2L) {
      tryCatch(
        suppressWarnings(roc_auc(score[ids], y[ids], direction = "<")),
        error = function(e) NULL
      )
    }
    if (!is.null(roc)) {
      out$auc <- roc$auc
      out$auc_ci_low <- roc$auc_ci_low
      out$auc_ci_high <- roc$auc_ci_high
    }
  }
  out
}

#' Number of signature genes that are also ESTIMATE stromal / immune genes
#'
#' @noRd
.n_genes_in_purity_sets <- function(sig) {
  lists <- .estimate_gene_lists()
  sum(.extract_sig_genes_upper(sig) %in% c(lists$stromal, lists$immune))
}

#' Purity columns of a `run_benchmark()` row
#'
#' @param purity `.cohort_purity()` result, or `NULL` when not computed.
#' @noRd
.purity_benchmark_cols <- function(purity) {
  diag <- purity$diagnostics
  pick <- function(x, default) if (is.null(x)) default else x
  list(
    purity_auc = pick(purity$auc, NA_real_),
    purity_auc_ci_low = pick(purity$auc_ci_low, NA_real_),
    purity_auc_ci_high = pick(purity$auc_ci_high, NA_real_),
    purity_cor = NA_real_,
    purity_stromal_coverage_pct = pick(diag$stromal_coverage_pct, NA_real_),
    purity_immune_coverage_pct = pick(diag$immune_coverage_pct, NA_real_),
    purity_status = pick(diag$status, NA_character_)
  )
}
