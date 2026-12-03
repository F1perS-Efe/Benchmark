#' Canonical gene-background size thresholds (single contract)
#'
#' Reads `gene_background.narrow_max_genes` / `full_min_genes` from
#' [load_interpretation_rules()] when available; otherwise defaults to
#' 10000 / 15000. All null, report, manifest, and UI classifiers should use
#' these helpers so labels stay consistent.
#'
#' @param rules_path Optional custom interpretation rules YAML.
#' @return Named list with integer `narrow_max` and `full_min`.
#' @keywords internal
#' @noRd
.gene_bg_thresholds <- function(rules_path = NULL) {
  rules <- tryCatch(
    load_interpretation_rules(rules_path),
    error = function(e) NULL
  )
  narrow_max <- 10000L
  full_min <- 15000L
  if (is.list(rules) && is.list(rules$gene_background)) {
    if (!is.null(rules$gene_background$narrow_max_genes)) {
      narrow_max <- as.integer(rules$gene_background$narrow_max_genes)[1]
    }
    if (!is.null(rules$gene_background$full_min_genes)) {
      full_min <- as.integer(rules$gene_background$full_min_genes)[1]
    }
  }
  if (!is.finite(narrow_max) || narrow_max < 1L) narrow_max <- 10000L
  if (!is.finite(full_min) || full_min < narrow_max) full_min <- 15000L
  list(narrow_max = as.integer(narrow_max), full_min = as.integer(full_min))
}

#' Classify null / report gene-background universe
#'
#' @param universe_size Number of genes in the scoring / null matrix.
#' @param partial_ortholog If `TRUE`, force `partial_ortholog_subset`.
#' @param is_subset Optional explicit subset flag (demo panel).
#' @param rules_path Optional rules YAML path.
#' @return Character scalar: `subsampled_panel_cohort`,
#'   `intermediate_gene_background`, `full_transcriptome`, or
#'   `partial_ortholog_subset`.
#' @keywords internal
#' @noRd
.classify_gene_background <- function(universe_size,
                                      partial_ortholog = FALSE,
                                      is_subset = NULL,
                                      rules_path = NULL) {
  if (isTRUE(partial_ortholog)) {
    return("partial_ortholog_subset")
  }
  thr <- .gene_bg_thresholds(rules_path)
  n <- suppressWarnings(as.integer(universe_size)[1])
  if (isTRUE(is_subset) || (!is.finite(n)) || n < thr$narrow_max) {
    return("subsampled_panel_cohort")
  }
  if (n >= thr$full_min) {
    return("full_transcriptome")
  }
  "intermediate_gene_background"
}

#' Whether a cohort gene count is treated as a demo / narrow panel
#'
#' @noRd
.is_narrow_gene_background <- function(n_genes, is_subset = NULL, rules_path = NULL) {
  thr <- .gene_bg_thresholds(rules_path)
  if (isTRUE(is_subset)) {
    return(TRUE)
  }
  n <- suppressWarnings(as.integer(n_genes)[1])
  is.finite(n) && n < thr$narrow_max
}
