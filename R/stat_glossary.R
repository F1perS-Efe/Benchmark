#' Statistical glossary entries for Shiny / HTML progressive disclosure
#'
#' Returns short plain-language explanations for common SigBenchR metrics.
#' Prefers definitions from `interpretation_rules.yml` when available.
#'
#' @param term Optional single term key (e.g. `"REML_HKSJ"`, `"I2"`). `NULL`
#'   returns the full named character vector.
#' @param rules_path Optional custom rules YAML path.
#'
#' @return Named character vector of glossary entries, or a length-1 character
#'   when `term` is supplied (empty string if unknown).
#' @export
stat_glossary <- function(term = NULL, rules_path = NULL) {
  defaults <- c(
    REML_HKSJ = "Logit-AUC random-effects meta-analysis (REML) with Hartung-Knapp-Sidik-Jonkman (HKSJ) confidence intervals; exploratory when k is small.",
    I2 = "I-squared on the logit-AUC scale: share of between-cohort variance beyond chance; high values urge stratified interpretation.",
    DeLong = "DeLong test compares paired ROC-AUCs on the same samples without silent direction flipping.",
    LRT = "Likelihood-ratio test asking whether the signature adds fit beyond an infiltration-only logistic model.",
    SD_policy = "How Stable Disease (SD) labels are coded: exclude, count as non-responder (ORR), or count as responder (DCR).",
    LOO_delta_AUC = "Leave-one-out delta-AUC: full signature AUC minus AUC after dropping one gene; positive values mark driver genes.",
    null_p_adj_bh = "Benjamini-Hochberg FDR for the random-gene null permutation p-value within scoring method."
  )
  rules <- tryCatch(load_interpretation_rules(rules_path), error = function(e) NULL)
  if (is.list(rules) && is.list(rules$glossary) && length(rules$glossary) > 0L) {
    g <- unlist(rules$glossary, use.names = TRUE)
    g <- g[nzchar(as.character(g))]
    if (length(g) > 0L) {
      defaults[names(g)] <- as.character(g)
    }
  }
  if (is.null(term) || !nzchar(as.character(term)[1])) {
    return(defaults)
  }
  key <- as.character(term)[1]
  if (key %in% names(defaults)) {
    unname(defaults[[key]])
  } else {
    ""
  }
}

#' Prefer YAML primary scoring method when present in a method vector
#'
#' @param methods Character vector of scoring methods.
#' @param primary Preferred method (default `"zscore"`).
#' @return A single method name, or `character(0)` if `methods` is empty.
#' @export
prefer_primary_method <- function(methods, primary = "zscore") {
  methods <- as.character(methods)
  methods <- methods[!is.na(methods) & nzchar(methods)]
  if (length(methods) < 1L) {
    return(character(0))
  }
  primary <- as.character(primary)[1]
  if (!is.na(primary) && nzchar(primary) && primary %in% methods) {
    primary
  } else {
    methods[1]
  }
}

#' Aggregate skipped benchmark rows into a compact summary table
#'
#' @param results `run_benchmark()` output `data.frame`.
#' @return `data.frame` with `skip_reason`, `n_rows`, `datasets`, `signatures`.
#' @export
summarize_skip_reasons <- function(results) {
  empty <- data.frame(
    skip_reason = character(),
    n_rows = integer(),
    datasets = character(),
    signatures = character(),
    stringsAsFactors = FALSE
  )
  if (!is.data.frame(results) || nrow(results) == 0L) {
    return(empty)
  }
  if (!("skipped" %in% names(results))) {
    return(empty)
  }
  sk <- results[results$skipped %in% TRUE, , drop = FALSE]
  if (nrow(sk) == 0L) {
    return(empty)
  }
  reason <- if ("skip_reason" %in% names(sk)) {
    as.character(sk$skip_reason)
  } else {
    rep("Skipped (reason unavailable)", nrow(sk))
  }
  reason[is.na(reason) | !nzchar(reason)] <- "Skipped (reason unavailable)"
  split_idx <- split(seq_len(nrow(sk)), reason)
  rows <- lapply(names(split_idx), function(rsn) {
    idx <- split_idx[[rsn]]
    ds <- if ("dataset" %in% names(sk)) unique(as.character(sk$dataset[idx])) else character(0)
    sg <- if ("signature" %in% names(sk)) unique(as.character(sk$signature[idx])) else character(0)
    data.frame(
      skip_reason = rsn,
      n_rows = as.integer(length(idx)),
      datasets = paste(ds, collapse = ", "),
      signatures = paste(sg, collapse = ", "),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out <- out[order(-out$n_rows, out$skip_reason), , drop = FALSE]
  rownames(out) <- NULL
  out
}
