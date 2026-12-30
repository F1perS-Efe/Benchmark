#' Soft missingness summary for expression matrices
#'
#' Reports per-cohort fractions of non-finite expression values without failing
#' validation. Intended for UI / report honesty alerts.
#'
#' @param datasets Named list of SigBenchR datasets.
#' @param threshold Fraction above which a cohort is flagged (default `0.05`).
#'
#' @return `data.frame` with `cohort`, `na_fraction`, `flagged`.
#' @export
summarize_expression_missingness <- function(datasets, threshold = 0.05) {
  empty <- data.frame(
    cohort = character(),
    na_fraction = numeric(),
    flagged = logical(),
    stringsAsFactors = FALSE
  )
  if (!is.list(datasets) || length(datasets) == 0L) {
    return(empty)
  }
  threshold <- as.numeric(threshold)[1]
  if (!is.finite(threshold) || threshold < 0) {
    threshold <- 0.05
  }
  nms <- names(datasets)
  if (is.null(nms) || any(!nzchar(nms))) {
    nms <- paste0("dataset_", seq_along(datasets))
  }
  rows <- lapply(seq_along(datasets), function(i) {
    ds <- datasets[[i]]
    expr <- if (is.list(ds) && !is.null(ds$expr)) ds$expr else NULL
    frac <- if (is.matrix(expr) || is.data.frame(expr)) {
      v <- as.numeric(as.matrix(expr))
      if (length(v) == 0L) {
        NA_real_
      } else {
        mean(!is.finite(v))
      }
    } else {
      NA_real_
    }
    data.frame(
      cohort = nms[i],
      na_fraction = as.numeric(frac),
      flagged = is.finite(frac) && frac > threshold,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Named cohort choices for Shiny / UI labels
#'
#' Builds `checkboxGroupInput` / `selectInput` choices from the cohort registry
#' so users see cancer type, treatment, endpoint, and sample size alongside IDs.
#'
#' @param registry_path Optional custom registry YAML path. `NULL` uses the
#'   bundled registry via [list_cohort_registry()].
#'
#' @return Named character vector: names are display labels, values are
#'   `cohort_id`s.
#' @export
format_cohort_choice_labels <- function(registry_path = NULL) {
  tbl <- list_cohort_registry(registry_path)
  if (!is.data.frame(tbl) || nrow(tbl) == 0L) {
    return(character(0))
  }
  cache_st <- tryCatch(
    cohort_cache_status(registry_path),
    error = function(e) NULL
  )
  labels <- vapply(seq_len(nrow(tbl)), function(i) {
    bits <- character(0)
    if (nzchar(tbl$cancer_type[i])) {
      bits <- c(bits, tbl$cancer_type[i])
    }
    if (nzchar(tbl$treatment[i])) {
      bits <- c(bits, tbl$treatment[i])
    }
    if (nzchar(tbl$endpoint_type[i])) {
      bits <- c(bits, gsub("_", " ", tbl$endpoint_type[i], fixed = TRUE))
    }
    if (is.finite(tbl$n_samples[i])) {
      bits <- c(bits, paste0("n=", as.integer(tbl$n_samples[i])))
    }
    n_genes_badge <- as.integer(tbl$n_genes[i])
    is_sub <- TRUE
    if (is.data.frame(cache_st)) {
      j <- match(tbl$cohort_id[i], cache_st$cohort_id)
      if (!is.na(j) && isTRUE(cache_st$cached[j])) {
        is_sub <- FALSE
        if (is.finite(cache_st$n_genes_full[j])) {
          n_genes_badge <- as.integer(cache_st$n_genes_full[j])
        }
      }
    }
    bits <- c(bits, .format_gene_background_badge(n_genes_badge, is_subset = is_sub))
    if (length(bits) == 0L) {
      tbl$cohort_id[i]
    } else {
      paste0(tbl$cohort_id[i], " - ", paste(bits, collapse = ", "))
    }
  }, character(1))
  stats::setNames(as.character(tbl$cohort_id), labels)
}

#' Named built-in signature choices for Shiny labels
#'
#' Keeps checkbox values as signature IDs while showing a short category cue
#' (literature vs negative control; weighted when coefficients exist).
#'
#' @param include_controls,catalog Passed to [get_builtin_signatures()].
#'
#' @return Named character vector: names are display labels, values are
#'   signature IDs.
#' @export
format_signature_choice_labels <- function(include_controls = TRUE,
                                           catalog = c("core", "extended")) {
  sigs <- get_builtin_signatures(include_controls = include_controls, catalog = match.arg(catalog))
  if (length(sigs) == 0L) {
    return(character(0))
  }
  labels <- vapply(names(sigs), function(nm) {
    sig <- sigs[[nm]]
    catg <- if (!is.null(sig$category) && nzchar(as.character(sig$category)[1])) {
      as.character(sig$category)[1]
    } else {
      "signature"
    }
    cue <- if (identical(catg, "negative_control")) {
      "negative control"
    } else if (identical(catg, "positive_control")) {
      "positive control"
    } else if (identical(catg, "curated_axis")) {
      "curated axis"
    } else {
      "literature"
    }
    weighted <- !is.null(sig$weights) && length(sig$weights) > 0L
    if (isTRUE(weighted)) {
      cue <- paste0(cue, ", weighted")
    }
    paste0(nm, " (", cue, ")")
  }, character(1))
  stats::setNames(names(sigs), labels)
}

#' Compact biology + limitation lines for selected signatures
#'
#' @param signature_names Character vector of built-in signature IDs.
#' @param include_controls Whether to search control definitions too.
#' @param max_limitation_chars Truncate long limitation strings for UI calm.
#'
#' @return Character vector of plain-English lines (may be length 0).
#' @export
format_signature_context_lines <- function(signature_names,
                                           include_controls = TRUE,
                                           max_limitation_chars = 180L) {
  signature_names <- unique(as.character(signature_names))
  signature_names <- signature_names[!is.na(signature_names) & nzchar(signature_names)]
  if (length(signature_names) == 0L) {
    return(character(0))
  }
  sigs <- get_builtin_signatures(include_controls = include_controls, catalog = "extended")
  max_limitation_chars <- as.integer(max_limitation_chars)[1]
  if (!is.finite(max_limitation_chars) || max_limitation_chars < 40L) {
    max_limitation_chars <- 180L
  }
  out <- character(0)
  for (nm in signature_names) {
    if (!nm %in% names(sigs)) {
      next
    }
    sig <- sigs[[nm]]
    bio <- if (!is.null(sig$biological_interpretation)) {
      as.character(sig$biological_interpretation)[1]
    } else {
      ""
    }
    lim <- if (!is.null(sig$known_limitations)) {
      as.character(sig$known_limitations)[1]
    } else {
      ""
    }
    if (!nzchar(bio) && !nzchar(lim)) {
      next
    }
    if (nzchar(lim) && nchar(lim) > max_limitation_chars) {
      lim <- paste0(substr(lim, 1L, max_limitation_chars - 1L), "...")
    }
    line <- if (nzchar(bio) && nzchar(lim)) {
      paste0(nm, ": ", bio, " Limitation: ", lim)
    } else if (nzchar(bio)) {
      paste0(nm, ": ", bio)
    } else {
      paste0(nm, " limitation: ", lim)
    }
    out <- c(out, line)
  }
  out
}

#' Plain-language narrative for a completed benchmark run
#'
#' Builds two short English paragraphs describing what was run and what the
#' current decision layer highlights. Designed for Shiny KPI strip and HTML
#' Tier-1 executive summary without dumping jargon.
#'
#' @param results `run_benchmark()` output `data.frame`.
#' @param params_list Optional run parameter list (methods, null flags, seed, ...).
#' @param best_signature Optional one-row best-signature card/`data.frame`.
#' @param signature_cards Optional `tier1$signature_cards` `data.frame`.
#' @param registry_path Optional cohort registry path for clinical context.
#'
#' @return Named list with `paragraphs` (length 1-2 character) and `text`
#'   (paragraphs joined by blank lines).
#' @export
format_run_narrative <- function(results,
                                 params_list = list(),
                                 best_signature = NULL,
                                 signature_cards = NULL,
                                 registry_path = NULL) {
  if (is.null(params_list)) {
    params_list <- list()
  }
  empty <- list(paragraphs = character(0), text = "")
  if (!is.data.frame(results) || nrow(results) == 0L) {
    return(empty)
  }

  sigs <- if ("signature" %in% names(results)) {
    unique(as.character(results$signature))
  } else {
    character(0)
  }
  sigs <- sigs[!is.na(sigs) & nzchar(sigs)]
  cohorts <- if ("dataset" %in% names(results)) {
    unique(as.character(results$dataset))
  } else {
    character(0)
  }
  cohorts <- cohorts[!is.na(cohorts) & nzchar(cohorts)]

  methods <- if (!is.null(params_list$methods) && length(params_list$methods) > 0L) {
    as.character(params_list$methods)
  } else if ("method" %in% names(results)) {
    unique(as.character(results$method))
  } else {
    character(0)
  }
  methods <- methods[!is.na(methods) & nzchar(methods)]

  active_method <- if (!is.null(params_list$heatmap_method) &&
                       nzchar(as.character(params_list$heatmap_method)[1])) {
    as.character(params_list$heatmap_method)[1]
  } else {
    prefer_primary_method(methods, primary = "zscore")
  }
  if (length(active_method) < 1L || !nzchar(active_method)) {
    active_method <- if (length(methods) >= 1L) methods[1] else "zscore"
  }

  null_on <- isTRUE(params_list$compute_null)
  pr_on <- isTRUE(params_list$compute_pr)

  cohort_bits <- .narrative_cohort_bits(cohorts, results, registry_path)
  sig_list <- .narrative_short_list(sigs, max_items = 5L)
  method_list <- if (length(methods) == 0L) {
    active_method
  } else if (length(methods) == 1L) {
    methods[1]
  } else {
    paste0(paste(methods, collapse = ", "), " (primary report: ", active_method, ")")
  }

  p1 <- paste0(
    "This run compared ",
    length(sigs), " gene signature", if (length(sigs) == 1L) "" else "s",
    if (nzchar(sig_list)) paste0(" (", sig_list, ")") else "",
    " across ",
    length(cohorts), " ICI cohort", if (length(cohorts) == 1L) "" else "s",
    if (nzchar(cohort_bits$clause)) paste0(" ", cohort_bits$clause) else "",
    " using ", method_list, " scoring. ",
    "Null permutation was ", if (null_on) "ON" else "OFF",
    "; PR-AUC was ", if (pr_on) "ON" else "OFF", "."
  )
  if (nzchar(cohort_bits$caution)) {
    p1 <- paste(p1, cohort_bits$caution)
  }

  p2 <- .narrative_takeaway_paragraph(
    best_signature = best_signature,
    signature_cards = signature_cards,
    active_method = active_method
  )

  paragraphs <- c(p1, p2)
  paragraphs <- paragraphs[nzchar(paragraphs)]
  list(
    paragraphs = paragraphs,
    text = paste(paragraphs, collapse = "\n\n")
  )
}

#' @noRd
.narrative_short_list <- function(x, max_items = 5L) {
  x <- unique(as.character(x))
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0L) {
    return("")
  }
  max_items <- as.integer(max_items)[1]
  if (length(x) <= max_items) {
    return(paste(x, collapse = ", "))
  }
  paste0(
    paste(x[seq_len(max_items)], collapse = ", "),
    ", and ", length(x) - max_items, " more"
  )
}

#' @noRd
.narrative_cohort_bits <- function(cohorts, results, registry_path = NULL) {
  clause <- ""
  caution <- ""
  if (length(cohorts) == 0L) {
    return(list(clause = clause, caution = caution))
  }

  reg <- tryCatch(list_cohort_registry(registry_path), error = function(e) NULL)
  tx <- character(0)
  ep <- character(0)
  cancer <- character(0)

  if (is.data.frame(reg) && nrow(reg) > 0L) {
    hit <- reg[reg$cohort_id %in% cohorts, , drop = FALSE]
    if (nrow(hit) > 0L) {
      tx <- unique(hit$treatment[nzchar(hit$treatment)])
      ep <- unique(hit$endpoint_type[nzchar(hit$endpoint_type)])
      cancer <- unique(hit$cancer_type[nzchar(hit$cancer_type)])
    }
  }
  if (length(tx) == 0L && is.data.frame(results) && "treatment" %in% names(results)) {
    tx <- unique(as.character(results$treatment[!is.na(results$treatment) & nzchar(as.character(results$treatment))]))
  }
  if (length(ep) == 0L && is.data.frame(results) && "endpoint_type" %in% names(results)) {
    ep <- unique(as.character(results$endpoint_type[!is.na(results$endpoint_type) & nzchar(as.character(results$endpoint_type))]))
  }

  pieces <- character(0)
  if (length(cancer) == 1L) {
    pieces <- c(pieces, paste0("in ", cancer[1]))
  } else if (length(cancer) > 1L) {
    pieces <- c(pieces, paste0("across ", paste(cancer, collapse = "/")))
  }
  if (length(tx) >= 1L) {
    pieces <- c(pieces, paste0("(", paste(tx, collapse = " + "), ")"))
  }
  if (length(ep) >= 1L) {
    ep_lab <- gsub("_", " ", ep, fixed = TRUE)
    pieces <- c(pieces, paste0("with ", paste(ep_lab, collapse = " / "), " endpoints"))
  }
  if (length(pieces) > 0L) {
    clause <- paste(pieces, collapse = " ")
  }

  if (length(tx) > 1L || length(ep) > 1L) {
    caution <- paste(
      "Treatments and/or response endpoints are mixed;",
      "read stratified summaries before trusting a single pooled AUC."
    )
  }
  list(clause = clause, caution = caution)
}

#' @noRd
.narrative_takeaway_paragraph <- function(best_signature,
                                          signature_cards,
                                          active_method) {
  best <- NULL
  if (is.data.frame(best_signature) && nrow(best_signature) > 0L) {
    best <- best_signature[1, , drop = FALSE]
  } else if (is.data.frame(signature_cards) && nrow(signature_cards) > 0L) {
    # Prefer first Strong/Moderate independent-looking card if best missing;
    # a positive control is a reference and never leads
    cand <- signature_cards[
      .control_role(signature_cards$signature) != "positive_control", , drop = FALSE
    ]
    if (nrow(cand) > 0L) best <- cand[1, , drop = FALSE]
  }
  if (is.null(best)) {
    return(paste(
      "No independent signature cleared the current decision rules for",
      paste0(active_method, "."),
      "Check coverage, independence flags, or expand the cohort set."
    ))
  }

  sig_nm <- as.character(best$signature[1])
  verdict <- if ("verdict_label" %in% names(best) && nzchar(as.character(best$verdict_label[1]))) {
    as.character(best$verdict_label[1])
  } else {
    "Unevaluable"
  }
  priority <- if ("priority_tier" %in% names(best) && nzchar(as.character(best$priority_tier[1]))) {
    as.character(best$priority_tier[1])
  } else {
    "Unevaluable"
  }
  k <- if ("k" %in% names(best) && is.finite(best$k[1])) {
    as.integer(best$k[1])
  } else {
    NA_integer_
  }
  auc_txt <- if ("auc_re" %in% names(best) && is.finite(best$auc_re[1])) {
    if ("auc_re_ci_low" %in% names(best) && "auc_re_ci_high" %in% names(best) &&
        is.finite(best$auc_re_ci_low[1]) && is.finite(best$auc_re_ci_high[1])) {
      sprintf(
        "%.3f (95%% CI %.3f-%.3f)",
        best$auc_re[1], best$auc_re_ci_low[1], best$auc_re_ci_high[1]
      )
    } else {
      sprintf("%.3f", best$auc_re[1])
    }
  } else {
    "unavailable"
  }

  het <- ""
  if ("i2_logit" %in% names(best) && is.finite(best$i2_logit[1])) {
    if (best$i2_logit[1] >= 50) {
      het <- sprintf(
        " Between-cohort heterogeneity is material (I2 logit = %.1f%%), so cohort-level plots matter as much as the pool.",
        best$i2_logit[1]
      )
    } else {
      het <- sprintf(" Logit-scale I2 is %.1f%%.", best$i2_logit[1])
    }
  }

  explor <- ""
  if (("exploratory_meta" %in% names(best) && isTRUE(best$exploratory_meta[1])) ||
      (!is.na(k) && k < 3L)) {
    explor <- " With fewer than three informative cohorts, treat the pooled estimate as exploratory."
  }

  paste0(
    "Among signatures in this snapshot, ", sig_nm,
    " currently leads for method ", active_method,
    " with pooled REML AUC ", auc_txt,
    if (!is.na(k)) paste0(" across k = ", k, " cohorts") else "",
    ". Verdict: ", verdict, "; priority band: ", priority, ".",
    het, explor
  )
}
