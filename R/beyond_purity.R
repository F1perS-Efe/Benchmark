#' Test whether a signature adds predictive value beyond estimated tumor purity
#'
#' Compares two logistic models per cohort, using the same estimation, repeated
#' stratified cross-validation and decision gates as
#' [test_beyond_infiltration()]:
#' - Base model: `response ~ purity_z`
#' - Full model: `response ~ sig_z + purity_z`
#'
#' Purity is `purity_score` from [estimate_tumor_purity()]. It is computed from
#' one sample at a time and never sees response labels. Per-gene signature
#' scaling and the standardization of both predictors are learned in the
#' training fold only.
#'
#' @section What a positive result means:
#' `adds_independent_value` refers to purity **as estimated from RNA**, not to
#' true tumor content. ESTIMATE measures purity with error, and adjusting for
#' an error-prone confounder leaves residual confounding: a signature that only
#' tracks true purity can still pass. In a simulation with n = 100 and response
#' driven by true purity alone, the test was positive in about 24% of runs at a
#' measurement reliability of 0.80 and 66% at 0.54, against 2% when response
#' depended on the measured value. Larger cohorts make this worse. Confirm
#' important findings with DNA-based or pathology purity.
#'
#' The opposite error is also possible. ESTIMATE includes an immune score, so
#' adjusting an immune signature for it can remove genuine immune signal.
#' `n_sig_genes_in_purity_sets` counts shared genes.
#'
#' @section When the coefficient grows after adjustment:
#' `beta_attenuation` below 0 means the adjusted signature effect is larger
#' than the unadjusted one (suppression). Because `purity_score` is minus the
#' sum of the stromal and immune scores, an immune signature adjusted for it
#' acts partly as an immune-versus-stromal contrast. This was seen for the
#' built-in immune signatures in `imvigor210_2018` and `gide_2019`, where
#' purity alone did not predict response. Such a result is not explained by
#' purity, but it should not be read as a purity-free estimate of the
#' signature's own effect.
#'
#' @section Confounding status:
#' `purity_confounding_status` is one of
#' - `"independent_of_estimated_purity"`: `adds_independent_value` is `TRUE`.
#' - `"consistent_with_purity_confounding"`: the signature alone (in its
#'   declared direction) and purity alone are both associated with response at
#'   raw p < 0.05, the adjusted signature effect is not, and its coefficient
#'   shrank by at least `attenuation_threshold`.
#' - `"no_unadjusted_signal"`: the signature alone is not associated with
#'   response in its declared direction, so there is nothing to explain.
#' - `"inconclusive"`: everything else, including low EPV and failed models.
#'   Losing significance after adjustment is not by itself treated as evidence
#'   of confounding.
#'
#' @inheritParams test_beyond_infiltration
#' @param n_repeats Number of repeated stratified CV splits. Default `20L`;
#'   fewer than 20 valid repeats give `NA` interval limits. The interval
#'   describes variability across CV splits, not sampling uncertainty.
#' @param min_coverage,invalid_coverage ESTIMATE gene-set coverage limits, see
#'   [estimate_tumor_purity()]. Cohorts below `invalid_coverage` are skipped;
#'   cohorts below `min_coverage` can only be exploratory.
#' @param attenuation_threshold Minimum relative shrinkage of the signature
#'   coefficient for the confounding label. Default `0.50`.
#'
#' @return List with `per_cohort`, `summary` and `skipped_cohorts`
#'   (`data.frame`s). `per_cohort` includes `purity_auc` (purity alone;
#'   above 0.5 means responders are relatively purer), `auc_purity_only` and
#'   `auc_combined` (cross-validated), `delta_auc_purity` with
#'   `delta_auc_ci_low` / `delta_auc_ci_high`, `beta_unadjusted`,
#'   `beta_adjusted`, `beta_attenuation`, `lrt_p`, `lrt_p_adj_bh`,
#'   `r_with_purity`, `vif`, `analysis_status`, `adds_independent_value`,
#'   `exploratory_independent` and `purity_confounding_status`.
#' @seealso [estimate_tumor_purity()], [test_beyond_infiltration()]
#' @export
test_beyond_purity <- function(datasets,
                               signature,
                               method = "zscore",
                               sd_handling = "exclude",
                               direction = "<",
                               apply_log2 = TRUE,
                               min_genes = 2L,
                               n_folds = 5L,
                               n_repeats = 20L,
                               seed = 42L,
                               min_coverage = 0.70,
                               invalid_coverage = 0.20,
                               attenuation_threshold = 0.50) {
  if (is.null(names(datasets)) || any(!nzchar(names(datasets)))) {
    stop("`datasets` must be a named list.", call. = FALSE)
  }
  method <- match.arg(method, c("mean", "zscore", "median", "rank", "ss_rank"))
  sig <- .as_signature(signature)
  sig_dir <- .normalize_roc_direction(sig$direction, default = direction)
  eff_min_genes <- .resolve_min_genes(sig, default = min_genes)
  n_shared <- .n_genes_in_purity_sets(sig)

  rows <- list()
  skipped <- list()
  record_skip <- function(cohort, reason) {
    skipped[[length(skipped) + 1L]] <<- data.frame(
      cohort = cohort, reason = reason, stringsAsFactors = FALSE
    )
  }

  for (ds_name in names(datasets)) {
    prep <- tryCatch(
      .prepare_cohort(
        datasets[[ds_name]], name = ds_name, apply_log2 = apply_log2,
        sd_handling = sd_handling, filter_response = TRUE
      ),
      error = function(e) e
    )
    if (inherits(prep, "error")) {
      if (length(datasets) == 1L) {
        stop(conditionMessage(prep), call. = FALSE)
      }
      warning(
        "Skipping cohort '", ds_name, "' in test_beyond_purity(): ",
        conditionMessage(prep), call. = FALSE
      )
      record_skip(ds_name, paste0("preparation_failed: ", conditionMessage(prep)))
      next
    }
    expr <- prep$expr_kept
    y <- prep$y_kept

    purity <- .cohort_purity(expr, y, min_coverage, invalid_coverage)
    diag <- purity$diagnostics
    if (identical(diag$status, "invalid")) {
      record_skip(ds_name, paste0("purity_unavailable: ", diag$reason))
      next
    }
    scored <- score_signature(
      expr, genes = sig$genes, genes_up = sig$genes_up, genes_down = sig$genes_down,
      weights = sig$weights, method = method, min_genes = eff_min_genes
    )
    if (isTRUE(scored$skipped) || is.null(scored$scores)) {
      record_skip(ds_name, "signature_score_unavailable")
      next
    }

    ids <- Reduce(intersect, list(names(scored$scores), names(purity$score), names(y)))
    ids <- ids[is.finite(scored$scores[ids]) & is.finite(purity$score[ids]) & !is.na(y[ids])]
    if (length(ids) < 8L || length(unique(y[ids])) < 2L) {
      record_skip(ds_name, "too_few_finite_samples_or_single_class")
      next
    }
    x_sig <- orient_score(scored$scores[ids], direction = sig_dir)
    x_pur <- as.numeric(purity$score[ids])
    resp <- as.integer(y[ids])
    sds <- c(stats::sd(x_sig), stats::sd(x_pur))
    if (any(!is.finite(sds) | sds == 0)) {
      record_skip(ds_name, "zero_variance_signature_or_purity_score")
      next
    }

    # inf_score_z is the shared engine's name for the reference covariate
    df_glm <- data.frame(
      response = resp,
      sig_score_z = as.numeric(scale(x_sig)),
      inf_score_z = as.numeric(scale(x_pur))
    )
    fit <- .fit_beyond_glm(df_glm)
    if (is.null(fit)) {
      record_skip(ds_name, "glm_fit_failed")
      next
    }
    r_pur <- stats::cor(x_sig, x_pur)
    vif <- if (abs(r_pur) < 1 - 1e-12) 1 / (1 - r_pur^2) else Inf
    epv <- min(sum(resp == 1L), sum(resp == 0L)) / 2
    single_sig <- .single_predictor_logit(df_glm$sig_score_z, resp)
    single_pur <- .single_predictor_logit(df_glm$inf_score_z, resp)

    cv <- .cv_glm_auc(
      df_glm = data.frame(response = resp, x_sig_raw = x_sig, x_inf_raw = x_pur),
      n_folds = as.integer(n_folds),
      n_repeats = as.integer(n_repeats),
      seed = seed,
      expr_sub = expr[, ids, drop = FALSE],
      sig = sig,
      sig_dir = sig_dir,
      inf_genes = NULL,
      method = method,
      eff_min_genes = eff_min_genes
    )

    rows[[length(rows) + 1L]] <- data.frame(
      cohort = ds_name,
      n = length(ids),
      n_pos = sum(resp == 1L),
      n_neg = sum(resp == 0L),
      epv = epv,
      low_epv = epv < 5,
      purity_auc = purity$auc,
      purity_auc_ci_low = purity$auc_ci_low,
      purity_auc_ci_high = purity$auc_ci_high,
      auc_purity_only = as.numeric(cv$auc_inf),
      auc_combined = as.numeric(cv$auc_comb),
      delta_auc_purity = as.numeric(cv$delta_auc),
      sd_delta_auc = as.numeric(cv$sd_delta_auc),
      delta_min = if (is.null(cv$delta_min)) NA_real_ else as.numeric(cv$delta_min),
      delta_max = if (is.null(cv$delta_max)) NA_real_ else as.numeric(cv$delta_max),
      delta_auc_ci_low = as.numeric(cv$delta_ci_low),
      delta_auc_ci_high = as.numeric(cv$delta_ci_high),
      beta_unadjusted = single_sig$beta,
      p_unadjusted = single_sig$p,
      p_purity = single_pur$p,
      beta_adjusted = as.numeric(fit$beta_adj),
      beta_attenuation = if (is.finite(single_sig$beta) && single_sig$beta != 0) {
        1 - as.numeric(fit$beta_adj) / single_sig$beta
      } else {
        NA_real_
      },
      or_adjusted = as.numeric(fit$or_adj),
      p_adjusted = as.numeric(fit$p_adj),
      lrt_p = as.numeric(fit$lrt_p),
      lrt_p_adj_bh = NA_real_,
      r_with_purity = r_pur,
      vif = vif,
      high_collinearity = !is.finite(vif) || vif >= 5,
      n_sig_genes_in_purity_sets = as.integer(n_shared),
      purity_stromal_coverage_pct = diag$stromal_coverage_pct,
      purity_immune_coverage_pct = diag$immune_coverage_pct,
      purity_status = diag$status,
      converged = fit$converged,
      separation_flag = fit$separation_flag,
      analysis_status = .beyond_analysis_status(
        fit$converged, fit$separation_flag, vif, low_epv = epv < 5
      ),
      adds_independent_value = FALSE,
      exploratory_independent = FALSE,
      stringsAsFactors = FALSE
    )
  }

  skipped_cohorts <- if (length(skipped) > 0L) {
    do.call(rbind, skipped)
  } else {
    .empty_beyond_inf_skipped()
  }
  if (length(rows) == 0L) {
    return(list(
      per_cohort = data.frame(),
      summary = .beyond_purity_summary(NULL, NULL, method),
      skipped_cohorts = skipped_cohorts
    ))
  }

  syn <- .synthesize_beyond_cohorts(do.call(rbind, rows), delta_col = "delta_auc_purity")
  pc <- syn$per_cohort
  # Partly covered ESTIMATE sets: a positive result stays exploratory
  partial <- pc$adds_independent_value & pc$purity_status != "ok"
  pc$adds_independent_value[partial] <- FALSE
  pc$exploratory_independent[partial] <- TRUE
  pc$purity_confounding_status <- .purity_confounding_status(pc, attenuation_threshold)

  list(
    per_cohort = pc,
    summary = .beyond_purity_summary(pc, syn, method),
    skipped_cohorts = skipped_cohorts
  )
}

#' Univariable logistic fit: slope and likelihood-ratio p-value
#'
#' @noRd
.single_predictor_logit <- function(x, y) {
  fit <- tryCatch(
    suppressWarnings(stats::glm(y ~ x, family = stats::binomial())),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(list(beta = NA_real_, p = NA_real_))
  }
  list(
    beta = unname(stats::coef(fit)[["x"]]),
    p = stats::pchisq(fit$null.deviance - fit$deviance, df = 1L, lower.tail = FALSE)
  )
}

#' @noRd
.purity_confounding_status <- function(pc, attenuation_threshold = 0.50) {
  failed <- pc$analysis_status %in%
    c("failed_collinearity", "failed_separation_or_convergence")
  has_signal <- isTRUE_vec(pc$p_unadjusted < 0.05 & pc$beta_unadjusted > 0)
  explained <- isTRUE_vec(
    pc$p_purity < 0.05 & pc$lrt_p >= 0.05 & pc$beta_attenuation >= attenuation_threshold
  )
  out <- rep("inconclusive", nrow(pc))
  testable <- !failed & !pc$low_epv & is.finite(pc$p_unadjusted)
  out[testable & !has_signal] <- "no_unadjusted_signal"
  out[testable & has_signal & explained] <- "consistent_with_purity_confounding"
  out[pc$adds_independent_value] <- "independent_of_estimated_purity"
  out
}

#' @noRd
.beyond_purity_summary <- function(pc, syn, method) {
  has <- !is.null(pc)
  count <- function(x) if (has) sum(x %in% TRUE) else 0L
  data.frame(
    method = method,
    n_cohorts = if (has) nrow(pc) else 0L,
    n_independent = count(pc$adds_independent_value),
    n_exploratory = count(pc$exploratory_independent),
    n_purity_confounded = count(
      pc$purity_confounding_status == "consistent_with_purity_confounding"
    ),
    n_no_unadjusted_signal = count(pc$purity_confounding_status == "no_unadjusted_signal"),
    combined_lrt_p = if (has) syn$dir_p else NA_real_,
    combined_lrt_p_note = "unadjusted_stouffer_from_raw_lrt_p",
    fisher_omnibus_p = if (has) syn$fisher_p else NA_real_,
    stouffer_z = if (has) syn$stouffer_z else NA_real_,
    stouffer_sign_source = "beta_adjusted",
    direction_conflict = has && isTRUE(syn$dir_conflict),
    delta_auc_sign_conflict = count(pc$beta_delta_sign_conflict) > 0L,
    min_lrt_p_adj_bh = if (has) syn$min_lrt_p_adj_bh else NA_real_,
    mean_delta_auc_purity = if (has) syn$mean_delta else NA_real_,
    stringsAsFactors = FALSE
  )
}

#' Plain-language summary for beyond-purity results
#'
#' @param bp Result of [test_beyond_purity()], or a report object with
#'   `summary`, `per_cohort` and optional `skipped_cohorts`. Only the first
#'   signature is described when several are present.
#'
#' @return Named list with `paragraphs`, `skipped_lines` and `text`.
#' @export
format_beyond_purity_narrative <- function(bp) {
  sk <- if (is.list(bp)) bp$skipped_cohorts else NULL
  finish <- function(paras) {
    list(
      paragraphs = paras,
      skipped_lines = .format_beyond_inf_skipped_lines(sk),
      text = paste(paras, collapse = "\n\n")
    )
  }
  sm <- if (is.list(bp)) bp$summary else NULL
  if (!is.data.frame(sm) || nrow(sm) == 0L || sm$n_cohorts[1] < 1L) {
    return(finish(paste(
      "No cohort allowed a beyond-purity test.",
      "Tumor purity needs most of the 141 stromal and 141 immune ESTIMATE genes,",
      "which the bundled ~2.8k-gene demo cohorts lack; use fetch_all_cohorts() for full matrices."
    )))
  }
  sm <- sm[1L, , drop = FALSE]
  paras <- sprintf(
    paste(
      "%d of %d evaluable cohort(s) showed predictive value beyond estimated tumor purity",
      "(BH-adjusted LRT p < 0.05, positive adjusted effect and positive CV delta-AUC).",
      "Mean paired CV delta-AUC was %s."
    ),
    sm$n_independent, sm$n_cohorts,
    if (is.finite(sm$mean_delta_auc_purity)) sprintf("%.3f", sm$mean_delta_auc_purity) else "unavailable"
  )
  if (sm$n_purity_confounded > 0L) {
    paras <- c(paras, sprintf(
      paste(
        "In %d cohort(s) the signature's association with response is consistent with purity",
        "confounding: it was present alone but largely disappeared after adjustment."
      ),
      sm$n_purity_confounded
    ))
  }
  pc <- bp$per_cohort
  if (is.data.frame(pc) && "signature" %in% names(sm) && "signature" %in% names(pc)) {
    pc <- pc[pc$signature %in% sm$signature, , drop = FALSE]
  }
  n_grew <- sum(pc$adds_independent_value & pc$beta_attenuation <= -0.5, na.rm = TRUE)
  if (n_grew > 0L) {
    paras <- c(paras, sprintf(
      paste(
        "In %d of the supporting cohort(s) the signature coefficient grew by at least half after",
        "adjustment (suppression). Because estimated purity is minus the stromal plus immune score,",
        "this can reflect an immune-versus-stromal contrast rather than the signature alone."
      ),
      n_grew
    ))
  }
  if (isTRUE(sm$direction_conflict)) {
    paras <- c(paras, "Adjusted effects have opposite signs across cohorts; interpret the combined p-value cautiously.")
  }
  finish(c(paras, paste(
    "Purity is estimated from the same RNA and with error, so a positive result can still reflect",
    "true tumor content, and a negative result can reflect over-adjustment because the estimate",
    "contains an immune score. A non-significant result is not evidence of absence."
  )))
}

#' Plot paired CV delta-AUC beyond estimated tumor purity (forest-style)
#'
#' @param bp Result of [test_beyond_purity()] or its `per_cohort` table.
#' @param signature Optional signature filter when several are present.
#'
#' @return A `ggplot` object.
#' @export
plot_beyond_purity <- function(bp, signature = NULL) {
  pc <- if (is.data.frame(bp)) bp else if (is.list(bp)) bp$per_cohort else NULL
  if (!is.data.frame(pc)) {
    stop("`bp` must be a test_beyond_purity() result or per_cohort data.frame.", call. = FALSE)
  }
  names(pc)[names(pc) == "delta_auc_purity"] <- "delta_auc_combined"
  if (!"delta_auc_combined" %in% names(pc)) {
    stop("No finite cross-validated delta-AUC values available to plot.", call. = FALSE)
  }
  pc$analysis_status <- pc$purity_confounding_status
  suppressMessages(
    plot_beyond_infiltration(pc, signature = signature) +
      ggplot2::labs(
        title = "Paired Cross-Validated Delta-AUC Beyond Estimated Tumor Purity",
        subtitle = "Delta-AUC = AUC(signature + purity) - AUC(purity alone); error bars: variability across CV repeats",
        color = "Purity confounding status"
      )
  )
}

#' Beyond-purity tests for every signature of a report run
#'
#' @return Normalized report object, or `NULL` when inputs are missing.
#' @noRd
.beyond_purity_for_report <- function(params_list, method) {
  if (is.null(params_list$datasets) || is.null(params_list$signatures)) {
    return(NULL)
  }
  tryCatch(
    .normalize_beyond_inf_for_report(lapply(params_list$signatures, function(sig) {
      test_beyond_purity(
        datasets = params_list$datasets,
        signature = sig,
        method = method,
        sd_handling = if (!is.null(params_list$sd_handling)) params_list$sd_handling else "exclude",
        direction = if (!is.null(params_list$direction)) params_list$direction else "<"
      )
    })),
    error = function(e) {
      warning("Beyond-purity analysis failed: ", conditionMessage(e), call. = FALSE)
      NULL
    }
  )
}

#' @noRd
.add_beyond_purity_to_cards <- function(cards, bp, rules) {
  if (!is.data.frame(cards) || nrow(cards) == 0L) {
    return(cards)
  }
  txt <- rules$beyond_purity
  for (i in seq_len(nrow(cards))) {
    sm <- bp$summary[bp$summary$signature %in% cards$signature[i], , drop = FALSE]
    key <- if (is.null(sm) || nrow(sm) == 0L || sm$n_cohorts[1] < 1L) {
      "unevaluable"
    } else if (sm$n_independent[1] > 0L && sm$n_purity_confounded[1] > 0L) {
      "mixed"
    } else if (sm$n_independent[1] > 0L) {
      "pass"
    } else if (sm$n_purity_confounded[1] > 0L) {
      "confounded"
    } else if (sm$n_exploratory[1] > 0L) {
      "exploratory"
    } else if (sm$n_no_unadjusted_signal[1] == sm$n_cohorts[1]) {
      "no_signal"
    } else {
      "inconclusive"
    }
    label <- txt[[paste0(key, "_label")]]
    template <- txt[[paste0(key, "_template")]]
    # Custom rule files written before this block existed have no texts
    if (is.null(label) || is.null(template)) {
      next
    }
    vals <- if (identical(key, "unevaluable")) {
      list()
    } else {
      list(
        k = sm$n_cohorts[1],
        n_independent = sm$n_independent[1],
        n_confounded = sm$n_purity_confounded[1]
      )
    }
    cards$beyond_purity_status[i] <- label
    cards$beyond_purity_detail[i] <- .render_rule_template(template, vals)
  }
  cards
}

#' @noRd
.beyond_purity_alerts <- function(bp, rules) {
  make <- function(rule, vals, metric) {
    if (is.null(rule)) {
      return(NULL)
    }
    data.frame(
      rule_id = rule$id, severity = rule$severity, title = rule$title,
      message = .render_rule_template(rule$template, vals),
      metric_value = metric, stringsAsFactors = FALSE
    )
  }
  if (is.null(bp)) {
    return(NULL)
  }
  pc <- bp$per_cohort
  out <- NULL
  low <- character(0)
  if (is.data.frame(pc) && nrow(pc) > 0L) {
    hit <- pc$purity_confounding_status %in% "consistent_with_purity_confounding"
    if (any(hit)) {
      pairs <- paste0(pc$signature[hit], " / ", pc$cohort[hit])
      out <- make(
        rules$beyond_purity$confounded_rule,
        list(pairs = paste(pairs, collapse = "; ")), as.character(sum(hit))
      )
    }
    low <- pc$cohort[pc$purity_status %in% "low_power"]
  }
  sk <- bp$skipped_cohorts
  if (is.data.frame(sk) && nrow(sk) > 0L) {
    low <- c(low, sk$cohort[startsWith(sk$reason, "purity_unavailable")])
  }
  low <- unique(low)
  if (length(low) > 0L) {
    out <- rbind(out, make(
      rules$beyond_purity$coverage_rule,
      list(cohorts = paste(low, collapse = ", ")), paste(low, collapse = ",")
    ))
  }
  out
}
