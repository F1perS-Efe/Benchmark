#' Load deterministic interpretation rules from YAML
#'
#' Reads `inst/extdata/interpretation_rules.yml` (or a user-supplied YAML path)
#' and attaches its MD5 checksum for report provenance.
#'
#' @param rules_path Optional path to a custom YAML rules file. `NULL` uses the
#'   bundled `interpretation_rules.yml`.
#'
#' @return A list of parsed rules with `version`, `md5`, and `path` metadata.
#' @export
load_interpretation_rules <- function(rules_path = NULL) {
  if (is.null(rules_path) || !nzchar(as.character(rules_path)[1])) {
    local_cand <- file.path("inst", "extdata", "interpretation_rules.yml")
    up_cand <- file.path("..", "..", "inst", "extdata", "interpretation_rules.yml")
    if (file.exists(local_cand)) {
      rules_path <- local_cand
    } else if (file.exists(up_cand)) {
      rules_path <- up_cand
    } else {
      rules_path <- system.file("extdata", "interpretation_rules.yml", package = "SigBenchR")
    }
  }
  if (!nzchar(rules_path) || !file.exists(rules_path)) {
    stop("Interpretation rules YAML file not found in installed package (extdata/interpretation_rules.yml).", call. = FALSE)
  }
  rules <- yaml::read_yaml(rules_path)
  rules$path <- normalizePath(rules_path, mustWork = FALSE)
  rules$md5 <- unname(tools::md5sum(rules_path))
  rules
}

#' @noRd
.get_chance_level <- function(rules, default = 0.50) {
  raw <- if (is.list(rules) && is.list(rules$auc)) rules$auc$chance_level else NULL
  if (is.null(raw) || length(raw) == 0L) return(default)
  val <- suppressWarnings(as.numeric(raw)[1])
  if (length(val) == 1L && is.finite(val)) val else default
}

#' Build a 3-tier interpretive report model from benchmark outputs
#'
#' Evaluates deterministic YAML rules (`load_interpretation_rules()`) against
#' benchmark results, meta-analysis summaries, optional reference-axis
#' correlations, and optional survival results, returning a structured 3-tier
#' object (`tier1`, `tier2`, `tier3`) decoupled from R Markdown rendering.
#'
#' @param results `run_benchmark()` output `data.frame`.
#' @param summary_tbl Optional `summarize_auc()` output `data.frame`. When `NULL`,
#'   computed automatically for the active method.
#' @param sensitivity_tbl Optional `check_sensitivity()` output `data.frame`.
#' @param params_list Optional list of run parameters (e.g. `heatmap_method`).
#' @param ref_axes Optional `correlate_reference_axes()` output `data.frame`.
#' @param surv_res Optional `run_survival_benchmark()` output `data.frame`.
#' @param beyond_inf Optional `test_beyond_infiltration()` output (either a
#'   list with `per_cohort` and `summary` or a named list of such results per
#'   signature).
#' @param sd_sens Optional `check_sd_sensitivity()` output `data.frame`.
#' @param rules_path Optional path to a custom `interpretation_rules.yml`.
#' @param datasets Optional named dataset list used only for gene-background
#'   alerts when `results` lacks `cohort_n_genes` / `cohort_is_subset`.
#' @param beyond_purity Optional `test_beyond_purity()` output (single result or
#'   named list per signature). Informs the `beyond_purity_*` card fields and
#'   alerts; evidence tiers are not affected.
#' @param threshold_transfer Optional [cross_cohort_transfer()] output, stored in
#'   `tier2`. Cards, alerts and evidence tiers are not affected.
#'
#' @return Named list with `tier1` (executive summary, best signature, decision
#'   cards, deterministic alerts, plain-language `run_narrative`), `tier2`
#'   (comparative evidence, clinical strata, reference-axis overlap, beyond
#'   infiltration, survival, SD sensitivity), and `tier3`
#'   (cohort metrics, coverage diagnostics, sensitivity, skip summary, run
#'   parameters, rules metadata, gene background summary).
#' @export
build_report_model <- function(results,
                               summary_tbl = NULL,
                               sensitivity_tbl = NULL,
                               params_list = list(),
                               ref_axes = NULL,
                               surv_res = NULL,
                               beyond_inf = NULL,
                               sd_sens = NULL,
                               rules_path = NULL,
                               datasets = NULL,
                               beyond_purity = NULL,
                               threshold_transfer = NULL) {
  if (!is.data.frame(results)) {
    stop("`results` must be a data.frame.", call. = FALSE)
  }
  if (is.null(params_list)) {
    params_list <- list()
  }
  rules <- load_interpretation_rules(rules_path)
  primary <- if (!is.null(rules$primary_method)) {
    as.character(rules$primary_method)[1]
  } else {
    "zscore"
  }

  methods_present <- if ("method" %in% names(results) && nrow(results) > 0L) {
    unique(as.character(results$method))
  } else {
    character(0)
  }

  # Weighted continuous signatures recover the published linear predictor only
  # with method = "mean" on log2 expression; prefer mean when present unless the
  # caller explicitly locked heatmap_method.
  has_weighted <- isTRUE(
    ("weights_as_published" %in% names(results) &&
       any(results$weights_as_published %in% TRUE, na.rm = TRUE)) ||
      ("weighted" %in% names(results) &&
         any(results$weighted %in% TRUE, na.rm = TRUE))
  )
  if (isTRUE(has_weighted) && "mean" %in% methods_present) {
    primary <- "mean"
  }

  active_method <- if (!is.null(params_list$heatmap_method) &&
                       nzchar(as.character(params_list$heatmap_method)[1]) &&
                       as.character(params_list$heatmap_method)[1] %in% methods_present) {
    as.character(params_list$heatmap_method)[1]
  } else {
    pref <- prefer_primary_method(methods_present, primary = primary)
    if (length(pref) >= 1L) pref else primary
  }

  pooled_unstratified <- is.null(summary_tbl)
  if (is.null(summary_tbl) && nrow(results) > 0L) {
    summary_tbl <- suppressWarnings(
      summarize_auc(results, method = active_method, stratify_by = NULL)
    )
  }
  if (is.null(summary_tbl)) {
    summary_tbl <- data.frame()
  }

  bi_norm <- .normalize_beyond_inf_for_report(beyond_inf)
  bp_norm <- .normalize_beyond_inf_for_report(beyond_purity)
  cards <- .build_signature_cards(summary_tbl, rules)
  cards <- .enrich_signature_cards(
    cards = cards,
    results = results,
    ref_axes = ref_axes,
    beyond_inf = bi_norm,
    sd_sens = sd_sens,
    rules = rules,
    active_method = active_method,
    pooled_unstratified = pooled_unstratified
  )
  cards <- .add_beyond_purity_to_cards(cards, bp_norm, rules)
  best_sig <- .pick_best_signature(cards, rules = rules)
  gene_bg <- .summarize_gene_background(results = results, datasets = datasets)
  alerts <- .evaluate_report_alerts(
    results = results,
    summary_tbl = summary_tbl,
    ref_axes = ref_axes,
    rules = rules,
    surv_res = surv_res,
    beyond_inf = bi_norm,
    datasets = datasets,
    gene_background = gene_bg,
    signature_cards = cards
  )
  alerts <- rbind(alerts, .beyond_purity_alerts(bp_norm, rules))
  alerts <- rbind(alerts, .posctrl_alert(results, active_method, rules))
  skip_summary <- summarize_skip_reasons(results)

  params_for_narrative <- params_list
  if (is.null(params_for_narrative$heatmap_method) ||
      !nzchar(as.character(params_for_narrative$heatmap_method)[1])) {
    params_for_narrative$heatmap_method <- active_method
  }
  if (is.null(params_for_narrative$methods) || length(params_for_narrative$methods) == 0L) {
    params_for_narrative$methods <- methods_present
  }
  run_narrative <- format_run_narrative(
    results = results,
    params_list = params_for_narrative,
    best_signature = best_sig,
    signature_cards = cards
  )

  # Tier 2: Comparative evidence & clinical strata
  summary_formatted <- if (nrow(summary_tbl) > 0L) {
    .format_meta_summary(summary_tbl, stratum_col = NULL)
  } else {
    summary_tbl
  }

  tx_strata <- NULL
  if (nrow(results) > 0L && "treatment" %in% names(results)) {
    tx_strata <- tryCatch(
      suppressWarnings(summarize_auc(results, method = active_method, stratify_by = "treatment")),
      error = function(e) NULL
    )
  }
  ep_strata <- NULL
  if (nrow(results) > 0L && "endpoint_type" %in% names(results)) {
    ep_strata <- tryCatch(
      suppressWarnings(summarize_auc(results, method = active_method, stratify_by = "endpoint_type")),
      error = function(e) NULL
    )
  }

  # Tier 3: Technical appendix
  cov_cols <- intersect(
    c(
      "dataset", "signature", "method", "n_found", "n_total",
      "coverage_pct", "coverage_status", "low_coverage",
      "n_alias_rescued", "missing_genes"
    ),
    names(results)
  )
  cov_diag <- if (length(cov_cols) > 0L && nrow(results) > 0L) {
    results[, cov_cols, drop = FALSE]
  } else {
    data.frame()
  }

  list(
    tier1 = list(
      active_method = active_method,
      best_signature = best_sig,
      signature_cards = cards,
      alerts = alerts,
      run_narrative = run_narrative
    ),
    tier2 = list(
      summary_tbl = summary_tbl,
      summary_formatted = summary_formatted,
      treatment_strata = tx_strata,
      endpoint_strata = ep_strata,
      ref_axes = ref_axes,
      beyond_infiltration = bi_norm,
      beyond_purity = bp_norm,
      threshold_transfer = threshold_transfer,
      survival = surv_res,
      sd_sensitivity = sd_sens
    ),
    tier3 = list(
      cohort_metrics = results,
      coverage_diagnostics = cov_diag,
      sensitivity = sensitivity_tbl,
      skip_summary = skip_summary,
      gene_background = gene_bg,
      run_params = params_list,
      params = params_list,
      rules_meta = list(
        version = rules$version,
        md5 = rules$md5,
        path = rules$path
      )
    )
  )
}

#' @noRd
.posctrl_alert <- function(results, active_method, rules) {
  rule <- rules$posctrl_comparison$no_signal_rule
  if (is.null(rule)) {
    return(NULL)
  }
  margin <- rules$negctrl_comparison$auc_margin
  margin <- if (is.null(margin)) 0.05 else as.numeric(margin)[1]
  threshold <- .get_chance_level(rules) + margin
  cohorts <- .posctrl_silent_cohorts(results, active_method, threshold)
  if (length(cohorts) == 0L) {
    return(NULL)
  }
  cohorts <- paste(cohorts, collapse = ", ")
  data.frame(
    rule_id = rule$id, severity = rule$severity, title = rule$title,
    message = .render_rule_template(
      rule$template, list(cohorts = cohorts, threshold = sprintf("%.2f", threshold))
    ),
    metric_value = cohorts, stringsAsFactors = FALSE
  )
}

#' @noRd
.render_rule_template <- function(tpl, vals) {
  out <- as.character(tpl)[1]
  for (nm in names(vals)) {
    out <- gsub(paste0("\\{", nm, "\\}"), as.character(vals[[nm]])[1], out)
  }
  out
}

#' @noRd
.empty_signature_cards <- function() {
  data.frame(
    signature = character(),
    method = character(),
    k = integer(),
    auc_re = numeric(),
    auc_re_ci_low = numeric(),
    auc_re_ci_high = numeric(),
    i2_logit = numeric(),
    priority_tier = character(),
    rule_id = character(),
    rule_chain = character(),
    interpretation = character(),
    verdict_label = character(),
    why_text = character(),
    exploratory_meta = logical(),
    null_status = character(),
    null_detail = character(),
    negctrl_status = character(),
    negctrl_detail = character(),
    control_role = character(),
    posctrl_status = character(),
    posctrl_detail = character(),
    beyond_inf_status = character(),
    beyond_inf_detail = character(),
    beyond_purity_status = character(),
    beyond_purity_detail = character(),
    sd_sensitive = logical(),
    sd_status = character(),
    sd_detail = character(),
    coverage_warn = logical(),
    circularity_warn = logical(),
    pooled_heterogeneous = logical(),
    pooled_heterogeneity_detail = character(),
    stringsAsFactors = FALSE
  )
}

#' @noRd
.build_signature_cards <- function(summary_tbl, rules) {
  if (!is.data.frame(summary_tbl) || nrow(summary_tbl) == 0L) {
    return(.empty_signature_cards())
  }

  tiers <- rules$evidence_tiers
  chance_lvl <- .get_chance_level(rules)
  chance_str <- sprintf("%.2f", chance_lvl)
  k_vec <- if ("n_cohorts" %in% names(summary_tbl)) summary_tbl$n_cohorts else summary_tbl$n_datasets
  i2_vec <- if ("i2_logit" %in% names(summary_tbl)) summary_tbl$i2_logit else rep(NA_real_, nrow(summary_tbl))
  k_force_expl <- if (!is.null(rules$small_k_meta$max_cohorts_force_exploratory)) {
    as.integer(rules$small_k_meta$max_cohorts_force_exploratory)[1]
  } else {
    2L
  }

  rows <- lapply(seq_len(nrow(summary_tbl)), function(i) {
    sig <- as.character(summary_tbl$signature[i])
    meth <- as.character(summary_tbl$method[i])
    k <- as.integer(k_vec[i])
    auc_est <- if (is.finite(summary_tbl$auc_re[i])) summary_tbl$auc_re[i] else summary_tbl$auc_n_weighted[i]
    ci_lo <- summary_tbl$auc_re_ci_low[i]
    ci_hi <- summary_tbl$auc_re_ci_high[i]
    i2_val <- i2_vec[i]

    fmt_num <- function(x) if (is.finite(x)) sprintf("%.3f", x) else "NA"

    if (is.na(k) || k == 0L || !is.finite(auc_est)) {
      rule <- tiers$unevaluable
    } else if (k >= tiers$strong$min_cohorts &&
               auc_est >= tiers$strong$min_auc &&
               is.finite(ci_lo) && ci_lo > tiers$strong$min_ci_low &&
               (!is.finite(i2_val) || i2_val < tiers$strong$max_i2_logit)) {
      rule <- tiers$strong
    } else if (k >= tiers$moderate$min_cohorts &&
               auc_est >= tiers$moderate$min_auc &&
               (!is.finite(ci_lo) || ci_lo > tiers$moderate$min_ci_low)) {
      rule <- tiers$moderate
    } else {
      rule <- tiers$none
    }

    exploratory_meta <- is.finite(k) && k > 0L && k <= k_force_expl
    # k < 3: never Strong; cap Moderate -> Weak when CI is missing/crosses chance
    if (isTRUE(exploratory_meta) && identical(rule$id, tiers$strong$id)) {
      rule <- tiers$moderate
    }
    if (isTRUE(exploratory_meta) && identical(rule$id, tiers$moderate$id)) {
      if (!is.finite(ci_lo) || ci_lo <= chance_lvl) {
        rule <- tiers$none
      }
    }

    interp <- .render_rule_template(rule$template, list(
      signature = sig,
      k = k,
      auc_re = fmt_num(auc_est),
      ci_low = fmt_num(ci_lo),
      ci_high = fmt_num(ci_hi)
    ))
    why <- if (!is.null(rule$why_template)) {
      .render_rule_template(rule$why_template, list(
        signature = sig,
        k = k,
        auc_re = fmt_num(auc_est),
        ci_low = fmt_num(ci_lo),
        ci_high = fmt_num(ci_hi)
      ))
    } else {
      interp
    }

    priority_lbl <- as.character(rule$label)
    verdict_lbl <- if (!is.null(rule$verdict_label)) {
      as.character(rule$verdict_label)
    } else {
      priority_lbl
    }
    if (identical(rule$id, tiers$moderate$id) &&
        is.finite(ci_lo) && ci_lo <= chance_lvl) {
      priority_lbl <- sprintf("Exploratory Signal (CI crosses %s)", chance_str)
      verdict_lbl <- "Moderate"
      note_ci <- paste0(
        " Note: 95% CI lower bound (", fmt_num(ci_lo), ") is <= ", chance_str, "."
      )
      interp <- paste0(interp, note_ci)
      why <- paste0(why, note_ci)
    }
    if (isTRUE(exploratory_meta) && !identical(rule$id, tiers$unevaluable$id)) {
      vk <- .render_rule_template(
        rules$small_k_meta$very_small_k_template,
        list(k = k)
      )
      priority_lbl <- paste0(priority_lbl, " (k < 3; exploratory meta)")
      if (!identical(verdict_lbl, "Unevaluable")) {
        # keep Strong blocked; Moderate/Weak stay but flagged
        if (identical(verdict_lbl, "Strong")) verdict_lbl <- "Moderate"
      }
      interp <- paste0(interp, " ", vk)
      why <- paste0(why, " ", vk)
    }

    chain <- as.character(rule$id)
    if (identical(rule$id, tiers$moderate$id) &&
        is.finite(ci_lo) && ci_lo <= chance_lvl) {
      chain <- c(chain, rules$auc$ci_chance_rule$id)
    }
    if (isTRUE(exploratory_meta) && !identical(rule$id, tiers$unevaluable$id)) {
      chain <- c(chain, rules$small_k_meta$small_k_rule$id)
    }

    data.frame(
      signature = sig,
      method = meth,
      k = k,
      auc_re = as.numeric(auc_est),
      auc_re_ci_low = as.numeric(ci_lo),
      auc_re_ci_high = as.numeric(ci_hi),
      i2_logit = as.numeric(i2_val),
      priority_tier = priority_lbl,
      rule_id = as.character(rule$id),
      rule_chain = paste(unique(chain[nzchar(chain)]), collapse = " > "),
      interpretation = interp,
      verdict_label = verdict_lbl,
      why_text = why,
      exploratory_meta = isTRUE(exploratory_meta),
      null_status = NA_character_,
      null_detail = NA_character_,
      negctrl_status = NA_character_,
      negctrl_detail = NA_character_,
      control_role = "none",
      posctrl_status = NA_character_,
      posctrl_detail = NA_character_,
      beyond_inf_status = NA_character_,
      beyond_inf_detail = NA_character_,
      beyond_purity_status = NA_character_,
      beyond_purity_detail = NA_character_,
      sd_sensitive = NA,
      sd_status = NA_character_,
      sd_detail = NA_character_,
      coverage_warn = FALSE,
      circularity_warn = FALSE,
      pooled_heterogeneous = FALSE,
      pooled_heterogeneity_detail = NA_character_,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  tier_rank <- ifelse(
    out$rule_id == "E1_STRONG", 3L,
    ifelse(out$rule_id == "E2_MODERATE", 2L,
      ifelse(out$rule_id == "E3_NONE", 1L, 0L)
    )
  )
  ci_above_chance <- is.finite(out$auc_re_ci_low) & (out$auc_re_ci_low > chance_lvl)
  ord <- order(
    -tier_rank,
    !ci_above_chance,
    -ifelse(is.finite(out$k), out$k, -1L),
    !is.finite(out$auc_re),
    -out$auc_re,
    out$signature
  )
  out <- out[ord, , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @noRd
.enrich_signature_cards <- function(cards,
                                    results,
                                    ref_axes = NULL,
                                    beyond_inf = NULL,
                                    sd_sens = NULL,
                                    rules,
                                    active_method,
                                    pooled_unstratified = FALSE) {
  if (!is.data.frame(cards) || nrow(cards) == 0L) {
    return(cards)
  }
  if (!"pooled_heterogeneous" %in% names(cards)) {
    cards$pooled_heterogeneous <- FALSE
  }
  if (!"pooled_heterogeneity_detail" %in% names(cards)) {
    cards$pooled_heterogeneity_detail <- NA_character_
  }
  nc <- rules$null_control
  ng <- rules$negctrl_comparison
  bi_rules <- rules$beyond_infiltration
  sd_rules <- rules$sd_sensitivity
  fdr_thr <- if (!is.null(nc$fdr_threshold)) as.numeric(nc$fdr_threshold)[1] else 0.05
  auc_margin <- if (!is.null(ng$auc_margin)) as.numeric(ng$auc_margin)[1] else 0.05

  cards$control_role <- .control_role(cards$signature)
  neg_ctrl_names <- as.character(cards$signature)[cards$control_role == "negative_control"]

  neg_ref_auc <- NA_real_
  if (is.data.frame(cards) && length(neg_ctrl_names) > 0L) {
    neg_rows <- cards[cards$signature %in% neg_ctrl_names & is.finite(cards$auc_re), , drop = FALSE]
    if (nrow(neg_rows) > 0L) {
      neg_ref_auc <- stats::median(neg_rows$auc_re)
    }
  }

  pc_rules <- rules$posctrl_comparison
  pos_auc <- cards$auc_re[cards$control_role == "positive_control" & is.finite(cards$auc_re)]
  pos_ref_auc <- if (length(pos_auc) > 0L) stats::median(pos_auc) else NA_real_

  res_m <- if (is.data.frame(results) && nrow(results) > 0L && "method" %in% names(results)) {
    results[as.character(results$method) == as.character(active_method), , drop = FALSE]
  } else {
    results
  }

  for (i in seq_len(nrow(cards))) {
    sig <- as.character(cards$signature[i])
    is_neg <- identical(cards$control_role[i], "negative_control")

    # Coverage
    cov_warn <- FALSE
    if (is.data.frame(res_m) && nrow(res_m) > 0L) {
      sig_rows <- res_m[as.character(res_m$signature) == sig, , drop = FALSE]
      if (nrow(sig_rows) > 0L) {
        if ("low_coverage" %in% names(sig_rows)) {
          cov_warn <- any(sig_rows$low_coverage %in% TRUE, na.rm = TRUE)
        } else if ("coverage_pct" %in% names(sig_rows) && !is.null(rules$coverage$ok_min_pct)) {
          cov_warn <- any(
            is.finite(sig_rows$coverage_pct) &
              sig_rows$coverage_pct < as.numeric(rules$coverage$ok_min_pct),
            na.rm = TRUE
          )
        }
      }
    }
    cards$coverage_warn[i] <- isTRUE(cov_warn)

    # Circularity
    circ <- FALSE
    if (is.data.frame(ref_axes) && nrow(ref_axes) > 0L) {
      ra <- ref_axes[as.character(ref_axes$signature) == sig, , drop = FALSE]
      if (nrow(ra) > 0L) {
        if ("overlap_flag" %in% names(ra)) {
          circ <- any(ra$overlap_flag %in% TRUE, na.rm = TRUE)
        } else if ("jaccard_overlap" %in% names(ra)) {
          thr <- as.numeric(rules$reference_overlap$jaccard_threshold)
          circ <- any(is.finite(ra$jaccard_overlap) & ra$jaccard_overlap >= thr, na.rm = TRUE)
        }
      }
    }
    cards$circularity_warn[i] <- isTRUE(circ)

    # Null control: distinguish not-run vs attempted-but-unavailable (all NA)
    sig_null_rows <- if (is.data.frame(res_m) && nrow(res_m) > 0L) {
      res_m[as.character(res_m$signature) == sig, , drop = FALSE]
    } else {
      data.frame()
    }
    has_null_cols <- is.data.frame(sig_null_rows) &&
      nrow(sig_null_rows) > 0L &&
      ("null_p" %in% names(sig_null_rows) || "null_p_adj_bh" %in% names(sig_null_rows))
    finite_adj <- if (has_null_cols && "null_p_adj_bh" %in% names(sig_null_rows)) {
      sig_null_rows$null_p_adj_bh[is.finite(sig_null_rows$null_p_adj_bh)]
    } else {
      numeric(0)
    }
    any_null_attempt <- has_null_cols && (
      ("background_type" %in% names(sig_null_rows) &&
         any(!is.na(sig_null_rows$background_type) &
               nzchar(as.character(sig_null_rows$background_type)), na.rm = TRUE)) ||
        ("universe_size" %in% names(sig_null_rows) &&
           any(is.finite(sig_null_rows$universe_size), na.rm = TRUE)) ||
        ("null_p" %in% names(sig_null_rows) &&
           any(is.finite(sig_null_rows$null_p), na.rm = TRUE))
    )
    if (length(finite_adj) > 0L) {
      best_p <- min(finite_adj, na.rm = TRUE)
      passed <- is.finite(best_p) && best_p < fdr_thr
      cards$null_status[i] <- if (passed) nc$pass_label else nc$fail_label
      tpl <- if (passed) nc$pass_template else nc$fail_template
      cards$null_detail[i] <- .render_rule_template(tpl, list(
        null_p_adj = sprintf("%.3g", best_p),
        fdr_threshold = fdr_thr
      ))
    } else if (isTRUE(any_null_attempt)) {
      cards$null_status[i] <- if (!is.null(nc$unavailable_label)) {
        as.character(nc$unavailable_label)[1]
      } else {
        "Null unavailable"
      }
      cards$null_detail[i] <- if (!is.null(nc$unavailable_template)) {
        as.character(nc$unavailable_template)[1]
      } else {
        "Null permutation was attempted but produced no finite p-value (often an insufficient matched background); treat as not computed, not as a pass."
      }
    } else {
      cards$null_status[i] <- nc$not_run_label
      cards$null_detail[i] <- nc$not_run_template
    }

    # NegCtrl comparison (skip for NegCtrl rows themselves)
    if (isTRUE(is_neg)) {
      cards$negctrl_status[i] <- "n/a (negative control)"
      cards$negctrl_detail[i] <- "Row is itself a negative-control signature."
    } else if (!is.finite(neg_ref_auc)) {
      cards$negctrl_status[i] <- ng$missing_label
      cards$negctrl_detail[i] <- ng$missing_template
    } else {
      delta <- as.numeric(cards$auc_re[i]) - neg_ref_auc
      passed <- is.finite(delta) && delta >= auc_margin
      cards$negctrl_status[i] <- if (passed) ng$pass_label else ng$fail_label
      tpl <- if (passed) ng$pass_template else ng$fail_template
      cards$negctrl_detail[i] <- .render_rule_template(tpl, list(
        auc_margin = auc_margin,
        delta_auc = sprintf("%.3f", delta)
      ))
    }

    # Position against the positive controls: context only, never changes a tier.
    # Rule files written before this block existed have no texts.
    if (is.list(pc_rules)) {
      if (!identical(cards$control_role[i], "none")) {
        cards$posctrl_status[i] <- sprintf("n/a (%s)", sub("_", " ", cards$control_role[i], fixed = TRUE))
        cards$posctrl_detail[i] <- "Row is itself a control signature."
      } else if (!is.finite(pos_ref_auc) || !is.finite(cards$auc_re[i])) {
        cards$posctrl_status[i] <- pc_rules$missing_label
        cards$posctrl_detail[i] <- pc_rules$missing_template
      } else {
        delta_pos <- as.numeric(cards$auc_re[i]) - pos_ref_auc
        key <- if (delta_pos >= 0) "above" else "below"
        cards$posctrl_status[i] <- pc_rules[[paste0(key, "_label")]]
        cards$posctrl_detail[i] <- .render_rule_template(
          pc_rules[[paste0(key, "_template")]],
          list(ref_auc = sprintf("%.3f", pos_ref_auc), delta_auc = sprintf("%.3f", delta_pos))
        )
      }
    }

    # Beyond infiltration
    if (isTRUE(circ)) {
      cards$beyond_inf_status[i] <- bi_rules$circularity_label
      cards$beyond_inf_detail[i] <- bi_rules$circularity_template
    } else if (is.null(beyond_inf) || !is.data.frame(beyond_inf$summary) ||
               nrow(beyond_inf$summary) == 0L ||
               !sig %in% as.character(beyond_inf$summary$signature)) {
      cards$beyond_inf_status[i] <- bi_rules$unevaluable_label
      cards$beyond_inf_detail[i] <- bi_rules$unevaluable_template
    } else {
      sm_bi <- beyond_inf$summary[as.character(beyond_inf$summary$signature) == sig, , drop = FALSE]
      pc_bi <- if (is.data.frame(beyond_inf$per_cohort)) {
        beyond_inf$per_cohort[as.character(beyond_inf$per_cohort$signature) == sig, , drop = FALSE]
      } else {
        data.frame()
      }
      # n_independent counts cohorts passing every gate at once: BH LRT < 0.05,
      # positive adjusted effect, positive CV delta-AUC and valid diagnostics.
      adds <- any(sm_bi$n_independent > 0L, na.rm = TRUE)
      # exploratory_independent: passes the same signal gates but has low EPV or
      # high VIF. Low EPV / high VIF without a signal is reported as an alert.
      explor <- any(pc_bi$exploratory_independent %in% TRUE)
      if (isTRUE(adds)) {
        cards$beyond_inf_status[i] <- bi_rules$pass_label
        cards$beyond_inf_detail[i] <- bi_rules$pass_template
      } else if (isTRUE(explor)) {
        cards$beyond_inf_status[i] <- bi_rules$exploratory_label
        cards$beyond_inf_detail[i] <- bi_rules$exploratory_template
      } else {
        cards$beyond_inf_status[i] <- bi_rules$fail_label
        cards$beyond_inf_detail[i] <- bi_rules$fail_template
      }
    }

    # SD sensitivity
    if (!is.data.frame(sd_sens) || nrow(sd_sens) == 0L) {
      cards$sd_sensitive[i] <- NA
      cards$sd_status[i] <- sd_rules$missing_label
      cards$sd_detail[i] <- sd_rules$missing_template
    } else {
      sd_rows <- sd_sens
      if ("signature" %in% names(sd_rows)) {
        sd_rows <- sd_rows[as.character(sd_rows$signature) == sig, , drop = FALSE]
      }
      if ("method" %in% names(sd_rows)) {
        sd_rows <- sd_rows[as.character(sd_rows$method) == as.character(active_method), , drop = FALSE]
      }
      if (nrow(sd_rows) == 0L || !"sd_sensitive" %in% names(sd_rows)) {
        cards$sd_sensitive[i] <- NA
        cards$sd_status[i] <- sd_rules$missing_label
        cards$sd_detail[i] <- sd_rules$missing_template
      } else {
        sens_flag <- any(sd_rows$sd_sensitive %in% TRUE, na.rm = TRUE)
        cards$sd_sensitive[i] <- sens_flag
        cards$sd_status[i] <- if (sens_flag) sd_rules$fail_label else sd_rules$pass_label
        cards$sd_detail[i] <- if (sens_flag) sd_rules$fail_template else sd_rules$pass_template
      }
    }

    # Downgrade verdict confidence when null fails or NegCtrl parity fails
    if (!isTRUE(is_neg) && identical(cards$rule_id[i], "E1_STRONG")) {
      if (identical(cards$null_status[i], nc$fail_label) ||
          identical(cards$negctrl_status[i], ng$fail_label)) {
        cards$rule_id[i] <- "E2_MODERATE"
        cards$verdict_label[i] <- "Moderate"
        cards$priority_tier[i] <- paste0(
          rules$evidence_tiers$moderate$label,
          " (negative-control check)"
        )
        cards$why_text[i] <- paste(
          cards$why_text[i],
          "Downgraded because null and/or NegCtrl checks did not support a Strong claim."
        )
        cards$rule_chain[i] <- paste(
          unique(c(
            strsplit(as.character(cards$rule_chain[i]), " > ", fixed = TRUE)[[1]],
            "E2_MODERATE",
            "NEGCTRL_OR_NULL_DOWNGRADE"
          )),
          collapse = " > "
        )
      }
    }

    # Unstratified pooled summary mixing treatment / endpoint / cancer type
    if (isTRUE(pooled_unstratified) && is.data.frame(res_m) && nrow(res_m) > 0L) {
      het <- .pooled_heterogeneity(.pooled_contributing_rows(res_m, sig))
      if (isTRUE(het$flag)) {
        cards$pooled_heterogeneous[i] <- TRUE
        cards$pooled_heterogeneity_detail[i] <- het$description
        if (identical(cards$rule_id[i], "E1_STRONG")) {
          cards$rule_id[i] <- "E2_MODERATE"
          cards$verdict_label[i] <- "Moderate"
          cards$priority_tier[i] <- paste0(
            rules$evidence_tiers$moderate$label,
            " (heterogeneous pooling)"
          )
          cards$why_text[i] <- paste(
            cards$why_text[i],
            "Downgraded because the pooled estimate mixes cohorts with different treatment/endpoint/cancer type."
          )
          cards$rule_chain[i] <- paste(
            unique(c(
              strsplit(as.character(cards$rule_chain[i]), " > ", fixed = TRUE)[[1]],
              "E2_MODERATE",
              "POOLED_HETEROGENEOUS_DOWNGRADE"
            )),
            collapse = " > "
          )
        }
      }
    }
    if (isTRUE(cards$coverage_warn[i])) {
      cards$rule_chain[i] <- paste(
        unique(c(
          strsplit(as.character(cards$rule_chain[i]), " > ", fixed = TRUE)[[1]],
          rules$coverage$low_rule$id
        )),
        collapse = " > "
      )
    }
    if (isTRUE(cards$circularity_warn[i])) {
      cards$rule_chain[i] <- paste(
        unique(c(
          strsplit(as.character(cards$rule_chain[i]), " > ", fixed = TRUE)[[1]],
          rules$reference_overlap$overlap_rule$id
        )),
        collapse = " > "
      )
    }
  }
  cards
}

#' Control role of each signature name (`"none"` when it is not a control)
#'
#' @noRd
.control_role <- function(signature) {
  signature <- as.character(signature)
  catalog <- tryCatch(
    get_builtin_signatures(include_controls = TRUE, catalog = "extended"),
    error = function(e) list()
  )
  roles <- vapply(catalog, `[[`, character(1), "control_role")
  out <- unname(roles[signature])
  out[is.na(out)] <- "none"
  out[grepl("^NegCtrl_|^Random", signature)] <- "negative_control"
  out[grepl("^PosCtrl_", signature)] <- "positive_control"
  out
}

#' Cohorts where no positive control exceeds chance by the control margin
#'
#' @noRd
.posctrl_silent_cohorts <- function(results, method, threshold) {
  if (!is.data.frame(results) || !all(c("dataset", "signature", "auc") %in% names(results))) {
    return(character(0))
  }
  keep <- .control_role(results$signature) == "positive_control" & is.finite(results$auc)
  if ("method" %in% names(results)) keep <- keep & as.character(results$method) %in% method
  if (!any(keep)) {
    return(character(0))
  }
  best <- tapply(results$auc[keep], as.character(results$dataset[keep]), max)
  sort(names(best)[best < threshold], method = "radix")
}

# Mirrors the row filters of summarize_auc() defaults (independent_only = TRUE,
# exclude_low_coverage = TRUE) so only cohorts entering the pooled card count.
#' @noRd
.pooled_contributing_rows <- function(res_m, sig) {
  if (!is.data.frame(res_m) || nrow(res_m) == 0L || !"signature" %in% names(res_m)) {
    return(NULL)
  }
  rows <- res_m[as.character(res_m$signature) == sig, , drop = FALSE]
  keep <- rep(TRUE, nrow(rows))
  if ("skipped" %in% names(rows)) keep <- keep & !(rows$skipped %in% TRUE)
  if ("auc" %in% names(rows)) keep <- keep & is.finite(rows$auc)
  if ("n" %in% names(rows)) keep <- keep & is.finite(rows$n) & rows$n > 0
  if ("independent" %in% names(rows)) {
    indep <- as.logical(rows$independent)
    keep <- keep & !is.na(indep) & indep
  }
  if ("coverage_status" %in% names(rows)) {
    st <- as.character(rows$coverage_status)
    keep <- keep & (is.na(st) | st == "ok")
  }
  if ("low_coverage" %in% names(rows)) {
    low <- as.logical(rows$low_coverage)
    keep <- keep & (is.na(low) | !low)
  }
  rows[keep, , drop = FALSE]
}

#' @noRd
.pooled_heterogeneity <- function(rows) {
  none <- list(flag = FALSE, description = NA_character_, fields = character(0))
  if (!is.data.frame(rows) || nrow(rows) == 0L) {
    return(none)
  }
  n_cohorts <- if ("dataset" %in% names(rows)) {
    length(unique(as.character(rows$dataset)))
  } else {
    nrow(rows)
  }
  if (n_cohorts < 2L) {
    return(none)
  }
  bits <- character(0)
  fields <- character(0)
  for (col in c("cancer_type", "treatment", "endpoint_type")) {
    if (!col %in% names(rows)) {
      next
    }
    vals <- as.character(rows[[col]])
    if (identical(col, "treatment")) vals <- .normalize_treatment_label(vals)
    vals <- unique(vals)
    vals <- sort(vals[!is.na(vals) & nzchar(vals) & vals != "NA"], method = "radix")
    if (length(vals) >= 2L) {
      fields <- c(fields, col)
      bits <- c(bits, paste0(col, "=[", paste(vals, collapse = ", "), "]"))
    }
  }
  if (length(bits) == 0L) {
    return(none)
  }
  list(flag = TRUE, description = paste(bits, collapse = "; "), fields = fields)
}

#' @noRd
.pick_best_signature <- function(cards, rules = NULL) {
  if (!is.data.frame(cards) || nrow(cards) == 0L) {
    return(NULL)
  }
  valid <- cards[cards$k > 0L & is.finite(cards$auc_re), , drop = FALSE]
  if (nrow(valid) == 0L) {
    return(NULL)
  }
  chance_lvl <- .get_chance_level(rules)
  is_ctrl <- .control_role(valid$signature) != "none"
  if ("category" %in% names(valid)) {
    is_ctrl <- is_ctrl | (valid$category %in% c("negative_control", "positive_control"))
  }
  valid <- valid[!is_ctrl, , drop = FALSE]
  if (nrow(valid) == 0L) {
    return(NULL)
  }
  tier_rank <- ifelse(
    valid$rule_id == "E1_STRONG", 3L,
    ifelse(valid$rule_id == "E2_MODERATE", 2L,
      ifelse(valid$rule_id == "E3_NONE", 1L, 0L)
    )
  )
  ci_above_chance <- is.finite(valid$auc_re_ci_low) & (valid$auc_re_ci_low > chance_lvl)
  ord <- order(
    -tier_rank,
    !ci_above_chance,
    -ifelse(is.finite(valid$k), valid$k, -1L),
    -valid$auc_re,
    valid$signature
  )
  valid <- valid[ord, , drop = FALSE]
  rownames(valid) <- NULL
  valid[1L, , drop = FALSE]
}

#' @noRd
.normalize_beyond_inf_for_report <- function(beyond_inf) {
  if (is.null(beyond_inf)) {
    return(NULL)
  }
  if (is.list(beyond_inf) && all(c("per_cohort", "summary") %in% names(beyond_inf))) {
    pc <- beyond_inf$per_cohort
    sm <- beyond_inf$summary
    sk <- beyond_inf$skipped_cohorts
    if (is.data.frame(pc) && nrow(pc) > 0L && !"signature" %in% names(pc)) {
      pc$signature <- if (!is.null(beyond_inf$signature)) as.character(beyond_inf$signature)[1] else "Selected"
    }
    if (is.data.frame(sm) && nrow(sm) > 0L && !"signature" %in% names(sm)) {
      sm$signature <- if (!is.null(beyond_inf$signature)) as.character(beyond_inf$signature)[1] else "Selected"
    }
    if (!is.data.frame(sk)) {
      sk <- data.frame(cohort = character(), reason = character(), stringsAsFactors = FALSE)
    }
    return(list(per_cohort = pc, summary = sm, skipped_cohorts = sk))
  }
  if (is.list(beyond_inf) && length(beyond_inf) > 0L) {
    pc_list <- list()
    sm_list <- list()
    sk_list <- list()
    for (nm in names(beyond_inf)) {
      item <- beyond_inf[[nm]]
      if (is.list(item) && all(c("per_cohort", "summary") %in% names(item))) {
        if (is.data.frame(item$per_cohort) && nrow(item$per_cohort) > 0L) {
          df_p <- item$per_cohort
          df_p$signature <- nm
          pc_list[[length(pc_list) + 1L]] <- df_p
        }
        if (is.data.frame(item$summary) && nrow(item$summary) > 0L) {
          df_s <- item$summary
          df_s$signature <- nm
          sm_list[[length(sm_list) + 1L]] <- df_s
        }
        if (is.data.frame(item$skipped_cohorts) && nrow(item$skipped_cohorts) > 0L) {
          df_k <- item$skipped_cohorts
          df_k$signature <- nm
          sk_list[[length(sk_list) + 1L]] <- df_k
        }
      }
    }
    pc_all <- if (length(pc_list) > 0L) do.call(rbind, pc_list) else data.frame()
    sm_all <- if (length(sm_list) > 0L) do.call(rbind, sm_list) else data.frame()
    sk_all <- if (length(sk_list) > 0L) {
      do.call(rbind, sk_list)
    } else {
      data.frame(cohort = character(), reason = character(), stringsAsFactors = FALSE)
    }
    rownames(pc_all) <- NULL
    rownames(sm_all) <- NULL
    rownames(sk_all) <- NULL
    return(list(per_cohort = pc_all, summary = sm_all, skipped_cohorts = sk_all))
  }
  NULL
}

#' @noRd
.evaluate_report_alerts <- function(results,
                                    summary_tbl,
                                    ref_axes,
                                    rules,
                                    surv_res = NULL,
                                    beyond_inf = NULL,
                                    datasets = NULL,
                                    gene_background = NULL,
                                    signature_cards = NULL) {
  alerts <- list()
  add_alert <- function(rule, vals, metric_val) {
    alerts[[length(alerts) + 1L]] <<- data.frame(
      rule_id = as.character(rule$id),
      severity = as.character(rule$severity),
      title = as.character(rule$title),
      message = .render_rule_template(rule$template, vals),
      metric_value = as.character(metric_val),
      stringsAsFactors = FALSE
    )
  }
  add_direct_alert <- function(rule_id, severity, title, message, metric_val) {
    alerts[[length(alerts) + 1L]] <<- data.frame(
      rule_id = as.character(rule_id),
      severity = as.character(severity),
      title = as.character(title),
      message = as.character(message),
      metric_value = as.character(metric_val),
      stringsAsFactors = FALSE
    )
  }

  # 1) CI crosses chance level
  chance_lvl <- .get_chance_level(rules)
  if (is.data.frame(summary_tbl) && nrow(summary_tbl) > 0L && "auc_re_ci_low" %in% names(summary_tbl)) {
    k_vec <- if ("n_cohorts" %in% names(summary_tbl)) summary_tbl$n_cohorts else summary_tbl$n_datasets
    bad_ci <- which(k_vec > 0L & is.finite(summary_tbl$auc_re_ci_low) &
                      summary_tbl$auc_re_ci_low <= chance_lvl)
    if (length(bad_ci) > 0L) {
      min_lo <- min(summary_tbl$auc_re_ci_low[bad_ci], na.rm = TRUE)
      add_alert(rules$auc$ci_chance_rule, list(ci_low = sprintf("%.3f", min_lo)), sprintf("%.3f", min_lo))
    }
  }

  # 2) Logit-scale heterogeneity (i2_logit)
  if (is.data.frame(summary_tbl) && nrow(summary_tbl) > 0L && "i2_logit" %in% names(summary_tbl)) {
    i2_vals <- summary_tbl$i2_logit[is.finite(summary_tbl$i2_logit)]
    if (length(i2_vals) > 0L) {
      max_i2 <- max(i2_vals)
      if (max_i2 >= rules$heterogeneity$high_i2_logit) {
        add_alert(rules$heterogeneity$high_rule, list(i2_logit = sprintf("%.1f", max_i2)), sprintf("%.1f%%", max_i2))
      } else if (max_i2 >= rules$heterogeneity$moderate_i2_logit) {
        add_alert(rules$heterogeneity$moderate_rule, list(i2_logit = sprintf("%.1f", max_i2)), sprintf("%.1f%%", max_i2))
      }
    }
  }

  # 3) Low gene coverage (< ok_min_pct)
  if (is.data.frame(results) && nrow(results) > 0L) {
    low_mask <- if ("low_coverage" %in% names(results)) {
      results$low_coverage %in% TRUE
    } else if ("coverage_pct" %in% names(results)) {
      is.finite(results$coverage_pct) & results$coverage_pct < rules$coverage$ok_min_pct
    } else {
      rep(FALSE, nrow(results))
    }
    n_low <- sum(low_mask, na.rm = TRUE)
    if (n_low > 0L) {
      add_alert(rules$coverage$low_rule, list(n_low_cov = n_low), as.character(n_low))
    }
    # Critical chemokine source gaps (e.g. van_allen_2015 missing CCL3/4/5/18)
    if ("missing_genes" %in% names(results) && is.list(rules$source_gene_gap)) {
      crit_raw <- rules$source_gene_gap$critical_missing
      if (is.null(crit_raw)) crit_raw <- character(0)
      crit <- toupper(as.character(crit_raw))
      crit <- crit[nzchar(crit)]
      if (length(crit) > 0L) {
        miss_hits <- character(0)
        for (i in which(!is.na(results$missing_genes) & nzchar(as.character(results$missing_genes)))) {
          mg <- toupper(trimws(unlist(strsplit(as.character(results$missing_genes[i]), ",", fixed = TRUE))))
          hit <- intersect(crit, mg)
          if (length(hit) > 0L) {
            miss_hits <- c(miss_hits, sprintf(
              "%s/%s:%s",
              as.character(results$dataset[i]),
              as.character(results$signature[i]),
              paste(hit, collapse = "+")
            ))
          }
        }
        if (length(miss_hits) > 0L && is.list(rules$source_gene_gap$rule)) {
          uniq_genes <- unique(unlist(strsplit(gsub("^.*:", "", miss_hits), "\\+")))
          add_alert(
            rules$source_gene_gap$rule,
            list(missing_genes = paste(uniq_genes, collapse = ", ")),
            paste(unique(miss_hits), collapse = "; ")
          )
        }
      }
    }
    # Myeloid bulk caveat when that signature is present
    if ("signature" %in% names(results) &&
        any(as.character(results$signature) == "Myeloid_Suppression", na.rm = TRUE) &&
        is.list(rules$myeloid_bulk_caveat) && is.list(rules$myeloid_bulk_caveat$rule)) {
      add_alert(rules$myeloid_bulk_caveat$rule, list(), "Myeloid_Suppression")
    }
  }

  # 4) Circular reference-axis overlap
  if (is.data.frame(ref_axes) && nrow(ref_axes) > 0L) {
    ov_mask <- if ("overlap_flag" %in% names(ref_axes)) {
      ref_axes$overlap_flag %in% TRUE
    } else if ("jaccard_overlap" %in% names(ref_axes)) {
      is.finite(ref_axes$jaccard_overlap) & ref_axes$jaccard_overlap >= rules$reference_overlap$jaccard_threshold
    } else {
      rep(FALSE, nrow(ref_axes))
    }
    n_ov <- sum(ov_mask, na.rm = TRUE)
    if (n_ov > 0L) {
      add_alert(rules$reference_overlap$overlap_rule, list(n_overlap = n_ov), as.character(n_ov))
    }
  }

  # 5) Subgroup pooling warning
  if (is.data.frame(summary_tbl) && nrow(summary_tbl) > 0L && "note" %in% names(summary_tbl)) {
    pooled_hit <- any(grepl("Pooled across distinct|stratify_by", as.character(summary_tbl$note), ignore.case = TRUE), na.rm = TRUE)
    if (isTRUE(pooled_hit)) {
      add_alert(rules$subgroup_pooling$pooled_rule, list(), "pooled")
    }
  }

  # 5b) Verdict cards pooled across heterogeneous treatment / endpoint / cancer type
  if (is.data.frame(signature_cards) && nrow(signature_cards) > 0L &&
      "pooled_heterogeneous" %in% names(signature_cards) &&
      is.list(rules$pooled_heterogeneity) && is.list(rules$pooled_heterogeneity$rule)) {
    het_mask <- signature_cards$pooled_heterogeneous %in% TRUE
    if (any(het_mask)) {
      det <- unique(stats::na.omit(as.character(signature_cards$pooled_heterogeneity_detail[het_mask])))
      fields <- unique(sub("=.*$", "", unlist(strsplit(det, "; ", fixed = TRUE))))
      add_alert(
        rules$pooled_heterogeneity$rule,
        list(fields = paste(fields, collapse = ", ")),
        paste(det, collapse = " | ")
      )
    }
  }

  # 6) Small-k exploratory meta-analysis guard (k < min_cohorts_confirmatory)
  if (!is.null(rules$small_k_meta) && is.data.frame(summary_tbl) && nrow(summary_tbl) > 0L) {
    k_vec <- if ("n_cohorts" %in% names(summary_tbl)) summary_tbl$n_cohorts else summary_tbl$n_datasets
    pos_k <- k_vec[is.finite(k_vec) & k_vec > 0L]
    if (length(pos_k) > 0L && max(pos_k) < rules$small_k_meta$min_cohorts_confirmatory) {
      add_alert(
        rules$small_k_meta$small_k_rule,
        list(k = as.integer(max(pos_k))),
        as.character(max(pos_k))
      )
    }
  }

  # 7) PR-AUC small positive/negative class & unreliable CI diagnostics
  if (is.data.frame(results) && nrow(results) > 0L) {
    if ("small_positive_class" %in% names(results) && any(results$small_positive_class %in% TRUE, na.rm = TRUE)) {
      sc_coh <- unique(as.character(results$dataset[results$small_positive_class %in% TRUE]))
      add_direct_alert(
        "PR-SMALL-CLASS",
        "warning",
        "Small positive/negative class in PR-AUC",
        sprintf(
          "Cohort(s) %s have fewer than 5 responder or non-responder samples (n_pos < 5 or n_neg < 5); PR-AUC point estimates and stratified bootstrap intervals require cautious interpretation.",
          paste(sc_coh, collapse = ", ")
        ),
        paste(sc_coh, collapse = ",")
      )
    }
    if ("ci_unreliable" %in% names(results) && any(results$ci_unreliable %in% TRUE, na.rm = TRUE)) {
      n_unr <- sum(results$ci_unreliable %in% TRUE, na.rm = TRUE)
      add_direct_alert(
        "PR-CI-UNSTABLE",
        "warning",
        "Unstable PR-AUC bootstrap confidence interval",
        sprintf(
          "%d evaluation(s) flagged ci_unreliable = TRUE due to small minority class size, heavy score ties (>50%%), or <50%% valid bootstrap resamples (n_boot_valid).",
          n_unr
        ),
        as.character(n_unr)
      )
    }
    if ("background_type" %in% names(results)) {
      bgs <- unique(stats::na.omit(as.character(results$background_type)))
      if (length(bgs) > 0L) {
        sev <- if ("partial_ortholog_subset" %in% bgs) "warning" else "info"
        add_direct_alert(
          "NULL-UNIVERSE",
          sev,
          "Null permutation background universe",
          sprintf(
            "Null permutation random gene sets were drawn from background universe type(s): %s. Raw null_p, within-method BH FDR (null_p_adj_bh), and across-method global BH FDR (null_p_adj_bh_global) are reported separately.",
            paste(bgs, collapse = ", ")
          ),
          paste(bgs, collapse = ",")
        )
      }
    }
    if ("null_concordance" %in% names(results)) {
      conc <- as.character(results$null_concordance)
      n_comp <- sum(conc %in% "competitive_only")
      n_label <- sum(conc %in% "label_only")
      n_eval <- sum(!is.na(conc))
      if (n_comp + n_label > 0L) {
        add_direct_alert(
          "NULL-DISAGREEMENT",
          "warning",
          "Competitive and label-permutation nulls disagree",
          sprintf(
            paste0(
              "%d of %d evaluated result rows differ at raw p = 0.05: %d significant only against random gene sets ",
              "(competitive_only; association with response is not supported by label permutation) and %d only under ",
              "label permutation (label_only; associated, but not more than random gene sets). ",
              "Compare rho_bar_obs with rho_bar_null_mean. Evidence tiers use null_p_adj_bh only."
            ),
            n_comp + n_label, n_eval, n_comp, n_label
          ),
          sprintf("competitive_only=%d,label_only=%d", n_comp, n_label)
        )
      }
    }
  }

  # 8) Beyond Infiltration diagnostics (direction_conflict, low_epv, high_collinearity)
  if (is.list(beyond_inf)) {
    sm_bi <- beyond_inf$summary
    pc_bi <- beyond_inf$per_cohort
    if (is.data.frame(sm_bi) && nrow(sm_bi) > 0L && "direction_conflict" %in% names(sm_bi) &&
        any(sm_bi$direction_conflict %in% TRUE, na.rm = TRUE)) {
      add_direct_alert(
        "BI-DIRECTION-CONFLICT",
        "warning",
        "Cross-cohort effect direction conflict in Beyond Infiltration",
        "Adjusted signature effects (beta_adjusted) have opposite signs across cohorts (direction_conflict = TRUE). Directional Stouffer Z combined_lrt_p accounts for effect cancellation; do not use unsigned Fisher omnibus p to claim consistent independent value.",
        "TRUE"
      )
    }
    if (is.data.frame(pc_bi) && nrow(pc_bi) > 0L) {
      if ("low_epv" %in% names(pc_bi) && any(pc_bi$low_epv %in% TRUE, na.rm = TRUE)) {
        min_epv <- min(pc_bi$epv[pc_bi$low_epv %in% TRUE], na.rm = TRUE)
        add_direct_alert(
          "BI-LOW-EPV",
          "warning",
          "Low Events Per Variable (EPV < 5) in adjusted logistic model",
          sprintf(
            "One or more cohorts have EPV < 5 (minimum EPV = %.1f) in the 2-predictor logistic regression (response ~ sig_score_z + inf_score_z). Treat adjusted coefficients and LRT p-values as exploratory.",
            min_epv
          ),
          sprintf("%.1f", min_epv)
        )
      }
      if ("high_collinearity" %in% names(pc_bi) && any(pc_bi$high_collinearity %in% TRUE, na.rm = TRUE)) {
        max_vif <- max(pc_bi$vif[pc_bi$high_collinearity %in% TRUE], na.rm = TRUE)
        add_direct_alert(
          "BI-HIGH-VIF",
          "warning",
          "Multicollinearity with reference infiltration axis (VIF >= 5)",
          sprintf(
            "One or more evaluations exhibit high Variance Inflation Factor (max VIF = %.2f) with the reference infiltration axis. Evaluations with VIF >= 10 are marked failed_collinearity.",
            max_vif
          ),
          sprintf("%.2f", max_vif)
        )
      }
    }
  }

  # 9) Survival proportional hazards assumption diagnostic check
  if (is.data.frame(surv_res) && nrow(surv_res) > 0L && "ph_violated" %in% names(surv_res) &&
      any(surv_res$ph_violated %in% TRUE, na.rm = TRUE)) {
    n_ph <- sum(surv_res$ph_violated %in% TRUE, na.rm = TRUE)
    add_direct_alert(
      "SURV-PH-VIOLATION",
      "warning",
      "Proportional hazards assumption diagnostic violation (ph_p < 0.05)",
      sprintf(
        "%d survival evaluation(s) have unadjusted Schoenfeld residual diagnostic ph_p < 0.05 (ph_violated = TRUE). Interpret constant Cox hazard ratios with caution.",
        n_ph
      ),
      as.character(n_ph)
    )
  }

  # 10) Gene background / transcriptome completeness
  bg <- gene_background
  if (is.null(bg)) {
    bg <- .summarize_gene_background(results = results, datasets = datasets)
  }
  bg_rules <- rules$gene_background
  if (is.data.frame(bg) && nrow(bg) > 0L && is.list(bg_rules)) {
    thr <- .gene_bg_thresholds()
    narrow_max <- thr$narrow_max
    full_min <- thr$full_min
    row_is_subset <- if (is.null(bg$is_subset)) rep(FALSE, nrow(bg)) else bg$is_subset %in% TRUE
    narrow_rows <- bg[
      (row_is_subset | (!is.na(bg$n_genes) & bg$n_genes < narrow_max)),
      ,
      drop = FALSE
    ]
    if (nrow(narrow_rows) > 0L && is.list(bg_rules$narrow_rule)) {
      n_show <- paste(unique(sprintf(
        "%s=%s",
        narrow_rows$cohort,
        ifelse(is.na(narrow_rows$n_genes), "NA", as.character(narrow_rows$n_genes))
      )), collapse = "; ")
      n_genes_txt <- paste(unique(stats::na.omit(as.integer(narrow_rows$n_genes))), collapse = "/")
      if (!nzchar(n_genes_txt)) n_genes_txt <- "unknown"
      add_alert(
        bg_rules$narrow_rule,
        list(n_genes = n_genes_txt),
        n_show
      )
    }
    full_rows <- bg[
      !is.na(bg$n_genes) &
        bg$n_genes >= full_min &
        !row_is_subset,
      ,
      drop = FALSE
    ]
    # Only emit full-background quality note when no narrow cohorts are present
    if (nrow(full_rows) > 0L && nrow(narrow_rows) == 0L && is.list(bg_rules$full_rule)) {
      n_genes_txt <- paste(unique(as.integer(full_rows$n_genes)), collapse = "/")
      add_alert(
        bg_rules$full_rule,
        list(n_genes = n_genes_txt),
        n_genes_txt
      )
    }
  }

  if (length(alerts) == 0L) {
    return(data.frame(
      rule_id = character(),
      severity = character(),
      title = character(),
      message = character(),
      metric_value = character(),
      stringsAsFactors = FALSE
    ))
  }
  do.call(rbind, alerts)
}

#' Build per-cohort gene-background summary for reports
#'
#' Prefers `cohort_n_genes` / `cohort_is_subset` columns on `results`. Falls
#' back to inspecting `datasets` matrices. Does **not** use registry YAML
#' `n_genes` alone, so a full-transcriptome run is not mislabeled as a subset.
#'
#' @noRd
.summarize_gene_background <- function(results, datasets = NULL) {
  empty <- data.frame(
    cohort = character(),
    n_genes = integer(),
    is_subset = logical(),
    tier = character(),
    gene_universe = character(),
    stringsAsFactors = FALSE
  )
  out <- list()

  if (is.data.frame(results) && nrow(results) > 0L && "dataset" %in% names(results)) {
    ds_names <- unique(as.character(results$dataset))
    for (nm in ds_names) {
      sub <- results[results$dataset == nm, , drop = FALSE]
      n_g <- if ("cohort_n_genes" %in% names(sub) && any(is.finite(sub$cohort_n_genes))) {
        as.integer(sub$cohort_n_genes[which(is.finite(sub$cohort_n_genes))[1]])
      } else {
        NA_integer_
      }
      is_sub <- if ("cohort_is_subset" %in% names(sub) && any(!is.na(sub$cohort_is_subset))) {
        isTRUE(sub$cohort_is_subset[which(!is.na(sub$cohort_is_subset))[1]])
      } else {
        NA
      }
      gene_univ <- NA_character_
      if (is.list(datasets) && nm %in% names(datasets)) {
        ds <- datasets[[nm]]
        if (is.na(n_g) && !is.null(ds$expr)) {
          n_g <- as.integer(nrow(ds$expr))
        }
        if (is.na(is_sub) && !is.null(ds$info$is_subset)) {
          is_sub <- isTRUE(ds$info$is_subset)
        }
        if (!is.null(ds$info$gene_universe)) {
          gene_univ <- as.character(ds$info$gene_universe)[1]
        }
      }
      if (is.na(is_sub) && is.finite(n_g)) {
        is_sub <- .is_narrow_gene_background(n_g, is_subset = FALSE)
      }
      bg_cls <- .classify_gene_background(n_g, is_subset = is_sub)
      tier <- if (isTRUE(is_sub)) {
        "builtin_subset"
      } else if (identical(bg_cls, "full_transcriptome")) {
        "full_transcriptome"
      } else if (identical(bg_cls, "intermediate_gene_background")) {
        "intermediate"
      } else {
        "unknown"
      }
      out[[length(out) + 1L]] <- data.frame(
        cohort = nm,
        n_genes = n_g,
        is_subset = is_sub,
        tier = tier,
        gene_universe = if (is.na(gene_univ)) "" else gene_univ,
        stringsAsFactors = FALSE
      )
    }
  } else if (is.list(datasets) && length(datasets) > 0L) {
    for (nm in names(datasets)) {
      ds <- datasets[[nm]]
      n_g <- as.integer(nrow(ds$expr))
      is_sub <- if (!is.null(ds$info$is_subset)) {
        isTRUE(ds$info$is_subset)
      } else {
        .is_narrow_gene_background(n_g, is_subset = FALSE)
      }
      gene_univ <- if (!is.null(ds$info$gene_universe)) {
        as.character(ds$info$gene_universe)[1]
      } else {
        ""
      }
      bg_cls <- .classify_gene_background(n_g, is_subset = is_sub)
      tier <- if (isTRUE(is_sub)) {
        "builtin_subset"
      } else if (identical(bg_cls, "full_transcriptome")) {
        "full_transcriptome"
      } else if (identical(bg_cls, "intermediate_gene_background")) {
        "intermediate"
      } else {
        "unknown"
      }
      out[[length(out) + 1L]] <- data.frame(
        cohort = nm,
        n_genes = n_g,
        is_subset = is_sub,
        tier = tier,
        gene_universe = gene_univ,
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(out) == 0L) {
    return(empty)
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}
