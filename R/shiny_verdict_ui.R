# Presentation helpers shared by the Shiny app and the HTML report.
# Nothing here computes a statistic: every value is read from the report model.

#' Display tone of a verdict status label
#'
#' Maps a status label from the interpretation rules (for example
#' `"Passed null control"` or `"Consistent with purity confounding"`) to one
#' of four display tones used for badges in the Shiny app and the HTML
#' report. Only labels on an explicit allow-list are `"good"`. Anything
#' unknown, not run, unavailable or unevaluable is `"neutral"`, so a missing
#' test is never shown as a pass.
#'
#' @param label Character vector of status labels.
#'
#' @return Character vector the length of `label` with values `"good"`,
#'   `"warn"`, `"bad"` or `"neutral"`.
#' @examples
#' status_tone(c("Passed null control", "Null not run", "Failed null control"))
#' @export
status_tone <- function(label) {
  vapply(as.character(label), function(x) {
    if (is.na(x) || !nzchar(x)) {
      return("neutral")
    }
    lx <- tolower(trimws(x))
    if (grepl("not run|unavailable|unevaluable|not computed|^no [a-z]+ctrl in run|^no unadjusted signal|^no clear added value", lx)) {
      return("neutral")
    }
    if (grepl("^failed|^similar to negative|consistent with purity confounding|circularity|^flagged|collaps", lx)) {
      return("bad")
    }
    if (grepl("exploratory|mixed|inconclusive|^below positive|^sensitive|^low$|^moderate$", lx)) {
      return("warn")
    }
    if (lx %in% c(
      "passed null control", "above negative controls",
      "at or above positive controls", "adds value beyond infiltration",
      "adds value beyond estimated purity", "stable across sd policies",
      "strong"
    )) {
      return("good")
    }
    "neutral"
  }, character(1), USE.NAMES = FALSE)
}

.count_phrase <- function(n, total, what) {
  sprintf("%d of %d %s", as.integer(n), as.integer(total), what)
}

#' Plain-language answers to the five benchmark questions
#'
#' Turns a report model into five short answers, one per question a
#' researcher asks of a signature benchmark: which cohorts were tested,
#' whether the signature predicts response, whether the result survives
#' both null models, whether it is confounded by infiltration or purity,
#' and whether a cutoff transfers between cohorts. The Shiny app and the
#' HTML report both render this table, so they always say the same thing.
#'
#' No statistic is computed here. Counts and medians are read from the
#' report model; a question whose inputs are missing is reported as
#' `"Not run"` with a neutral tone, never as a pass.
#'
#' @param model A report model from [build_report_model()].
#' @param results Optional `run_benchmark()` result. Defaults to
#'   `model$tier3$cohort_metrics`.
#'
#' @return A `data.frame` with one row per question and the columns
#'   `id`, `question`, `why` (why the question matters), `answer`,
#'   `badge` (short status label), `tone` (`"good"`, `"warn"`, `"bad"` or
#'   `"neutral"`, see [status_tone()]) and `anchor` (report section id).
#' @examples
#' data(datasets_demo, package = "SigBenchR")
#' data(signatures_demo, package = "SigBenchR")
#' res <- run_benchmark(
#'   signatures = signatures_demo["Cytokine-5"], datasets = datasets_demo,
#'   methods = "mean", compute_pr = FALSE, compute_null = FALSE, seed = 42L
#' )
#' model <- build_report_model(res, params_list = list(heatmap_method = "mean"))
#' build_question_summary(model)[, c("question", "badge", "tone")]
#' @export
build_question_summary <- function(model, results = NULL) {
  hm <- if (is.list(model) && !is.null(model$tier1$active_method)) {
    as.character(model$tier1$active_method)[1]
  } else {
    NA_character_
  }
  res <- results
  if (!is.data.frame(res) && is.list(model)) {
    res <- model$tier3$cohort_metrics
  }
  if (is.data.frame(res) && nrow(res) > 0L) {
    keep <- rep(TRUE, nrow(res))
    if ("skipped" %in% names(res)) keep <- keep & !(res$skipped %in% TRUE)
    if (!is.na(hm) && "method" %in% names(res)) keep <- keep & res$method %in% hm
    res <- res[keep, , drop = FALSE]
  } else {
    res <- NULL
  }
  cards <- if (is.list(model)) model$tier1$signature_cards else NULL
  has_cards <- is.data.frame(cards) && nrow(cards) > 0L

  row <- function(id, question, why, answer, badge, tone, anchor) {
    data.frame(
      id = id, question = question, why = why, answer = answer,
      badge = badge, tone = tone, anchor = anchor,
      stringsAsFactors = FALSE
    )
  }

  # 1. Cohorts -------------------------------------------------------------
  q1 <- row(
    "cohorts", "Which cancer types and cohorts were tested?",
    "A signature is only shown to work in the tumor types and treatments it was tested in.",
    "No evaluable cohort in this run.", "Not run", "neutral",
    "meta-analysis-summary-overall-clinical-strata"
  )
  if (!is.null(res) && nrow(res) > 0L && "dataset" %in% names(res)) {
    ids <- unique(as.character(res$dataset))
    n_by <- vapply(ids, function(d) {
      v <- suppressWarnings(max(res$n[res$dataset == d], na.rm = TRUE))
      if (is.finite(v)) as.numeric(v) else NA_real_
    }, numeric(1))
    reg <- tryCatch(list_cohort_registry(), error = function(e) NULL)
    ct <- tr <- rep(NA_character_, length(ids))
    if (is.data.frame(reg) && nrow(reg) > 0L) {
      j <- match(ids, reg$cohort_id)
      ct <- ifelse(is.na(j), NA_character_, reg$cancer_type[j])
      tr <- ifelse(is.na(j), NA_character_, reg$treatment[j])
    }
    ct[is.na(ct) | !nzchar(ct)] <- "unregistered cohort"
    ct_tab <- table(ct)
    ct_txt <- paste(sprintf("%s (%d)", names(ct_tab), as.integer(ct_tab)), collapse = ", ")
    tr_u <- sort(unique(tr[!is.na(tr) & nzchar(tr)]))
    gb <- model$tier3$gene_background
    bg_txt <- ""
    if (is.data.frame(gb) && nrow(gb) > 0L && "is_subset" %in% names(gb)) {
      n_sub <- sum(gb$is_subset %in% TRUE)
      bg_txt <- if (n_sub == 0L) {
        " All cohorts use a full transcriptome."
      } else {
        sprintf(
          " %s a demo gene subset (about 2.8k genes), which limits gene coverage and the null background.",
          if (n_sub == nrow(gb)) "All cohorts use" else paste(.count_phrase(n_sub, nrow(gb), "cohorts"), "use")
        )
      }
    }
    mixed <- length(ct_tab) > 1L || length(tr_u) > 1L
    q1$answer <- sprintf(
      "%d cohort%s, %s patients in total: %s.%s%s",
      length(ids), if (length(ids) == 1L) "" else "s",
      if (all(is.finite(n_by))) format(sum(n_by), big.mark = ",") else "an unknown number of",
      ct_txt,
      if (length(tr_u) > 0L) paste0(" Treatment: ", paste(tr_u, collapse = ", "), ".") else "",
      bg_txt
    )
    q1$badge <- paste0(
      if (length(ct_tab) > 1L) "Mixed cancer types" else "One cancer type",
      if (length(tr_u) > 1L) ", mixed treatments" else if (length(tr_u) == 1L) ", one treatment" else ""
    )
    q1$tone <- if (mixed) "warn" else "neutral"
  }

  # 2. Signal --------------------------------------------------------------
  q2 <- row(
    "signal", "Does the signature predict response?",
    "Pooled AUC across independent cohorts, read against positive and negative control signatures.",
    "No signature could be evaluated.", "Not evaluable", "neutral",
    "signature-verdict-cards"
  )
  if (has_cards) {
    vl <- if ("verdict_label" %in% names(cards)) as.character(cards$verdict_label) else as.character(cards$priority_tier)
    n_strong <- sum(vl == "Strong")
    n_mod <- sum(vl == "Moderate")
    n_weak <- sum(vl == "Weak")
    n_un <- sum(vl == "Unevaluable")
    best <- model$tier1$best_signature
    best_txt <- if (is.data.frame(best) && nrow(best) > 0L && is.finite(best$auc_re[1])) {
      sprintf(
        " Best: %s, pooled AUC %.2f%s over %d cohort%s.",
        best$signature[1], best$auc_re[1],
        if (is.finite(best$auc_re_ci_low[1]) && is.finite(best$auc_re_ci_high[1])) {
          sprintf(" (95%% CI %.2f to %.2f)", best$auc_re_ci_low[1], best$auc_re_ci_high[1])
        } else {
          ""
        },
        as.integer(best$k[1]), if (as.integer(best$k[1]) == 1L) "" else "s"
      )
    } else {
      ""
    }
    ctrl_txt <- function(col, lab) {
      if (!col %in% names(cards)) return("")
      st <- as.character(cards[[col]])
      # "n/a" marks the control signatures themselves, not a comparison result
      st <- st[!is.na(st) & nzchar(st) & !grepl("^n/a", st, ignore.case = TRUE)]
      if (length(st) == 0L) return("")
      tb <- table(st)
      sprintf(" %s: %s.", lab, paste(sprintf("%s (%d)", names(tb), as.integer(tb)), collapse = "; "))
    }
    q2$answer <- paste0(
      sprintf(
        "Of %d signature%s: %d strong, %d moderate, %d weak, %d not evaluable.",
        nrow(cards), if (nrow(cards) == 1L) "" else "s", n_strong, n_mod, n_weak, n_un
      ),
      best_txt,
      ctrl_txt("negctrl_status", "Negative controls"),
      ctrl_txt("posctrl_status", "Positive controls")
    )
    neg_fail <- "negctrl_status" %in% names(cards) &&
      any(status_tone(cards$negctrl_status) == "bad")
    if (n_strong > 0L && !neg_fail) {
      q2$badge <- "Signal supported"
      q2$tone <- "good"
    } else if (n_strong + n_mod > 0L) {
      q2$badge <- if (neg_fail) "Signal not above negative controls" else "Exploratory signal"
      q2$tone <- if (neg_fail) "bad" else "warn"
    } else if (n_weak > 0L) {
      q2$badge <- "No reliable signal"
      q2$tone <- "neutral"
    }
  }

  # 3. Real or artifact ----------------------------------------------------
  q3 <- row(
    "null", "Is the result real, or a co-expression artifact?",
    paste0(
      "Random gene sets are less co-expressed than a real signature, so beating them is easy. ",
      "Permuting the response labels keeps the signature intact and tests the link to response itself."
    ),
    "Null tests were not run.", "Not run", "neutral",
    "tier-3-technical-appendix"
  )
  if (!is.null(res) && "null_concordance" %in% names(res)) {
    conc <- as.character(res$null_concordance)
    conc <- conc[!is.na(conc) & nzchar(conc)]
    if (length(conc) > 0L) {
      n_all <- length(conc)
      n_both <- sum(conc == "both_significant")
      n_comp <- sum(conc == "competitive_only")
      n_lab <- sum(conc == "label_only")
      n_none <- sum(conc == "neither_significant")
      rho_txt <- ""
      if (all(c("rho_bar_obs", "rho_bar_null_mean") %in% names(res))) {
        ro <- stats::median(res$rho_bar_obs, na.rm = TRUE)
        rn <- stats::median(res$rho_bar_null_mean, na.rm = TRUE)
        if (is.finite(ro) && is.finite(rn)) {
          rho_txt <- sprintf(
            " Median gene-gene correlation is %.2f inside the signatures and %.2f in the random sets%s.",
            ro, rn,
            if (ro > rn) ", so the random-gene test is the easier one to pass" else ""
          )
        }
      }
      q3$answer <- paste0(
        sprintf(
          "Of %d signature-cohort tests (raw p < 0.05, unadjusted): %d pass both nulls, %d beat random gene sets only, %d pass label permutation only, %d pass neither.",
          n_all, n_both, n_comp, n_lab, n_none
        ),
        rho_txt
      )
      # Green only when every test passes both nulls: these are unadjusted
      # p-values, so a partial count is reported as a number, not as a pass.
      if (n_comp > 0L) {
        q3$badge <- sprintf("%d of %d not confirmed by label permutation", n_comp, n_all)
        q3$tone <- "warn"
      } else if (n_both == n_all) {
        q3$badge <- "All tests pass both nulls"
        q3$tone <- "good"
      } else {
        q3$badge <- sprintf("%d of %d tests pass both nulls", n_both, n_all)
        q3$tone <- "neutral"
      }
    }
  }

  # 4. Confounding ---------------------------------------------------------
  q4 <- row(
    "confounding", "Is it only measuring infiltration or tumor purity?",
    paste0(
      "An immune signature can predict response simply because it tracks how many immune cells, ",
      "or how little tumor, a sample contains."
    ),
    "Adjusted models were not run.", "Not run", "neutral",
    "beyond-infiltration-adjusted-logistic-regression-paired-cv-delta-auc"
  )
  if (has_cards && any(c("beyond_inf_status", "beyond_purity_status") %in% names(cards))) {
    tab_txt <- function(col) {
      if (!col %in% names(cards)) return("not run")
      tb <- table(as.character(cards[[col]]))
      paste(sprintf("%s (%d)", names(tb), as.integer(tb)), collapse = "; ")
    }
    q4$answer <- sprintf(
      "Beyond infiltration: %s. Beyond estimated purity: %s.",
      tab_txt("beyond_inf_status"), tab_txt("beyond_purity_status")
    )
    pur <- if ("beyond_purity_status" %in% names(cards)) as.character(cards$beyond_purity_status) else character(0)
    inf <- if ("beyond_inf_status" %in% names(cards)) as.character(cards$beyond_inf_status) else character(0)
    tones <- status_tone(c(pur, inf))
    if (any(grepl("purity confounding", pur, ignore.case = TRUE))) {
      q4$badge <- "Consistent with purity confounding"
      q4$tone <- "bad"
    } else if (any(tones == "bad")) {
      q4$badge <- "Circular with the reference axis"
      q4$tone <- "bad"
    } else if (any(tones == "warn")) {
      q4$badge <- "Inconclusive"
      q4$tone <- "warn"
    } else if (any(status_tone(pur) == "good")) {
      q4$badge <- "Independent of estimated purity"
      q4$tone <- "good"
    } else if (any(status_tone(inf) == "good")) {
      q4$badge <- "Adds value beyond infiltration"
      q4$tone <- "good"
    } else if (any(grepl("^not run", c(pur, inf), ignore.case = TRUE)) &&
               all(grepl("^not run|unevaluable", c(pur, inf), ignore.case = TRUE))) {
      q4$badge <- "Not run"
      q4$tone <- "neutral"
    } else if (all(grepl("unevaluable", c(pur, inf), ignore.case = TRUE))) {
      q4$badge <- "Not evaluable"
      q4$tone <- "neutral"
    } else {
      q4$badge <- "No independent value shown"
      q4$tone <- "neutral"
    }
  }

  # 5. Cutoff transfer -----------------------------------------------------
  q5 <- row(
    "cutoff", "Would a cutoff work in another cohort?",
    paste0(
      "AUC only needs patients to be ranked correctly. A clinical cutoff also needs the score ",
      "to sit on the same scale in the next cohort."
    ),
    "Cutoff transfer needs at least two evaluable cohorts.", "Not run", "neutral",
    "cutoff-transfer-between-cohorts"
  )
  tt <- if (is.list(model)) model$tier2$threshold_transfer else NULL
  if (is.list(tt) && is.data.frame(tt$summary) && nrow(tt$summary) > 0L) {
    sm <- tt$summary
    ov <- if ("scope" %in% names(sm)) sm[sm$scope %in% "overall", , drop = FALSE] else sm
    if (nrow(ov) == 0L) ov <- sm[1, , drop = FALSE]
    ov <- ov[1, , drop = FALSE]
    n_inf <- as.integer(ov$n_informative)
    if (is.finite(n_inf) && n_inf > 0L) {
      q5$answer <- sprintf(
        "%s (median test AUC %.2f). In these, the raw cutoff collapses in %d and the standardized cutoff in %d. Standardizing needs the whole test cohort, so it cannot be applied to a single new patient.",
        .count_phrase(n_inf, ov$n_pairs, "cohort pairs are informative"),
        ov$median_test_auc, as.integer(ov$n_collapsed_raw), as.integer(ov$n_collapsed_z)
      )
      if (as.integer(ov$n_collapsed_raw) > 0L) {
        q5$badge <- sprintf("Raw cutoff collapses in %d of %d pairs", as.integer(ov$n_collapsed_raw), n_inf)
        q5$tone <- "bad"
      } else if (as.integer(ov$n_flagged) > 0L) {
        q5$badge <- "Cutoff shifts between cohorts"
        q5$tone <- "warn"
      } else {
        q5$badge <- "No collapse in informative pairs"
        q5$tone <- "good"
      }
    } else {
      q5$answer <- sprintf(
        "None of the %d cohort pairs is informative (needs enough gene coverage and train and test AUC above the minimum), so cutoff transfer cannot be judged.",
        as.integer(ov$n_pairs)
      )
      q5$badge <- "Not informative"
    }
  }

  out <- rbind(q1, q2, q3, q4, q5)
  rownames(out) <- NULL
  out
}

#' Build HTML verdict cards from `build_report_model()` tier-1 cards
#'
#' Package-level UI helper used by the Shiny app (core stays Shiny-independent;
#' this only constructs `shiny.tag` objects when shiny is installed).
#'
#' @param cards `tier1$signature_cards` data.frame.
#' @param glossary Optional named glossary vector from [stat_glossary()].
#'
#' @return A `shiny.tag.list` / `NULL`.
#' @export
render_verdict_cards <- function(cards, glossary = NULL) {
  if (!requireNamespace("shiny", quietly = TRUE)) {
    return(NULL)
  }
  if (!is.data.frame(cards) || nrow(cards) == 0L) {
    return(shiny::div(
      class = "sb-empty-note",
      shiny::tags$p("No signature verdicts available for the active method.")
    ))
  }
  if (is.null(glossary)) {
    glossary <- tryCatch(stat_glossary(), error = function(e) character(0))
  }
  tip <- function(key, label) {
    txt <- if (key %in% names(glossary)) unname(glossary[[key]]) else ""
    if (!nzchar(txt)) {
      return(shiny::tags$span(label))
    }
    shiny::tags$abbr(title = txt, label)
  }
  pill <- function(label, value, tone = status_tone(value)) {
    shiny::span(
      class = paste0("sb-status-pill sb-tone-", tone),
      shiny::span(class = "sb-pill-key", label),
      as.character(value)
    )
  }
  detail_line <- function(label, detail) {
    if (is.null(detail) || is.na(detail) || !nzchar(as.character(detail))) {
      return(NULL)
    }
    shiny::tags$li(
      shiny::tags$strong(paste0(label, ": ")),
      as.character(detail)
    )
  }

  red_flags <- character(0)
  for (i in seq_len(nrow(cards))) {
    if (isTRUE(cards$exploratory_meta[i])) {
      red_flags <- c(red_flags, paste0(cards$signature[i], ": small-k exploratory meta"))
    }
    if (isTRUE(cards$coverage_warn[i])) {
      red_flags <- c(red_flags, paste0(cards$signature[i], ": low gene coverage"))
    }
    if (isTRUE(cards$circularity_warn[i])) {
      red_flags <- c(red_flags, paste0(cards$signature[i], ": reference-axis circularity"))
    }
    if (grepl("Failed|fail", as.character(cards$null_status[i]), ignore.case = TRUE)) {
      red_flags <- c(red_flags, paste0(cards$signature[i], ": null control failed"))
    }
    if (grepl("Sensitive|Similar", as.character(cards$sd_status[i]), ignore.case = TRUE) ||
        grepl("Similar", as.character(cards$negctrl_status[i]), ignore.case = TRUE)) {
      red_flags <- c(red_flags, paste0(cards$signature[i], ": NegCtrl or SD-policy caution"))
    }
    if (isTRUE(cards$pooled_heterogeneous[i])) {
      red_flags <- c(red_flags, paste0(cards$signature[i], ": pooled across heterogeneous treatment/endpoint/cancer type"))
    }
  }
  red_flags <- unique(red_flags[nzchar(red_flags)])
  flag_banner <- if (length(red_flags) > 0L) {
    shiny::tags$details(
      class = "sb-notes sb-flags",
      shiny::tags$summary(
        shiny::tags$strong("Decision red flags: "),
        sprintf("%d to review \u25be", length(red_flags))
      ),
      shiny::tags$ul(class = "sb-verdict-list", lapply(red_flags, shiny::tags$li))
    )
  } else {
    shiny::div(
      class = "sb-alert-item sb-alert-info",
      shiny::tags$strong("Decision red flags: "),
      "None for the active method snapshot."
    )
  }

  cards_ui <- lapply(seq_len(nrow(cards)), function(i) {
    row <- cards[i, , drop = FALSE]
    verdict <- if ("verdict_label" %in% names(row) && nzchar(as.character(row$verdict_label[1]))) {
      as.character(row$verdict_label[1])
    } else {
      as.character(row$priority_tier[1])
    }
    cls <- switch(
      tolower(verdict),
      strong = "sb-verdict-strong",
      moderate = "sb-verdict-moderate",
      weak = "sb-verdict-weak",
      unevaluable = "sb-verdict-uneval",
      "sb-verdict-moderate"
    )
    why <- if ("why_text" %in% names(row) && nzchar(as.character(row$why_text[1]))) {
      as.character(row$why_text[1])
    } else {
      as.character(row$interpretation[1])
    }
    auc_main <- if (is.finite(row$auc_re[1])) {
      sprintf("AUC %.3f", row$auc_re[1])
    } else {
      "AUC unavailable"
    }
    auc_meta <- if (is.finite(row$auc_re[1])) {
      sprintf(
        "95%% CI: %s\u2013%s \u2022 k = %d",
        if (is.finite(row$auc_re_ci_low[1])) sprintf("%.3f", row$auc_re_ci_low[1]) else "NA",
        if (is.finite(row$auc_re_ci_high[1])) sprintf("%.3f", row$auc_re_ci_high[1]) else "NA",
        as.integer(row$k[1])
      )
    } else {
      sprintf("k = %d", as.integer(row$k[1]))
    }
    cov_lab <- if (isTRUE(row$coverage_warn[1])) "Low" else "OK"
    circ_lab <- if (isTRUE(row$circularity_warn[1])) "Flagged" else "OK"
    chain <- if ("rule_chain" %in% names(row) && nzchar(as.character(row$rule_chain[1]))) {
      as.character(row$rule_chain[1])
    } else {
      as.character(row$rule_id[1])
    }

    detail_items <- Filter(
      Negate(is.null),
      list(
        detail_line("Null", row$null_detail[1]),
        detail_line("NegCtrl", row$negctrl_detail[1]),
        if ("posctrl_detail" %in% names(row)) detail_line("PosCtrl", row$posctrl_detail[1]),
        detail_line("Beyond infiltration", row$beyond_inf_detail[1]),
        if ("beyond_purity_detail" %in% names(row)) {
          detail_line("Beyond purity", row$beyond_purity_detail[1])
        },
        detail_line("SD sensitivity", row$sd_detail[1]),
        shiny::tags$li(
          shiny::tags$strong("Coverage: "),
          if (isTRUE(row$coverage_warn[1])) "Low coverage warning" else "OK / not flagged"
        ),
        shiny::tags$li(
          shiny::tags$strong("Circularity: "),
          if (isTRUE(row$circularity_warn[1])) "Reference-axis overlap flagged" else "No circular overlap flag"
        ),
        shiny::tags$li(
          shiny::tags$strong("Rule chain: "),
          chain
        )
      )
    )

    shiny::div(
      class = paste("sb-verdict-card", cls),
      shiny::div(
        class = "sb-verdict-head",
        shiny::tags$h4(as.character(row$signature[1])),
        shiny::span(class = "sb-verdict-badge", verdict)
      ),
      shiny::div(
        class = "sb-verdict-metric",
        shiny::span(class = "sb-verdict-auc", auc_main),
        shiny::span(class = "sb-verdict-ci", auc_meta)
      ),
      shiny::tags$p(class = "sb-verdict-why", why),
      shiny::div(
        class = "sb-verdict-pills",
        # A negative control is expected to fail the null: show it without alarm
        if (grepl("^NegCtrl_", as.character(row$signature[1]))) {
          pill("Null", row$null_status[1], tone = "neutral")
        } else {
          pill("Null", row$null_status[1])
        },
        pill("NegCtrl", row$negctrl_status[1]),
        if ("posctrl_status" %in% names(row)) pill("PosCtrl", row$posctrl_status[1]),
        pill("Infiltration", row$beyond_inf_status[1]),
        if ("beyond_purity_status" %in% names(row)) {
          pill("Purity", row$beyond_purity_status[1])
        },
        pill("SD", row$sd_status[1]),
        pill("Coverage", cov_lab),
        pill("Circularity", circ_lab)
      ),
      shiny::tags$details(
        class = "sb-acc sb-acc-quiet",
        shiny::tags$summary("Show details"),
        shiny::tags$p(
          class = "sb-hint",
          shiny::tags$strong("Rules: "),
          chain
        ),
        shiny::tags$ul(class = "sb-verdict-list", detail_items),
        shiny::tags$ul(
          class = "sb-verdict-list",
          shiny::tags$li(tip("REML_HKSJ", "REML / HKSJ")),
          shiny::tags$li(tip("I2", "I2 (logit)")),
          shiny::tags$li(tip("null_p_adj_bh", "null_p_adj_bh")),
          shiny::tags$li(tip("LRT", "LRT")),
          shiny::tags$li(tip("SD_policy", "SD policy")),
          shiny::tags$li(tip("LOO_delta_AUC", "LOO delta-AUC"))
        )
      )
    )
  })
  shiny::tagList(
    flag_banner,
    shiny::div(class = "sb-verdict-grid", cards_ui)
  )
}
