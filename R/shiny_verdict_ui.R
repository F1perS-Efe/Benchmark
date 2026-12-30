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
      class = "sb-welcome",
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
  pill <- function(label, value) {
    shiny::span(
      class = "sb-status-pill",
      paste0(label, ": ", as.character(value))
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
    shiny::div(
      class = "sb-alert-item",
      shiny::tags$strong("Decision red flags: "),
      paste(red_flags, collapse = "; ")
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
      shiny::tags$p(
        class = "sb-hint",
        shiny::tags$strong("Rules: "),
        chain
      ),
      shiny::div(
        class = "sb-verdict-pills",
        pill("Null", row$null_status[1]),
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
        class = "sb-acc",
        shiny::tags$summary("Detaylar\u0131 g\u00f6ster"),
        shiny::tags$ul(class = "sb-verdict-list", detail_items),
        shiny::tags$ul(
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
