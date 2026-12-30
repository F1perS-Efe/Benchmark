# SigBenchR Shiny - tek dosya

# Global: oturum basina yeniden yuklemeyi onlemek icin server disinda
data(datasets_ici, package = "SigBenchR", envir = environment())
data(signatures_demo, package = "SigBenchR", envir = environment())

.builtin_sigs_ui <- SigBenchR::get_builtin_signatures(include_controls = TRUE, catalog = "extended")
.builtin_sigs_pool <- c(
  .builtin_sigs_ui,
  signatures_demo[setdiff(names(signatures_demo), names(.builtin_sigs_ui))]
)
.sigbenchr_version <- tryCatch(
  as.character(utils::packageVersion("SigBenchR")),
  error = function(e) "0.5.2"
)

# Fail-closed: yalniz run_app(allow_upload = TRUE) ile acilir
.sigbenchr_allow_upload <- isTRUE(
  shiny::getShinyOption("sigbenchr_allow_upload", default = FALSE)
)

# Melanoma-first defaults: never auto-select non-melanoma / uncached remotes.
# Uncached remotes are listed as notes only -- never as checkbox values -- so they
# cannot enter input$datasets or trip "not in active pool" validation.
.melanoma_cohort_ids <- c(
  "van_allen_2015", "hugo_2016", "riaz_2017", "gide_2019", "liu_2019"
)
.bundled_melanoma_ids <- c(
  "van_allen_2015", "hugo_2016", "riaz_2017", "gide_2019"
)

.registry_cohort_label_map <- function() {
  base <- tryCatch(
    SigBenchR::format_cohort_choice_labels(),
    error = function(e) {
      ids <- .bundled_melanoma_ids
      stats::setNames(ids, ids)
    }
  )
  ids <- unname(as.character(base))
  labs <- names(base)
  if (is.null(labs) || length(labs) != length(ids) || !any(nzchar(labs))) {
    labs <- ids
  }
  stats::setNames(labs, ids)
}

.cohort_ui_state <- function(available_ids, extra_ids = character(0)) {
  available_ids <- unique(as.character(available_ids))
  available_ids <- available_ids[nzchar(available_ids)]
  extra_ids <- unique(as.character(extra_ids))
  label_map <- .registry_cohort_label_map()
  registry_ids <- names(label_map)

  # Selectable = only cohorts already in the active pool
  selectable_ids <- unique(c(
    intersect(registry_ids, available_ids),
    intersect(extra_ids, available_ids),
    intersect(.bundled_melanoma_ids, available_ids)
  ))
  # Preserve registry order, then extras
  ordered <- c(
    intersect(registry_ids, selectable_ids),
    setdiff(selectable_ids, registry_ids)
  )
  labs <- vapply(ordered, function(id) {
    if (id %in% names(label_map)) unname(label_map[[id]]) else id
  }, character(1))
  choices <- stats::setNames(ordered, labs)

  missing_ids <- setdiff(registry_ids, available_ids)
  missing_labs <- vapply(missing_ids, function(id) {
    base_lab <- if (id %in% names(label_map)) unname(label_map[[id]]) else id
    paste0(base_lab, " (not downloaded \u2014 fetch_all_cohorts())")
  }, character(1))

  selected <- intersect(.melanoma_cohort_ids, available_ids)
  if (length(selected) < 1L) {
    selected <- intersect(.bundled_melanoma_ids, available_ids)
  }

  list(
    choices = choices,
    selected = selected,
    missing_ids = missing_ids,
    missing_labels = unname(missing_labs)
  )
}

.validate_custom_signature <- function(genes_text = NULL,
                                      genes_up = NULL,
                                      genes_down = NULL,
                                      custom_name = "Custom",
                                      existing_names = character(0)) {
  nm <- trimws(as.character(custom_name)[1])
  if (is.na(nm) || !nzchar(nm)) {
    nm <- "Custom"
  }
  if (length(existing_names) > 0L && tolower(nm) %in% tolower(as.character(existing_names))) {
    stop(
      "Custom signature name '", nm,
      "' already exists in selected builtin signatures (name collision).",
      call. = FALSE
    )
  }

  has_updown <- !is.null(genes_up) || !is.null(genes_down)
  if (has_updown) {
    gu <- if (is.null(genes_up)) {
      character(0)
    } else {
      SigBenchR::parse_genes(paste(as.character(genes_up), collapse = " "))
    }
    gd <- if (is.null(genes_down)) {
      character(0)
    } else {
      SigBenchR::parse_genes(paste(as.character(genes_down), collapse = " "))
    }
    if (length(gu) == 0L && length(gd) == 0L) {
      stop("Enter at least one valid gene for the custom signature.", call. = FALSE)
    }
    ov <- intersect(toupper(gu), toupper(gd))
    if (length(ov) > 0L) {
      stop(
        "genes_up and genes_down overlap: ",
        paste(ov, collapse = ", "),
        call. = FALSE
      )
    }
    return(list(name = nm, genes = NULL, genes_up = gu, genes_down = gd))
  }

  genes <- SigBenchR::parse_genes(if (is.null(genes_text)) "" else genes_text)
  if (length(genes) == 0L) {
    stop("Enter at least one valid gene for the custom signature.", call. = FALSE)
  }
  list(name = nm, genes = genes, genes_up = NULL, genes_down = NULL)
}

# ---- Presentation metadata -------------------------------------------------
# Labels and grouping only. Nothing below changes what is computed: the
# checkbox values stay the cohort / signature ids the server already uses.

.sb_cancer_order <- c(
  "Melanoma", "Urothelial / Bladder", "Renal / ccRCC", "Other / user cohorts"
)

.sb_cancer_label <- function(x) {
  key <- tolower(as.character(x))
  out <- unname(c(
    melanoma = "Melanoma",
    urothelial = "Urothelial / Bladder",
    rcc = "Renal / ccRCC"
  )[key])
  out[is.na(out)] <- "Other / user cohorts"
  out
}

.sb_treatment_label <- function(x) {
  x <- as.character(x)
  out <- unname(c(
    `anti-PD1` = "anti-PD-1",
    `anti-CTLA4` = "anti-CTLA-4",
    `anti-PD-L1` = "anti-PD-L1"
  )[x])
  out[is.na(out)] <- x[is.na(out)]
  out
}

.sb_cohort_title <- function(id) {
  vapply(as.character(id), function(x) {
    if (identical(x, "imvigor210_2018")) {
      return("IMvigor210 2018")
    }
    parts <- strsplit(x, "_", fixed = TRUE)[[1]]
    parts <- paste0(toupper(substr(parts, 1L, 1L)), substr(parts, 2L, nchar(parts)))
    paste(parts, collapse = " ")
  }, character(1), USE.NAMES = FALSE)
}

.sb_dataset_is_subset <- function(ds) {
  if (!is.null(ds$info$is_subset)) {
    isTRUE(ds$info$is_subset)
  } else {
    # Align with interpretation_rules.yml gene_background.narrow_max_genes
    as.integer(nrow(ds$expr)) < 10000L
  }
}

# One row per cohort the user can see: every registry cohort plus any cohort
# in the active pool that the registry does not know (uploads).
.sb_cohort_table <- function(pool = list()) {
  reg <- tryCatch(SigBenchR::list_cohort_registry(), error = function(e) NULL)
  if (!is.data.frame(reg)) {
    reg <- data.frame(
      cohort_id = character(0), cancer_type = character(0),
      treatment = character(0), endpoint_type = character(0),
      n_samples = integer(0), n_genes = integer(0), stringsAsFactors = FALSE
    )
  }
  pool_ids <- names(pool)
  ids <- c(as.character(reg$cohort_id), setdiff(pool_ids, reg$cohort_id))
  j <- match(ids, reg$cohort_id)
  available <- ids %in% pool_ids
  n <- ifelse(is.na(j), NA_integer_, as.integer(reg$n_samples[j]))
  n_genes <- ifelse(is.na(j), NA_integer_, as.integer(reg$n_genes[j]))
  full <- rep(FALSE, length(ids))
  for (k in which(available)) {
    ds <- pool[[ids[k]]]
    n[k] <- as.integer(ncol(ds$expr))
    n_genes[k] <- as.integer(nrow(ds$expr))
    full[k] <- !.sb_dataset_is_subset(ds)
  }
  cancer_raw <- ifelse(is.na(j), NA_character_, as.character(reg$cancer_type[j]))
  treatment_raw <- ifelse(is.na(j), "", as.character(reg$treatment[j]))
  data.frame(
    id = ids,
    title = .sb_cohort_title(ids),
    group = .sb_cancer_label(cancer_raw),
    treatment_raw = treatment_raw,
    treatment = .sb_treatment_label(treatment_raw),
    endpoint = ifelse(is.na(j), "", gsub("_", " ", as.character(reg$endpoint_type[j]), fixed = TRUE)),
    n = n,
    n_genes = n_genes,
    available = available,
    full = full,
    stringsAsFactors = FALSE
  )
}

.sb_background_label <- function(available, full) {
  ifelse(!available, "Not downloaded", ifelse(full, "Full transcriptome", "Demo 2.8k genes"))
}

# One-click cohort selections. Only cohorts in the active pool are returned.
.sb_cohort_filter_ids <- function(tbl, which) {
  tbl <- tbl[tbl$available, , drop = FALSE]
  keep <- switch(
    as.character(which)[1],
    all = rep(TRUE, nrow(tbl)),
    melanoma = tbl$group == "Melanoma",
    urothelial = tbl$group == "Urothelial / Bladder",
    renal = tbl$group == "Renal / ccRCC",
    pan_ici = tbl$treatment_raw %in% c("anti-PD1", "anti-PD-L1"),
    rep(FALSE, nrow(tbl))
  )
  tbl$id[keep]
}

.sb_signature_order <- c(
  "Core Literature", "Immune Activation", "Resistance / Negative Predictors",
  "Positive Controls", "Negative Controls"
)

.sb_core_signature_ids <- names(
  SigBenchR::get_builtin_signatures(include_controls = FALSE, catalog = "core")
)

# Every built-in signature lands in exactly one display group.
.sb_signature_table <- function(sigs = .builtin_sigs_ui) {
  rows <- lapply(names(sigs), function(nm) {
    sig <- sigs[[nm]]
    catg <- if (is.null(sig$category)) "" else as.character(sig$category)[1]
    dirn <- if (is.null(sig$direction)) "positive" else as.character(sig$direction)[1]
    group <- if (identical(catg, "negative_control")) {
      "Negative Controls"
    } else if (identical(catg, "positive_control")) {
      "Positive Controls"
    } else if (identical(dirn, "negative")) {
      "Resistance / Negative Predictors"
    } else if (nm %in% .sb_core_signature_ids) {
      "Core Literature"
    } else {
      "Immune Activation"
    }
    hint <- if (is.null(sig$biological_interpretation)) "" else as.character(sig$biological_interpretation)[1]
    if (is.na(hint)) hint <- ""
    if (nchar(hint) > 110L) hint <- paste0(substr(hint, 1L, 107L), "...")
    data.frame(
      id = nm, group = group, direction = dirn, category = catg,
      weighted = !is.null(sig$weights) && length(sig$weights) > 0L,
      n_genes = length(unique(c(sig$genes, sig$genes_up, sig$genes_down))),
      hint = hint, stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.sb_signature_presets <- function(tbl = .sb_signature_table()) {
  list(
    core = intersect(.sb_core_signature_ids, tbl$id),
    full = tbl$id,
    controls = tbl$id[tbl$group %in% c("Positive Controls", "Negative Controls")]
  )
}

.sb_tag <- function(text, tone = "") {
  shiny::span(class = trimws(paste("sb-tag", tone)), text)
}

# Grouped checkbox group. The markup matches what shiny::checkboxGroupInput()
# emits (container class, id and input name), so Shiny binds it as the same
# input and updateCheckboxGroupInput(selected = ) keeps working.
.sb_grouped_checkbox_group <- function(id, label, groups, selected = character(0)) {
  selected <- as.character(selected)
  group_ui <- lapply(groups, function(g) {
    items <- lapply(g$items, function(it) {
      body <- shiny::span(
        class = "sb-pick-body",
        shiny::span(class = "sb-pick-name", it$name),
        if (!is.null(it$hint) && nzchar(it$hint)) shiny::span(class = "sb-pick-hint", it$hint),
        if (length(it$tags) > 0L) shiny::span(class = "sb-pick-tags", it$tags)
      )
      if (isTRUE(it$disabled)) {
        return(shiny::div(class = "sb-pick-item sb-pick-disabled", `data-search` = it$search, body))
      }
      shiny::div(
        class = "checkbox sb-pick-item",
        `data-search` = it$search,
        shiny::tags$label(
          shiny::tags$input(
            type = "checkbox", name = id, value = it$value,
            checked = if (it$value %in% selected) "checked" else NULL
          ),
          body
        )
      )
    })
    shiny::div(
      class = "sb-pick-group",
      shiny::div(
        class = "sb-pick-title",
        shiny::span(g$title),
        shiny::span(class = "sb-pick-count", length(g$items))
      ),
      items
    )
  })
  shiny::div(
    id = id,
    class = "form-group shiny-input-checkboxgroup shiny-input-container sb-picker",
    role = "group",
    `aria-labelledby` = paste0(id, "-label"),
    shiny::tags$label(class = "control-label", id = paste0(id, "-label"), `for` = id, label),
    shiny::div(class = "shiny-options-group", group_ui)
  )
}

.sb_signature_picker <- function(selected) {
  tbl <- .sb_signature_table()
  # Category cue ("literature", "negative control", "weighted") stays searchable
  cue <- tryCatch(
    SigBenchR::format_signature_choice_labels(include_controls = TRUE, catalog = "extended"),
    error = function(e) character(0)
  )
  groups <- lapply(intersect(.sb_signature_order, tbl$group), function(g) {
    sub <- tbl[tbl$group == g, , drop = FALSE]
    list(
      title = g,
      items = lapply(seq_len(nrow(sub)), function(i) {
        dir_tag <- switch(
          sub$direction[i],
          negative = .sb_tag("high = resistance", "sb-tag-inverse"),
          signed = .sb_tag("signed weights", "sb-tag-primary"),
          .sb_tag("high = response", "sb-tag-primary")
        )
        list(
          value = sub$id[i],
          name = sub$id[i],
          hint = sub$hint[i],
          search = tolower(paste(
            sub$id[i], sub$hint[i], g,
            paste(names(cue)[cue %in% sub$id[i]], collapse = " ")
          )),
          tags = list(
            dir_tag,
            .sb_tag(sprintf("%d gene%s", sub$n_genes[i], if (sub$n_genes[i] == 1L) "" else "s")),
            if (isTRUE(sub$weighted[i])) .sb_tag("weighted"),
            if (identical(sub$category[i], "curated_axis")) .sb_tag("curated axis")
          )
        )
      })
    )
  })
  .sb_grouped_checkbox_group("sig_choice", "Built-in signatures", groups, selected)
}

.sb_cohort_picker <- function(tbl, selected) {
  groups <- lapply(intersect(.sb_cancer_order, tbl$group), function(g) {
    sub <- tbl[tbl$group == g, , drop = FALSE]
    list(
      title = g,
      items = lapply(seq_len(nrow(sub)), function(i) {
        bg <- .sb_background_label(sub$available[i], sub$full[i])
        list(
          value = sub$id[i],
          name = sub$title[i],
          hint = if (sub$available[i]) "" else "Run SigBenchR::fetch_all_cohorts() in R, then restart the app.",
          search = tolower(paste(sub$id[i], g)),
          disabled = !sub$available[i],
          tags = list(
            if (is.finite(sub$n[i])) .sb_tag(sprintf("n = %d", sub$n[i])),
            if (nzchar(sub$treatment[i])) .sb_tag(sub$treatment[i], "sb-tag-primary"),
            if (nzchar(sub$endpoint[i])) .sb_tag(sub$endpoint[i]),
            .sb_tag(bg, if (identical(bg, "Full transcriptome")) "sb-tone-good" else if (identical(bg, "Demo 2.8k genes")) "sb-tone-warn" else "")
          )
        )
      })
    )
  })
  .sb_grouped_checkbox_group("datasets", "Cohorts (ICI)", groups, selected)
}

.sb_default_signatures <- intersect(
  c(
    "Cytokine-5", "IFNG6", "T_Cell_Inflamed_GEP",
    "Cytolytic_Activity", "Myeloid_Suppression"
  ),
  names(.builtin_sigs_ui)
)

.sb_questions <- c(
  "Which cancer types and cohorts am I testing?",
  "Does my signature predict response?",
  "Is the result real, or a co-expression artifact?",
  "Is it only measuring infiltration or tumor purity?",
  "Would a cutoff work in another cohort?"
)

# ---- Shared building blocks of the result tabs -----------------------------

.sb_n_perm_presets <- c(publication = 1000L, fast = 200L)

.sb_why <- function(text) {
  shiny::tags$p(class = "sb-why", shiny::tags$strong("Why this matters: "), text)
}

.sb_banner <- function(badge, text, tone = "neutral") {
  shiny::div(
    class = paste0("sb-banner sb-banner-", tone),
    shiny::span(class = paste0("sb-q-badge sb-tone-", tone), badge),
    shiny::tags$p(class = "sb-banner-text", text)
  )
}

.sb_detail <- function(title, ...) {
  shiny::tags$details(class = "sb-acc", shiny::tags$summary(title), ...)
}

.sb_table_ui <- function(id, fallback_id = id) {
  shiny::div(
    class = "sb-table-scroll",
    if (requireNamespace("DT", quietly = TRUE)) DT::DTOutput(id) else shiny::tableOutput(fallback_id)
  )
}

# Starts one stress test for the current run, without a new benchmark
.sb_stress_button <- function(stage, label = "Run this test") {
  shiny::tags$button(
    type = "button", class = "sb-btn-run",
    onclick = sprintf("Shiny.setInputValue('stress_run', '%s', {priority: 'event'});", stage),
    label
  )
}

# Body of a stress-test tab: the results once they exist, an invitation before
.sb_deep_pane <- function(question, stage, ...) {
  shiny::tagList(
    shiny::conditionalPanel(sprintf("output.%s_state == 'ready'", stage), ...),
    shiny::conditionalPanel(
      sprintf("output.%s_state != 'ready'", stage),
      shiny::div(
        class = "sb-deep-empty",
        shiny::tags$h4("Not run yet"),
        shiny::tags$p(question),
        .sb_stress_button(stage)
      )
    )
  )
}

.sb_is_control <- function(signature) {
  grepl("^(NegCtrl|PosCtrl)_", as.character(signature))
}

# Long captions are cut off at the plot edge; wrap them for the page
.sb_wrap_caption <- function(p, width = 120L) {
  cap <- p$labels$caption
  if (!is.character(cap) || length(cap) != 1L) return(p)
  lines <- unlist(lapply(strsplit(cap, "\n", fixed = TRUE)[[1]], strwrap, width = width))
  p + ggplot2::labs(caption = paste(lines, collapse = "\n"))
}

.sb_plot_methods <- function(res) {
  df <- res[!(res$skipped %in% TRUE) & is.finite(res$auc), , drop = FALSE]
  df$cohort <- .sb_cohort_title(df$dataset)
  df$signature <- factor(df$signature, levels = rev(unique(df$signature)))
  ggplot2::ggplot(df, ggplot2::aes(x = auc, y = signature)) +
    ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed", colour = "#94A3B8") +
    (if (length(unique(df$method)) > 1L) {
      ggplot2::geom_line(ggplot2::aes(group = signature), colour = "#CBD5E1", linewidth = 1.6)
    }) +
    ggplot2::geom_point(ggplot2::aes(colour = method, shape = method), size = 2.8) +
    ggplot2::facet_wrap(ggplot2::vars(cohort), ncol = 3) +
    ggplot2::scale_colour_manual(values = c(
      mean = "#1E3A8A", zscore = "#0EA5E9", median = "#B45309",
      rank = "#64748B", ss_rank = "#7C3AED"
    )) +
    ggplot2::scale_shape_manual(values = c(mean = 16, zscore = 17, median = 15, rank = 18, ss_rank = 8)) +
    ggplot2::labs(
      x = "ROC-AUC (dashed line: chance)", y = NULL, colour = "Scoring method", shape = "Scoring method",
      caption = "A short grey bar means the scoring method hardly matters in that cohort."
    ) +
    SigBenchR::theme_sigbenchr(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
}

ui <- shiny::fluidPage(
  shiny::tags$head(
    shiny::tags$script(shiny::HTML(
      "function sigbenchrCopyRcode() {
         var el = document.getElementById('r_code_text');
         if (!el) return;
         var txt = el.value || '';
         if (navigator.clipboard && navigator.clipboard.writeText) {
           navigator.clipboard.writeText(txt);
         } else {
           el.focus();
           el.select();
           document.execCommand('copy');
         }
       }"
    )),
    shiny::tags$script(shiny::HTML(
      "function sbFilterSignatures(q) {
         q = (q || '').toLowerCase();
         var root = document.getElementById('sig_choice');
         if (!root) return;
         root.querySelectorAll('.sb-pick-item').forEach(function(el) {
           var t = el.getAttribute('data-search') || '';
           el.style.display = (!q || t.indexOf(q) >= 0) ? '' : 'none';
         });
         root.querySelectorAll('.sb-pick-group').forEach(function(g) {
           var any = false;
           g.querySelectorAll('.sb-pick-item').forEach(function(el) {
             if (el.style.display !== 'none') any = true;
           });
           g.style.display = any ? '' : 'none';
         });
       }
       function sbGoTab(name) {
         if (!window.jQuery) return;
         jQuery('#main_tabs a').filter(function() {
           return jQuery(this).attr('data-value') === name;
         }).tab('show');
         window.scrollTo(0, 0);
       }
       // Outputs inside a closed <details> are hidden; tell Shiny when one opens.
       document.addEventListener('toggle', function(e) {
         if (window.jQuery) jQuery(e.target).trigger(e.target.open ? 'shown' : 'hidden');
       }, true);
       // Immediate feedback: do not wait for the first server message.
       document.addEventListener('click', function(e) {
         var b = e.target.closest ? e.target.closest('#run, #run_publication') : null;
         if (!b || document.body.classList.contains('sb-busy')) return;
         document.body.classList.add('sb-busy');
         b.setAttribute('data-label', b.textContent);
         b.textContent = 'Running...';
       });
       if (window.jQuery) jQuery(document).on('shiny:idle shiny:disconnected', function() {
         if (!document.body.classList.contains('sb-busy')) return;
         document.body.classList.remove('sb-busy');
         document.querySelectorAll('#run, #run_publication').forEach(function(b) {
           if (b.getAttribute('data-label')) b.textContent = b.getAttribute('data-label');
         });
       });
       // Close the export menu when clicking elsewhere.
       document.addEventListener('click', function(e) {
         document.querySelectorAll('details.sb-export[open]').forEach(function(d) {
           if (!d.contains(e.target)) d.removeAttribute('open');
         });
       });"
    )),
    shiny::tags$style(shiny::HTML("
      :root {
        --sb-bg: #F8FAFC;
        --sb-surface: #FFFFFF;
        --sb-border: #E2E8F0;
        --sb-border-strong: #CBD5E1;
        --sb-text: #0F172A;
        --sb-muted: #475569;
        --sb-accent: #1E3A8A;
        --sb-primary: #2563EB;
        --sb-primary-hover: #1D4ED8;
        --sb-primary-soft: #EFF6FF;
        --sb-primary-line: #BFDBFE;
        --sb-good: #15803D;
        --sb-good-bg: #F0FDF4;
        --sb-good-line: #BBF7D0;
        --sb-warn: #B45309;
        --sb-warn-bg: #FFFBEB;
        --sb-warn-line: #FDE68A;
        --sb-bad: #B91C1C;
        --sb-bad-bg: #FEF2F2;
        --sb-bad-line: #FECACA;
        --sb-neutral: #475569;
        --sb-neutral-bg: #F1F5F9;
        --sb-radius: 10px;
        --sb-radius-sm: 6px;
      }
      body, .container-fluid {
        background: var(--sb-bg) !important;
        color: var(--sb-text);
        font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', 'Helvetica Neue', Arial, sans-serif;
        font-size: 14px !important;
        line-height: 1.5 !important;
      }
      .container-fluid { padding: 20px 24px 48px 24px; max-width: 1680px; }
      a { color: var(--sb-primary); }
      code {
        background: var(--sb-neutral-bg);
        color: var(--sb-text);
        border-radius: 4px;
        padding: 1px 5px;
        font-size: 12.5px;
      }
      :focus-visible { outline: 2px solid var(--sb-primary); outline-offset: 2px; }

      /* Header */
      .sb-header {
        display: flex;
        align-items: center;
        justify-content: space-between;
        gap: 16px;
        margin: 0 0 20px 0;
        padding: 0 0 16px 0;
        border-bottom: 1px solid var(--sb-border);
      }
      .sb-brand-title {
        margin: 0;
        font-size: 22px;
        font-weight: 700;
        color: var(--sb-accent);
        letter-spacing: -0.02em;
        line-height: 1.2;
      }
      .sb-brand-sub { margin: 2px 0 0 0; font-size: 13.5px; color: var(--sb-muted); }
      .sb-header-meta {
        display: flex;
        flex-wrap: wrap;
        gap: 8px;
        align-items: center;
        justify-content: flex-end;
      }
      .sb-badge {
        display: inline-block;
        padding: 4px 10px;
        border-radius: 999px;
        font-size: 12px;
        font-weight: 600;
        border: 1px solid var(--sb-border);
        background: var(--sb-surface);
        color: var(--sb-muted);
        white-space: nowrap;
      }
      .sb-badge-warn {
        background: var(--sb-warn-bg);
        border-color: var(--sb-warn-line);
        color: var(--sb-warn);
      }

      /* Buttons */
      .btn {
        border-radius: var(--sb-radius-sm) !important;
        font-weight: 600;
        font-size: 13.5px;
        box-shadow: none !important;
        text-shadow: none !important;
        background-image: none !important;
      }
      .btn-default {
        background: var(--sb-surface) !important;
        border: 1px solid var(--sb-border-strong) !important;
        color: var(--sb-text) !important;
      }
      .btn-default:hover { background: var(--sb-bg) !important; border-color: var(--sb-primary) !important; }
      .btn-primary, .btn-info, .sb-btn-run {
        background: var(--sb-primary) !important;
        border: 1px solid var(--sb-primary) !important;
        color: #FFFFFF !important;
      }
      .btn-primary:hover, .btn-info:hover, .sb-btn-run:hover {
        background: var(--sb-primary-hover) !important;
        border-color: var(--sb-primary-hover) !important;
      }
      .sb-btn-run {
        border-radius: 8px;
        font-size: 15px;
        font-weight: 600;
        padding: 11px 24px;
        cursor: pointer;
      }
      .sb-chip-row { display: flex; flex-wrap: wrap; gap: 6px; margin: 0 0 12px 0; }
      .sb-chip-row .btn {
        padding: 4px 10px;
        font-size: 12.5px;
        border-radius: 999px !important;
      }

      /* Export menu */
      details.sb-export { position: relative; }
      details.sb-export > summary {
        cursor: pointer;
        list-style: none;
        font-weight: 600;
        font-size: 13px;
        color: var(--sb-text);
        background: var(--sb-surface);
        border: 1px solid var(--sb-border-strong);
        border-radius: var(--sb-radius-sm);
        padding: 6px 12px;
      }
      details.sb-export > summary::-webkit-details-marker { display: none; }
      details.sb-export > summary:hover { border-color: var(--sb-primary); }
      .sb-export-menu {
        position: absolute;
        right: 0;
        top: calc(100% + 6px);
        z-index: 20;
        min-width: 230px;
        background: var(--sb-surface);
        border: 1px solid var(--sb-border);
        border-radius: var(--sb-radius);
        box-shadow: 0 8px 24px rgba(15, 23, 42, 0.10);
        padding: 8px;
      }
      .sb-export-menu .shiny-download-link {
        display: block;
        width: 100%;
        text-align: left;
        margin: 0 0 4px 0;
        border-color: transparent !important;
      }
      .sb-export-menu .shiny-download-link:last-child { margin-bottom: 0; }

      /* Sidebar */
      .well {
        background: var(--sb-surface) !important;
        border: 1px solid var(--sb-border) !important;
        border-radius: var(--sb-radius) !important;
        box-shadow: none !important;
        padding: 16px !important;
      }
      .form-group label, .checkbox label, .radio label,
      .shiny-input-container label, .control-label {
        font-size: 13.5px !important;
        color: var(--sb-text);
        font-weight: 500;
      }
      .control-label { font-weight: 600 !important; }
      .form-control {
        border: 1px solid var(--sb-border-strong);
        border-radius: var(--sb-radius-sm);
        box-shadow: none;
        color: var(--sb-text);
        font-size: 13.5px;
      }
      .form-control:focus {
        border-color: var(--sb-primary);
        box-shadow: 0 0 0 3px var(--sb-primary-soft);
      }
      .checkbox, .radio { margin-top: 6px !important; margin-bottom: 6px !important; }
      input[type='checkbox'], input[type='radio'] { accent-color: #2563EB; }
      .sb-actions {
        position: sticky;
        top: 0;
        z-index: 5;
        background: var(--sb-surface);
        margin: 0 0 4px 0;
        padding: 0 0 12px 0;
        border-bottom: 1px solid var(--sb-border);
      }
      .sb-actions .btn-primary { font-size: 15px !important; padding: 11px 14px !important; }
      .sb-selection-line {
        margin: 8px 0 0 0;
        font-size: 12.5px;
        color: var(--sb-muted);
        text-align: center;
        font-variant-numeric: tabular-nums;
      }

      /* Accordions: white surfaces separated by rules, never grey on grey */
      details.sb-acc {
        background: var(--sb-surface);
        border: 0;
        border-bottom: 1px solid var(--sb-border);
        border-radius: 0;
        padding: 12px 0;
        margin: 0;
      }
      details.sb-acc:last-child { border-bottom: 0; padding-bottom: 0; }
      details.sb-acc > summary {
        cursor: pointer;
        font-weight: 650;
        color: var(--sb-text);
        padding: 2px 0;
        font-size: 14px;
      }
      details.sb-acc > summary:hover { color: var(--sb-primary); }
      details.sb-acc[open] > summary { margin-bottom: 12px; }
      details.sb-acc details.sb-acc,
      .sb-q details.sb-acc,
      .sb-panel-block details.sb-acc {
        border: 1px solid var(--sb-border);
        border-radius: var(--sb-radius-sm);
        padding: 8px 12px;
        margin: 0 0 10px 0;
      }
      details.sb-acc details.sb-acc > summary,
      .sb-q details.sb-acc > summary,
      .sb-panel-block details.sb-acc > summary {
        font-weight: 600;
        font-size: 13px;
        color: var(--sb-primary);
      }
      details.sb-acc-quiet { border: 0 !important; padding: 0 !important; margin: 0 !important; }
      .sb-hint {
        font-size: 12.5px;
        color: var(--sb-muted);
        margin: 0 0 10px 0;
        line-height: 1.45;
      }
      .sb-note { font-size: 13px; color: var(--sb-muted); margin: 6px 0 0 0; }
      .sb-lead {
        font-size: 14.5px;
        color: var(--sb-text);
        margin: 0 0 12px 0;
        max-width: 78ch;
        line-height: 1.55;
      }

      /* Grouped pickers (cohorts, signatures) */
      .sb-picker { margin-bottom: 12px; }
      #sig_choice > .shiny-options-group {
        max-height: 460px;
        overflow-y: auto;
        border: 1px solid var(--sb-border);
        border-radius: var(--sb-radius-sm);
        padding: 10px 10px 0 10px;
      }
      #sig_choice .sb-pick-title { position: sticky; top: -10px; background: var(--sb-surface); padding-top: 6px; z-index: 1; }
      .sb-picker > .control-label { display: none; }
      .sb-pick-group { margin: 0 0 14px 0; }
      .sb-pick-title {
        display: flex;
        justify-content: space-between;
        align-items: baseline;
        font-size: 11.5px;
        font-weight: 700;
        letter-spacing: 0.06em;
        text-transform: uppercase;
        color: var(--sb-accent);
        padding: 0 0 5px 0;
        margin: 0 0 4px 0;
        border-bottom: 1px solid var(--sb-border);
      }
      .sb-pick-count { color: var(--sb-muted); font-weight: 600; letter-spacing: 0; }
      .sb-picker .checkbox { margin: 0 !important; }
      .sb-picker .checkbox label {
        display: flex;
        align-items: flex-start;
        gap: 9px;
        width: 100%;
        min-height: 0;
        padding: 6px 8px !important;
        border-radius: var(--sb-radius-sm);
        cursor: pointer;
      }
      .sb-picker .checkbox label:hover { background: var(--sb-primary-soft); }
      .sb-picker .checkbox input[type='checkbox'] {
        position: static !important;
        margin: 3px 0 0 0 !important;
        flex: none;
      }
      .sb-pick-body { display: block; min-width: 0; flex: 1; }
      .sb-pick-name { display: block; font-size: 13.5px; font-weight: 600; color: var(--sb-text); word-break: break-word; }
      .sb-pick-hint { display: block; font-size: 12px; font-weight: 400; color: var(--sb-muted); line-height: 1.4; }
      .sb-pick-tags { display: flex; flex-wrap: wrap; gap: 4px; margin-top: 4px; }
      .sb-pick-disabled { padding: 6px 8px 6px 30px; }
      .sb-pick-disabled .sb-pick-name { color: var(--sb-muted); font-weight: 500; }
      .sb-tag {
        display: inline-block;
        font-size: 11px;
        font-weight: 600;
        line-height: 1.5;
        padding: 0 6px;
        border-radius: 4px;
        border: 1px solid var(--sb-border);
        background: var(--sb-surface);
        color: var(--sb-muted);
        white-space: nowrap;
        font-variant-numeric: tabular-nums;
      }
      .sb-tag-primary { color: var(--sb-accent); border-color: var(--sb-primary-line); background: var(--sb-primary-soft); }
      .sb-tag-inverse { color: #FFFFFF; border-color: var(--sb-text); background: var(--sb-text); }
      .sb-search {
        width: 100%;
        border: 1px solid var(--sb-border-strong);
        border-radius: var(--sb-radius-sm);
        padding: 7px 10px;
        font-size: 13.5px;
        margin: 0 0 10px 0;
        color: var(--sb-text);
        background: var(--sb-surface);
      }
      .sb-search:focus { border-color: var(--sb-primary); box-shadow: 0 0 0 3px var(--sb-primary-soft); outline: none; }

      /* Status tones: the only place status colour is used */
      .sb-tone-good { color: var(--sb-good) !important; background: var(--sb-good-bg) !important; border-color: var(--sb-good-line) !important; }
      .sb-tone-warn { color: var(--sb-warn) !important; background: var(--sb-warn-bg) !important; border-color: var(--sb-warn-line) !important; }
      .sb-tone-bad { color: var(--sb-bad) !important; background: var(--sb-bad-bg) !important; border-color: var(--sb-bad-line) !important; }
      .sb-tone-neutral { color: var(--sb-neutral) !important; background: var(--sb-neutral-bg) !important; border-color: var(--sb-border) !important; }

      /* Empty state */
      .sb-hero {
        background: var(--sb-surface);
        border: 1px solid var(--sb-border);
        border-radius: var(--sb-radius);
        padding: 28px 32px;
      }
      .sb-eyebrow {
        font-size: 11.5px;
        font-weight: 700;
        letter-spacing: 0.08em;
        text-transform: uppercase;
        color: var(--sb-primary);
        margin: 0 0 6px 0;
      }
      .sb-hero h2 {
        margin: 0 0 8px 0;
        font-size: 26px;
        font-weight: 700;
        letter-spacing: -0.02em;
        color: var(--sb-text);
        line-height: 1.2;
      }
      .sb-hero-lead { font-size: 15px; color: var(--sb-muted); margin: 0 0 22px 0; max-width: 72ch; line-height: 1.55; }
      .sb-hero h3 {
        font-size: 12px;
        font-weight: 700;
        letter-spacing: 0.06em;
        text-transform: uppercase;
        color: var(--sb-muted);
        margin: 0 0 10px 0;
      }
      .sb-cancer-grid {
        display: grid;
        grid-template-columns: repeat(auto-fit, minmax(220px, 1fr));
        gap: 12px;
        margin: 0 0 24px 0;
      }
      .sb-cancer-card {
        border: 1px solid var(--sb-border);
        border-radius: 8px;
        padding: 14px 16px;
        background: var(--sb-surface);
      }
      .sb-cancer-card.sb-is-selected { border-color: var(--sb-primary); box-shadow: inset 3px 0 0 var(--sb-primary); }
      .sb-cancer-name { font-size: 15.5px; font-weight: 650; color: var(--sb-text); margin: 0 0 2px 0; }
      .sb-cancer-meta { font-size: 13px; color: var(--sb-muted); margin: 0 0 8px 0; font-variant-numeric: tabular-nums; }
      .sb-cancer-cohorts { font-size: 12.5px; color: var(--sb-muted); margin: 0 0 8px 0; }
      .sb-q-list {
        margin: 0 0 24px 0;
        padding: 0;
        list-style: none;
        counter-reset: sbq;
        display: grid;
        grid-template-columns: repeat(auto-fit, minmax(280px, 1fr));
        gap: 8px 24px;
      }
      .sb-q-list li {
        counter-increment: sbq;
        display: flex;
        gap: 10px;
        align-items: baseline;
        font-size: 14px;
        color: var(--sb-text);
      }
      .sb-q-list li::before {
        content: counter(sbq);
        flex: none;
        width: 22px;
        height: 22px;
        border-radius: 50%;
        background: var(--sb-primary-soft);
        color: var(--sb-accent);
        font-size: 12px;
        font-weight: 700;
        display: inline-flex;
        align-items: center;
        justify-content: center;
      }
      .sb-hero-cta {
        display: flex;
        flex-wrap: wrap;
        align-items: center;
        gap: 16px;
        padding: 20px 0 0 0;
        border-top: 1px solid var(--sb-border);
      }
      .sb-hero-pack { font-size: 14px; color: var(--sb-text); margin: 0; font-variant-numeric: tabular-nums; }
      .sb-hero-pack span { color: var(--sb-muted); }
      .sb-empty-note {
        border: 1px dashed var(--sb-border-strong);
        border-radius: var(--sb-radius);
        padding: 16px 20px;
        color: var(--sb-muted);
        background: var(--sb-surface);
      }
      .sb-empty-note p { margin: 0; }

      /* Result header */
      .sb-stale {
        margin: 0 0 16px 0;
        padding: 12px 16px;
        background: var(--sb-warn-bg);
        border: 1px solid var(--sb-warn-line);
        border-radius: var(--sb-radius);
        color: var(--sb-warn);
        font-size: 14px;
      }
      .sb-stage-bar {
        display: flex;
        flex-wrap: wrap;
        gap: 6px 16px;
        justify-content: space-between;
        margin: 0 0 10px 0;
        font-size: 12.5px;
        color: var(--sb-muted);
        font-variant-numeric: tabular-nums;
      }
      .sb-run-narrative {
        background: var(--sb-surface);
        border: 1px solid var(--sb-border);
        border-left: 3px solid var(--sb-accent);
        border-radius: var(--sb-radius-sm);
        padding: 12px 16px;
        margin: 0 0 16px 0;
        color: var(--sb-text);
        line-height: 1.55;
        font-size: 14px;
      }
      .sb-run-narrative p { margin: 0 0 6px 0; max-width: 90ch; }
      .sb-run-narrative p:last-child { margin-bottom: 0; }
      .sb-run-narrative ul { margin: 6px 0 0 1.1rem; padding: 0; color: var(--sb-muted); font-size: 13px; }
      .sb-kpi-row {
        display: grid;
        grid-template-columns: repeat(4, minmax(0, 1fr));
        gap: 12px;
        margin: 0 0 16px 0;
      }
      @media (max-width: 1200px) {
        .sb-kpi-row { grid-template-columns: repeat(2, minmax(0, 1fr)); }
      }
      @media (max-width: 600px) {
        .sb-kpi-row { grid-template-columns: 1fr; }
        .sb-header { flex-direction: column; align-items: flex-start; }
        .sb-hero { padding: 20px; }
      }
      .sb-kpi {
        background: var(--sb-surface);
        border: 1px solid var(--sb-border);
        border-radius: var(--sb-radius);
        padding: 14px 18px;
      }
      .sb-kpi-label {
        font-size: 11.5px;
        font-weight: 600;
        text-transform: uppercase;
        letter-spacing: 0.05em;
        color: var(--sb-muted);
        margin: 0 0 6px 0;
      }
      .sb-kpi-value {
        font-size: 21px;
        font-weight: 700;
        color: var(--sb-text);
        margin: 0;
        word-break: break-word;
        font-variant-numeric: tabular-nums;
        line-height: 1.25;
      }
      .sb-tier-pill {
        display: inline-block;
        padding: 3px 10px;
        border-radius: 999px;
        font-size: 13px;
        font-weight: 600;
        border: 1px solid var(--sb-border);
      }
      .sb-tier-high { background: var(--sb-good-bg); border-color: var(--sb-good-line); color: var(--sb-good); }
      .sb-tier-med { background: var(--sb-warn-bg); border-color: var(--sb-warn-line); color: var(--sb-warn); }
      .sb-tier-low { background: var(--sb-neutral-bg); border-color: var(--sb-border); color: var(--sb-neutral); }

      /* Tabs */
      .nav-tabs { border-bottom: 1px solid var(--sb-border); margin-bottom: 16px; }
      .nav-tabs > li > a {
        color: var(--sb-muted);
        font-size: 14px;
        font-weight: 600;
        border: 0 !important;
        border-bottom: 2px solid transparent !important;
        border-radius: 0 !important;
        background: transparent !important;
        padding: 10px 14px;
        margin-right: 4px;
      }
      .nav-tabs > li > a:hover { color: var(--sb-text); }
      .nav-tabs > li.active > a,
      .nav-tabs > li.active > a:hover,
      .nav-tabs > li.active > a:focus {
        color: var(--sb-accent) !important;
        border-bottom-color: var(--sb-primary) !important;
      }

      /* Question blocks */
      .sb-q, .sb-panel-block {
        background: var(--sb-surface);
        border: 1px solid var(--sb-border);
        border-radius: var(--sb-radius);
        padding: 20px 24px;
        margin: 0 0 16px 0;
      }
      .sb-q-head { display: flex; gap: 14px; align-items: flex-start; margin: 0 0 14px 0; }
      .sb-q-num {
        flex: none;
        width: 28px;
        height: 28px;
        border-radius: 50%;
        background: var(--sb-primary-soft);
        color: var(--sb-accent);
        font-size: 13px;
        font-weight: 700;
        display: inline-flex;
        align-items: center;
        justify-content: center;
        margin-top: 1px;
      }
      .sb-q-main { min-width: 0; flex: 1; }
      .sb-q-titleline { display: flex; flex-wrap: wrap; align-items: center; gap: 8px 12px; }
      .sb-q-title { margin: 0; font-size: 17px; font-weight: 650; color: var(--sb-text); letter-spacing: -0.01em; }
      .sb-q-badge, .sb-status-pill {
        display: inline-block;
        padding: 3px 10px;
        border-radius: 999px;
        font-size: 12.5px;
        font-weight: 600;
        border: 1px solid var(--sb-border);
        white-space: nowrap;
      }
      .sb-q-answer {
        margin: 8px 0 6px 0;
        font-size: 15px;
        line-height: 1.6;
        color: var(--sb-text);
        max-width: 84ch;
        font-variant-numeric: tabular-nums;
      }
      .sb-q-why { margin: 0; font-size: 13px; color: var(--sb-muted); max-width: 84ch; }
      .sb-q-why strong { color: var(--sb-text); font-weight: 600; }
      .sb-q-link { font-size: 13px; font-weight: 600; cursor: pointer; }
      .sb-inline-controls {
        display: flex;
        flex-wrap: wrap;
        gap: 16px;
        align-items: flex-end;
        margin-bottom: 12px;
      }
      .sb-inline-controls .form-group { margin-bottom: 0 !important; min-width: 160px; }
      .sb-tab-toolbar {
        display: flex;
        flex-wrap: wrap;
        align-items: center;
        justify-content: space-between;
        gap: 12px;
        margin: 0 0 12px 0;
      }
      h4.sb-section {
        margin: 4px 0 10px 0;
        font-size: 16px;
        color: var(--sb-text);
        font-weight: 650;
      }

      /* Segmented control (works for inline and stacked radio markup) */
      .sb-seg .form-group { display: flex; align-items: center; gap: 10px; margin: 0 !important; }
      .sb-seg .control-label { margin: 0; font-size: 12.5px !important; color: var(--sb-muted); font-weight: 600 !important; }
      .sb-seg .shiny-options-group {
        display: inline-flex;
        border: 1px solid var(--sb-border-strong);
        border-radius: var(--sb-radius-sm);
        overflow: hidden;
        background: var(--sb-surface);
      }
      .sb-seg .radio, .sb-seg .radio-inline { margin: 0 !important; padding: 0 !important; }
      .sb-seg .radio + .radio, .sb-seg .radio-inline + .radio-inline { border-left: 1px solid var(--sb-border-strong); }
      .sb-seg label { margin: 0 !important; padding: 0 !important; display: block; cursor: pointer; }
      .sb-seg input[type='radio'] { position: absolute !important; opacity: 0; margin: 0 !important; pointer-events: none; }
      .sb-seg input[type='radio'] + span {
        display: block;
        padding: 6px 14px;
        font-size: 13px;
        font-weight: 600;
        color: var(--sb-muted);
      }
      .sb-seg input[type='radio']:checked + span { background: var(--sb-primary); color: #FFFFFF; }
      .sb-seg input[type='radio']:focus-visible + span { outline: 2px solid var(--sb-accent); outline-offset: -2px; }

      /* Alerts */
      .sb-alert-strip { display: flex; flex-direction: column; gap: 8px; margin: 0 0 16px 0; }
      .sb-alert-item {
        padding: 10px 14px;
        border-radius: var(--sb-radius-sm);
        border: 1px solid var(--sb-warn-line);
        border-left: 3px solid var(--sb-warn);
        background: var(--sb-warn-bg);
        color: #78350F;
        font-size: 13.5px;
        line-height: 1.45;
        margin: 0 0 10px 0;
      }
      .sb-alert-strip .sb-alert-item { margin: 0; }
      .sb-alert-item.sb-alert-info {
        border-color: var(--sb-border);
        border-left-color: var(--sb-border-strong);
        background: var(--sb-surface);
        color: var(--sb-muted);
      }
      .sb-alert-item.sb-alert-danger {
        border-color: var(--sb-bad-line);
        border-left-color: var(--sb-bad);
        background: var(--sb-bad-bg);
        color: #7F1D1D;
      }
      .sb-alert-item.sb-alert-success {
        border-color: var(--sb-good-line);
        border-left-color: var(--sb-good);
        background: var(--sb-good-bg);
        color: #14532D;
      }
      details.sb-notes {
        background: var(--sb-surface);
        border: 1px solid var(--sb-border);
        border-radius: var(--sb-radius);
        padding: 10px 16px;
        margin: 0 0 16px 0;
      }
      details.sb-notes > summary {
        cursor: pointer;
        font-weight: 600;
        color: var(--sb-text);
        font-size: 13.5px;
        list-style: none;
      }
      details.sb-notes > summary::-webkit-details-marker { display: none; }
      details.sb-notes > summary:hover { color: var(--sb-primary); }
      details.sb-notes[open] > summary { margin-bottom: 10px; }
      details.sb-notes .sb-alert-strip { margin-bottom: 0; }
      details.sb-flags { border-color: var(--sb-warn-line); background: var(--sb-warn-bg); }
      details.sb-flags > summary { color: var(--sb-warn); }
      .sb-rule-id {
        color: var(--sb-muted);
        font-weight: 600;
        font-size: 11px;
        margin-left: 0.5em;
        float: right;
        font-family: ui-monospace, SFMono-Regular, Menlo, monospace;
      }
      .sb-sig-context { padding-left: 1.1rem; }
      .sb-sig-context li {
        margin-bottom: 0.5em;
        color: var(--sb-muted);
        font-size: 13px;
        line-height: 1.45;
      }

      /* Run state */
      .sb-running { display: none; }
      .sb-stress { margin-top: 12px; padding-top: 10px; border-top: 1px solid var(--sb-border); }
      .sb-stress .checkbox { margin: 4px 0; }
      .sb-stress-title { margin: 0 0 4px 0; font-weight: 650; }
      .sb-busy .sb-running {
        display: block;
        background: var(--sb-surface);
        border: 1px solid var(--sb-primary-line);
        border-left: 3px solid var(--sb-primary);
        border-radius: var(--sb-radius);
        padding: 18px 22px;
        margin: 0 0 16px 0;
      }
      .sb-running h3 { margin: 0 0 4px 0; font-size: 17px; font-weight: 650; }
      .sb-running p { margin: 0; color: var(--sb-muted); }
      .sb-busy #run, .sb-busy #run_publication { pointer-events: none; opacity: 0.75; }
      .sb-busy #kpi_strip, .sb-busy #main_tabs, .sb-busy #main_tabs + .tab-content { opacity: 0.6; }
      .recalculating { opacity: 0.6; }
      /* Lost connection: say what happened instead of a bare gray film */
      #shiny-disconnected-overlay { background: rgba(15, 23, 42, 0.55); opacity: 1; }
      #shiny-disconnected-overlay::after {
        content: 'The R session behind this page has stopped. Restart the app in R (see the R console for the reason), then reload this page.';
        position: fixed; top: 24px; left: 50%; transform: translateX(-50%);
        width: min(560px, 90vw); padding: 16px 20px;
        background: #FFFFFF; color: #0F172A; font-size: 15px; line-height: 1.5;
        border-left: 4px solid #B91C1C; border-radius: 8px;
      }
      .shiny-notification {
        opacity: 1;
        background: var(--sb-surface);
        color: var(--sb-text);
        border: 1px solid var(--sb-border-strong);
        border-radius: var(--sb-radius);
        box-shadow: 0 8px 24px rgba(15, 23, 42, 0.12);
      }
      .progress-bar { background: var(--sb-primary); }

      /* Pills and result panes */
      .nav-pills { margin: 0 0 16px 0; display: flex; flex-wrap: wrap; gap: 6px; }
      .nav-pills > li { float: none; margin: 0 !important; }
      .nav-pills > li > a {
        padding: 7px 14px;
        border: 1px solid var(--sb-border-strong);
        border-radius: 999px;
        background: var(--sb-surface);
        color: var(--sb-text);
        font-size: 13.5px;
        font-weight: 600;
      }
      .nav-pills > li > a:hover { border-color: var(--sb-primary); background: var(--sb-primary-soft); }
      .nav-pills > li.active > a, .nav-pills > li.active > a:hover, .nav-pills > li.active > a:focus {
        background: var(--sb-accent);
        border-color: var(--sb-accent);
        color: #FFFFFF;
      }
      .sb-why { margin: 0 0 12px 0; font-size: 13.5px; color: var(--sb-muted); max-width: 90ch; }
      .sb-why strong { color: var(--sb-text); }
      .sb-banner {
        border: 1px solid var(--sb-border);
        border-left: 3px solid var(--sb-border-strong);
        border-radius: var(--sb-radius-sm);
        padding: 12px 16px;
        margin: 0 0 16px 0;
        background: var(--sb-surface);
      }
      .sb-banner-good { border-left-color: var(--sb-good); }
      .sb-banner-warn { border-left-color: var(--sb-warn); }
      .sb-banner-bad { border-left-color: var(--sb-bad); }
      .sb-banner-text {
        margin: 8px 0 0 0;
        font-size: 15px;
        line-height: 1.55;
        max-width: 90ch;
        font-variant-numeric: tabular-nums;
      }
      .sb-tag-row { display: flex; flex-wrap: wrap; gap: 6px; margin: 0 0 14px 0; }
      .sb-deep-empty {
        border: 1px dashed var(--sb-border-strong);
        border-radius: var(--sb-radius);
        padding: 28px 24px;
        text-align: center;
      }
      .sb-deep-empty h4 { margin: 0 0 6px 0; font-size: 16px; font-weight: 650; }
      .sb-deep-empty p { margin: 0 auto 16px auto; max-width: 64ch; color: var(--sb-muted); }
      .sb-deep-note { margin: 0; font-size: 13px; color: var(--sb-muted); }
      .sb-key-table { max-height: 420px; overflow: auto; margin: 12px 0; }

      /* Verdict cards */
      .sb-verdict-grid {
        display: grid;
        grid-template-columns: repeat(auto-fit, minmax(340px, 1fr));
        gap: 12px;
        margin: 0 0 16px 0;
      }
      .sb-verdict-card {
        border: 1px solid var(--sb-border);
        border-left: 3px solid var(--sb-border-strong);
        border-radius: var(--sb-radius-sm);
        padding: 16px 18px;
        background: var(--sb-surface);
      }
      .sb-verdict-strong { border-left-color: var(--sb-good); }
      .sb-verdict-moderate { border-left-color: var(--sb-warn); }
      .sb-verdict-weak { border-left-color: var(--sb-border-strong); }
      .sb-verdict-uneval { border-left-color: var(--sb-border-strong); }
      .sb-verdict-head {
        display: flex;
        justify-content: space-between;
        gap: 12px;
        align-items: flex-start;
        margin-bottom: 8px;
      }
      .sb-verdict-head h4 { margin: 0; color: var(--sb-text); font-size: 16px; font-weight: 700; word-break: break-word; }
      .sb-verdict-badge {
        display: inline-block;
        padding: 3px 10px;
        border-radius: 999px;
        font-size: 12.5px;
        font-weight: 700;
        white-space: nowrap;
        border: 1px solid var(--sb-border);
        background: var(--sb-neutral-bg);
        color: var(--sb-neutral);
      }
      .sb-verdict-strong .sb-verdict-badge { background: var(--sb-good-bg); border-color: var(--sb-good-line); color: var(--sb-good); }
      .sb-verdict-moderate .sb-verdict-badge { background: var(--sb-warn-bg); border-color: var(--sb-warn-line); color: var(--sb-warn); }
      .sb-verdict-metric { display: flex; flex-wrap: wrap; align-items: baseline; gap: 6px 12px; margin: 0 0 8px 0; }
      .sb-verdict-auc {
        font-size: 24px;
        font-weight: 700;
        font-variant-numeric: tabular-nums;
        color: var(--sb-text);
        line-height: 1.15;
      }
      .sb-verdict-ci { font-size: 13px; color: var(--sb-muted); font-variant-numeric: tabular-nums; }
      .sb-verdict-why { margin: 0 0 12px 0; color: var(--sb-text); font-size: 13.5px; line-height: 1.5; }
      .sb-verdict-pills { display: flex; flex-wrap: wrap; gap: 6px; margin: 0 0 10px 0; }
      .sb-verdict-pills .sb-status-pill { font-size: 12px; padding: 2px 9px; border-radius: 4px; white-space: normal; }
      .sb-pill-key { font-weight: 700; margin-right: 5px; }
      .sb-pill-key::after { content: ':'; }
      .sb-verdict-list { margin: 0 0 8px 1.1rem; padding: 0; font-size: 13px; color: var(--sb-muted); }
      .sb-verdict-list li { margin-bottom: 5px; }

      /* Tables */
      table.table, .shiny-table, table.dataTable { font-size: 13px; font-variant-numeric: tabular-nums; }
      .shiny-table > thead > tr > th, table.dataTable thead th {
        font-size: 12px;
        font-weight: 600;
        color: var(--sb-muted);
        border-bottom: 1px solid var(--sb-border-strong) !important;
        white-space: nowrap;
      }
      .shiny-table > tbody > tr > td, table.dataTable tbody td { border-top: 1px solid var(--sb-border) !important; }
      .sb-table-scroll { overflow-x: auto; }
      .sb-conf-table { width: 100%; border-collapse: collapse; margin: 0 0 12px 0; }
      .sb-conf-table th {
        text-align: left;
        font-size: 12px;
        font-weight: 600;
        color: var(--sb-muted);
        padding: 6px 12px 6px 0;
        border-bottom: 1px solid var(--sb-border-strong);
      }
      .sb-conf-table td { padding: 8px 12px 8px 0; border-bottom: 1px solid var(--sb-border); font-size: 13.5px; vertical-align: top; }
      .sb-conf-table td:first-child { font-weight: 600; }
      pre, .shiny-text-output {
        background: var(--sb-surface);
        border: 1px solid var(--sb-border);
        border-radius: var(--sb-radius-sm);
        color: var(--sb-text);
        font-size: 12.5px;
      }
      .shiny-output-error-validation { color: var(--sb-muted); font-size: 13.5px; }
      .shiny-text-output:empty { display: none; }
    "))
  ),

  shiny::div(
    class = "sb-header",
    shiny::div(
      shiny::tags$h1(class = "sb-brand-title", "SigBenchR"),
      shiny::tags$p(
        class = "sb-brand-sub",
        "Immunotherapy Gene Signature Benchmarking"
      )
    ),
    shiny::div(
      class = "sb-header-meta",
      shiny::span(class = "sb-badge", paste0("v", .sigbenchr_version)),
      shiny::span(
        class = "sb-badge sb-badge-warn",
        "Research use only - not a clinical decision tool"
      ),
      shiny::tags$details(
        class = "sb-export",
        shiny::tags$summary("Export \u25be"),
        shiny::div(
          class = "sb-export-menu",
          shiny::downloadButton(
            "download_report", "HTML report",
            class = "btn-default btn-sm"
          ),
          shiny::downloadButton(
            "download_manifest", "Manifest (JSON)",
            class = "btn-default btn-sm"
          ),
          shiny::downloadButton(
            "download_pub_bundle", "Publication bundle (.zip)",
            class = "btn-default btn-sm"
          )
        )
      )
    )
  ),
  shiny::uiOutput("stale_note"),
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 4,
      shiny::div(
        class = "sb-actions",
        shiny::actionButton(
          "run", "Run Benchmark",
          class = "btn-primary btn-block",
          width = "100%"
        ),
        shiny::uiOutput("selection_line"),
        shiny::div(
          class = "sb-stress",
          shiny::tags$p(class = "sb-stress-title", "Optional stress tests"),
          shiny::checkboxInput("compute_null", "Null & Co-expression Test", FALSE),
          shiny::checkboxInput("stress_purity", "Purity & Infiltration Adjustment", FALSE),
          shiny::checkboxInput("stress_transfer", "Cross-Cohort Threshold Transfer", FALSE),
          shiny::tags$p(
            class = "sb-hint",
            "Off by default for a fast first look. A test you skip can be started later from its own tab, without a new benchmark."
          ),
          shiny::actionButton(
            "run_publication", "Run All Stress Tests (Publication Mode)",
            class = "btn-default btn-block", width = "100%"
          )
        )
      ),
      shiny::tags$details(
        class = "sb-acc",
        open = NA,
        shiny::tags$summary("1. Cohorts"),
        shiny::div(
          class = "sb-chip-row",
          shiny::actionButton("cohort_f_all", "All", class = "btn-default btn-sm"),
          shiny::actionButton("cohort_f_melanoma", "Melanoma only", class = "btn-default btn-sm"),
          shiny::actionButton("cohort_f_urothelial", "Urothelial", class = "btn-default btn-sm"),
          shiny::actionButton("cohort_f_renal", "Renal", class = "btn-default btn-sm"),
          shiny::actionButton("cohort_f_pan_ici", "Pan-ICI (PD-1 / PD-L1)", class = "btn-default btn-sm")
        ),
        shiny::uiOutput("cohort_picker"),
        shiny::uiOutput("gene_bg_banner"),
        shiny::tags$p(
          class = "sb-hint",
          "Bundled ICI cohorts are a demo gene subset (~2.8k genes). Full transcriptomes are optional via fetch_all_cohorts() (artifacts hosted on Zenodo); the app never downloads automatically."
        ),
        shiny::tags$p(
          class = "sb-hint",
          "Default selection is melanoma cohorts in the active pool (bundled demos; liu_2019 only if cached). Cached non-melanoma remotes (imvigor210_2018, braun_2020) appear as unchecked options. Cohorts that are not downloaded are listed without a checkbox and cannot be selected until fetch_all_cohorts()."
        ),
        if (isTRUE(.sigbenchr_allow_upload)) {
          shiny::tags$details(
            class = "sb-acc",
            shiny::tags$summary("Upload local cohort (CSV/TSV)"),
            shiny::fileInput("upload_expr", "Expression matrix (CSV/TSV)", accept = c(".csv", ".tsv", ".txt")),
            shiny::fileInput("upload_meta", "Clinical metadata (CSV/TSV)", accept = c(".csv", ".tsv", ".txt")),
            shiny::checkboxInput("upload_genes_in_rows", "Genes in rows", TRUE),
            shiny::selectInput(
              "upload_gene_id_type", "Gene ID type",
              choices = c("HGNC", "Ensembl", "other"), selected = "HGNC"
            ),
            shiny::selectInput(
              "upload_normalization", "Normalization",
              choices = c("TPM", "FPKM", "normalized_counts", "log_normalized", "other"),
              selected = "TPM"
            ),
            shiny::selectInput(
              "upload_scale", "Scale",
              choices = c("linear", "log2"), selected = "log2"
            ),
            shiny::selectInput(
              "upload_species", "Species",
              choices = c("human", "mouse"), selected = "human"
            ),
            shiny::textInput("upload_sample_id_col", "sample_id column", value = "sample_id"),
            shiny::textInput("upload_response_col", "response column", value = "response_label"),
            shiny::textInput("upload_dataset_name", "Cohort name", value = "user_cohort"),
            shiny::actionButton("upload_add", "Validate and add cohort", class = "btn-info"),
            shiny::verbatimTextOutput("upload_status")
          )
        } else {
          shiny::tags$p(
            class = "sb-note",
            "Local cohort upload is enabled only via SigBenchR::run_app(allow_upload = TRUE)."
          )
        },
        shiny::tags$details(
          class = "sb-acc",
          shiny::tags$summary("Cohort registry"),
          shiny::selectInput(
            "registry_cohort", "Registered cohorts",
            choices = tryCatch(
              SigBenchR::format_cohort_choice_labels(),
              error = function(e) c("van_allen_2015", "hugo_2016", "riaz_2017", "gide_2019")
            )
          ),
          shiny::actionButton("registry_load", "Load from registry", class = "btn-default btn-sm"),
          shiny::verbatimTextOutput("registry_status")
        )
      ),
      shiny::tags$details(
        class = "sb-acc",
        open = NA,
        shiny::tags$summary("2. Signatures"),
        shiny::tags$input(
          type = "search",
          class = "sb-search",
          id = "sb_sig_search",
          placeholder = "Search signatures (name or biology)",
          `aria-label` = "Search signatures",
          oninput = "sbFilterSignatures(this.value);"
        ),
        shiny::div(
          class = "sb-chip-row",
          shiny::actionButton("sig_p_core", "Core 9", class = "btn-default btn-sm"),
          shiny::actionButton("sig_p_full", "Full 29", class = "btn-default btn-sm"),
          shiny::actionButton("sig_p_controls", "+ Controls", class = "btn-default btn-sm"),
          shiny::actionButton("sig_p_clear", "Clear", class = "btn-default btn-sm")
        ),
        .sb_signature_picker(.sb_default_signatures),
        shiny::tags$details(
          class = "sb-acc",
          shiny::tags$summary("Notes on choosing signatures"),
          shiny::tags$p(
            class = "sb-hint",
            "T_Cell_Inflamed_GEP recovers the published Ayers linear predictor only with method = mean on log2 expression; zscore/rank/ss_rank reuse weight magnitudes after transforms (related, not assay-equivalent to NanoString nCounter)."
          ),
          shiny::tags$p(
            class = "sb-hint",
            "Include at least one NegCtrl_* signature when you want specificity checks on the Verdict cards. PosCtrl_* genes show whether a cohort carries a known immune signal at all."
          ),
          shiny::tags$p(
            class = "sb-hint",
            "Every added signature enlarges the FDR family, and T-cell / IFN-gamma signatures are strongly correlated with each other."
          )
        ),
        shiny::tags$details(
          class = "sb-acc",
          shiny::tags$summary("Signature biology and known limits"),
          shiny::uiOutput("sig_context_panel")
        ),
        shiny::tags$details(
          class = "sb-acc",
          shiny::tags$summary("Custom signature"),
          shiny::textAreaInput(
            "custom_genes",
            "Custom signature (optional)",
            rows = 3,
            placeholder = "Separate genes by comma, space, or newline"
          ),
          shiny::tags$details(
            class = "sb-acc",
            shiny::tags$summary("Optional signed custom (genes_up / genes_down)"),
            shiny::textAreaInput(
              "custom_genes_up",
              "Up-regulated genes (genes_up)",
              rows = 2,
              placeholder = "e.g. IFNG, CXCL9, STAT1"
            ),
            shiny::textAreaInput(
              "custom_genes_down",
              "Down-regulated genes (genes_down)",
              rows = 2,
              placeholder = "e.g. VEGFA, TGFB1"
            )
          ),
          shiny::tags$p(
            class = "sb-hint",
            "Custom signatures appear as \"Custom\" in Jaccard and DeLong selectors; derived_from is omitted (independent = NA)."
          )
        )
      ),
      shiny::tags$details(
        class = "sb-acc",
        open = NA,
        shiny::tags$summary("3. Method and clinical policy"),
        shiny::checkboxGroupInput(
          "methods", "Scoring methods",
          choices = c("mean", "zscore", "median", "rank", "ss_rank"),
          selected = c("zscore", "mean")
        ),
        shiny::radioButtons(
          "direction", "Custom signature direction",
          choices = c("High = responder (<)" = "<", "Low = responder (>)" = ">"),
          selected = "<"
        ),
        shiny::radioButtons(
          "sd_handling", "SD policy",
          choices = c(
            "Exclude SD [CR/PR vs PD]" = "exclude",
            "ORR [CR/PR vs SD/PD]" = "as_0",
            "DCR [CR/PR/SD vs PD]" = "as_1"
          ),
          selected = "exclude"
        ),
        shiny::radioButtons(
          "precision", "Null test precision",
          choices = c(
            "Publication (B = 1000)" = "publication",
            "Fast preview (B = 200)" = "fast"
          ),
          selected = "publication"
        ),
        shiny::tags$p(
          class = "sb-hint",
          "Applies to the Null & Co-expression Test. Fast preview only lowers the number of null permutations. Its smallest possible p-value is 1/201, so FDR-adjusted null results can be missed; rerun with Publication before reporting. Cross-validation repeats and cutoff bootstraps are never reduced."
        )
      ),
      shiny::tags$details(
        class = "sb-acc",
        shiny::tags$summary("4. Advanced statistical settings"),
        shiny::sliderInput("coverage_threshold", "Coverage threshold", 0.5, 1, 0.70, 0.05),
        shiny::sliderInput(
          "sensitivity_threshold",
          "Leave-one-out robustness delta threshold",
          0.05, 0.3, 0.10, 0.01
        ),
        shiny::tags$p(
          class = "sb-hint",
          "Default 0.10 marks genes whose LOO delta-AUC exceeds this pre-specified cutoff; choose before inspecting results."
        ),
        shiny::checkboxInput("compute_pr", "PR-AUC", TRUE),
        shiny::checkboxInput("compute_pr_ci", "PR-AUC bootstrap confidence interval (slower)", FALSE),
        shiny::numericInput("n_boot", "PR bootstrap (n_boot)", value = 200, min = 0, max = 2000, step = 50),
        shiny::numericInput("n_perm", "Null B", value = 1000, min = 10, max = 2000, step = 50),
        shiny::checkboxInput(
          "match_expression",
          "Null: expression-matched sampling (recommended for calibration)",
          FALSE
        ),
        shiny::tags$p(
          class = "sb-hint",
          "When OFF, null draws ignore expression/SD matching. Methodology vignette recommends match_expression = TRUE for stricter calibration."
        ),
        shiny::checkboxInput(
          "compute_sd_sensitivity",
          "SD-policy spectrum sensitivity (exclude / ORR / DCR)",
          FALSE
        ),
        shiny::numericInput("seed", "Seed", value = 42, min = 1, step = 1)
      )
    ),
    shiny::mainPanel(
      width = 8,
      shiny::div(
        class = "sb-running", role = "status",
        shiny::tags$h3("Running the benchmark"),
        shiny::tags$p("Scoring cohorts and running the selected tests. The current step is shown at the bottom right.")
      ),
      shiny::uiOutput("kpi_strip"),
      shiny::conditionalPanel(
      condition = "input.run > 0 || input.run_publication > 0",
      shiny::tabsetPanel(
        id = "main_tabs",
        shiny::tabPanel(
          "Summary & Verdicts",
          shiny::div(
            class = "sb-q",
            shiny::uiOutput("q_cohorts"),
            shiny::tags$details(
              class = "sb-acc",
              shiny::tags$summary("Show cohorts in this run"),
              shiny::div(class = "sb-table-scroll", shiny::tableOutput("cohort_used_table"))
            )
          ),
          shiny::div(
            class = "sb-q",
            shiny::uiOutput("q_signal"),
            shiny::div(
              class = "sb-tab-toolbar",
              shiny::tags$h4(class = "sb-section", style = "margin: 0;", "Verdict per signature"),
              shiny::div(
                class = "sb-seg",
                shiny::radioButtons(
                  "heatmap_method", "Active view method",
                  choices = c("zscore", "mean"), selected = "zscore",
                  inline = TRUE
                )
              )
            ),
            shiny::uiOutput("verdict_cards"),
            shiny::tags$details(
              class = "sb-acc",
              open = NA,
              shiny::tags$summary("AUC heatmap by cohort"),
              shiny::uiOutput("heatmap_ui")
            ),
            shiny::tags$details(
              class = "sb-acc",
              shiny::tags$summary("Results table (ROC-AUC, PR-AUC & Null Permutation FDR)"),
            shiny::tags$details(
              class = "sb-acc",
              shiny::tags$summary("Statistical column glossary (raw vs BH-adjusted p-values, PR diagnostics & background universe)"),
              shiny::tags$ul(
                shiny::tags$li(shiny::tags$strong("auc / auc_ci_low / auc_ci_high:"), " DeLong ROC-AUC point estimate and 95% confidence interval."),
                shiny::tags$li(shiny::tags$strong("pr_auc / pr_ci_low / pr_ci_high / pr_baseline:"), " Precision-Recall AUC, stratified bootstrap 95% CI, and positive-class prevalence baseline (n_pos / n)."),
                shiny::tags$li(shiny::tags$strong("small_positive_class / ci_unreliable / n_boot_valid:"), " PR-AUC diagnostic flags: warns when n_pos < 5 (or n_neg < 5) or when tie fraction / valid bootstrap replicates make the PR bootstrap CI unstable."),
                shiny::tags$li(shiny::tags$strong("null_p (Raw) vs null_p_adj_bh (Within-Method BH) vs null_p_adj_bh_global (Global BH):"), " Empirical random-gene permutation p-value (raw), Benjamini-Hochberg FDR adjusted within each scoring method, and BH-adjusted globally across all tested methods x signatures x cohorts."),
                shiny::tags$li(shiny::tags$strong("null_p_label / null_concordance:"), " Label-permutation p-value (signature fixed, response labels permuted) and whether it agrees with null_p at raw p = 0.05. competitive_only means the signature beats random gene sets but its association with response is not supported by label permutation."),
                shiny::tags$li(shiny::tags$strong("rho_bar_obs / rho_bar_null_mean:"), " Mean inter-gene correlation of the signature vs. the random gene sets. A large gap means the random sets are not structurally comparable to the signature."),
                shiny::tags$li(shiny::tags$strong("background_type:"), " Null sampling universe classification (Subsampled panel cohort: n < 10,000 genes; Intermediate: 10,000-14,999; Full transcriptome: n >= 15,000; or Partial ortholog-mapped subset).")
              )
            ),
              shiny::div(
                class = "sb-table-scroll",
                if (requireNamespace("DT", quietly = TRUE)) {
                  DT::DTOutput("table")
                } else {
                  shiny::tableOutput("table_fallback")
                }
              )
            )
          ),
          shiny::div(
            class = "sb-q",
            shiny::uiOutput("q_null"),
            shiny::conditionalPanel("output.null_state != 'ready'", .sb_stress_button("null")),
            shiny::uiOutput("overview_stat_alerts"),
            shiny::tags$details(
              class = "sb-acc",
              shiny::tags$summary("Show both null tests per cohort"),
              shiny::tags$p(
                class = "sb-hint",
                "Raw, unadjusted p-values for the active view method. Random-gene p compares the signature with same-sized random gene sets; label-permutation p shuffles the response labels and keeps the signature fixed. Gene correlation is the mean pairwise correlation between genes."
              ),
              shiny::div(class = "sb-table-scroll", shiny::tableOutput("null_compare_table"))
            )
          ),
          shiny::div(
            class = "sb-q",
            shiny::uiOutput("q_confounding"),
            shiny::uiOutput("confounding_table"),
            shiny::conditionalPanel("output.purity_state != 'ready'", .sb_stress_button("purity")),
            shiny::tags$a(
              class = "sb-q-link",
              onclick = "sbGoTab('Biological Depth');",
              "Open adjusted models in Biological Depth \u2192"
            )
          ),
          shiny::div(
            class = "sb-q",
            shiny::uiOutput("q_cutoff"),
            shiny::tags$details(
              class = "sb-acc",
              open = NA,
              shiny::tags$summary("Balanced accuracy of a transferred cutoff, all cohort pairs"),
              shiny::conditionalPanel(
                "output.transfer_state == 'ready'",
                shiny::plotOutput("threshold_overview_plot", height = "380px")
              ),
              shiny::conditionalPanel(
                "output.transfer_state != 'ready'",
                .sb_stress_button("transfer")
              )
            ),
            shiny::tags$a(
              class = "sb-q-link",
              onclick = "sbGoTab('Biological Depth');",
              "Open per-signature cutoff transfer in Biological Depth \u2192"
            )
          )
        ),
        shiny::tabPanel(
          "Cohort & Method Performance",
          shiny::tabsetPanel(
            id = "perf_tabs", type = "pills",
            shiny::tabPanel(
              "Across Cohorts & Cancer Types",
              shiny::div(
                class = "sb-panel-block",
                .sb_why("A signature is only useful if it predicts response in more than one cohort, and it is only shown to work in the cancer types it was tested in."),
                shiny::div(
                  class = "sb-inline-controls",
                  shiny::selectInput("forest_sig", "Signature", choices = c("Cytokine-5", "IFNG6"))
                ),
                shiny::uiOutput("cohort_takeaway"),
                shiny::plotOutput("forest_plot", height = "340px"),
                shiny::div(class = "sb-key-table", shiny::tableOutput("cohort_key_table")),
                .sb_detail(
                  "Detailed Statistical Table",
                  shiny::tags$h4(class = "sb-section", "All columns for this signature"),
                  .sb_table_ui("cohort_detail_table"),
                  shiny::tags$h4(class = "sb-section", "Weighted summary (n + inverse-variance, Q, I2)"),
                  shiny::checkboxInput(
                    "stratify_by",
                    "Stratify by cancer type / treatment / endpoint (stratify_by)",
                    TRUE
                  ),
                  shiny::checkboxInput(
                    "include_nonindependent",
                    "Include Custom / non-independent signatures in summary",
                    FALSE
                  ),
                  .sb_table_ui("summary_table", "summary_fallback")
                ),
                .sb_detail(
                  "ROC curves",
                  shiny::selectInput(
                    "roc_dataset", "Cohort",
                    choices = c("van_allen_2015", "hugo_2016", "riaz_2017", "gide_2019")
                  ),
                  shiny::plotOutput("roc_plot", height = "420px")
                ),
                .sb_detail(
                  "Do signatures rise and fall together across cohorts? (AUC correlation)",
                  .sb_table_ui("corr_table", "corr_fallback")
                )
              )
            ),
            shiny::tabPanel(
              "Scoring Method Sensitivity",
              shiny::div(
                class = "sb-panel-block",
                .sb_why("If the conclusion changes with the way genes are averaged into a score, it reflects the scoring choice and not only the biology."),
                shiny::uiOutput("method_takeaway"),
                shiny::uiOutput("method_plot_ui"),
                shiny::div(class = "sb-key-table", shiny::tableOutput("method_key_table")),
                .sb_detail("Detailed Statistical Table", .sb_table_ui("sensitivity_table", "sensitivity_fallback")),
                .sb_detail(
                  "Does the handling of stable disease matter? (SD policy)",
                  shiny::tags$p(
                    class = "sb-hint",
                    "Re-runs exclude / ORR / DCR policies when enabled in Advanced settings."
                  ),
                  .sb_table_ui("sd_sensitivity_table", "sd_sensitivity_fallback")
                ),
                .sb_detail(
                  "Compare two signatures in one cohort (paired DeLong)",
                  shiny::div(
                    class = "sb-inline-controls",
                    shiny::selectInput(
                      "cmp_dataset", "Dataset",
                      choices = c("van_allen_2015", "hugo_2016", "riaz_2017", "gide_2019")
                    ),
                    shiny::selectInput("cmp_sig1", "Signature 1", choices = c("Cytokine-5", "IFNG6")),
                    shiny::selectInput("cmp_sig2", "Signature 2", choices = c("IFNG6", "Cytokine-5")),
                    shiny::actionButton("run_cmp", "Compare", class = "btn-primary")
                  ),
                  shiny::verbatimTextOutput("cmp_status"),
                  shiny::tags$p(
                    class = "sb-hint",
                    "For a single comparison, p_adj_bh equals the raw p-value (p_adj_bh == p_value)."
                  ),
                  .sb_table_ui("cmp_table", "cmp_fallback")
                ),
                .sb_detail(
                  "How many genes do the signatures share? (Jaccard overlap)",
                  .sb_table_ui("jaccard_table", "jaccard_fallback")
                )
              )
            )
          )
        ),
        shiny::tabPanel(
          "Biological Depth",
          shiny::div(
            class = "sb-panel-block",
            shiny::div(
              class = "sb-tab-toolbar", style = "margin: 0;",
              shiny::div(
                class = "sb-inline-controls", style = "margin: 0;",
                shiny::selectInput("beyond_inf_sig", "Signature", choices = c("Cytokine-5", "IFNG6"))
              ),
              shiny::div(
                shiny::actionButton("run_deep", "Run All Depth Tests", class = "btn-primary"),
                shiny::uiOutput("deep_note")
              )
            )
          ),
          shiny::tabsetPanel(
            id = "depth_tabs", type = "pills",
            shiny::tabPanel(
              "Immune & Purity Axes",
              shiny::div(
                class = "sb-panel-block",
                .sb_why("A signature that closely follows CD8 T cells or tumor purity may only be measuring how much immune tissue the biopsy contains."),
                shiny::uiOutput("axes_verdict"),
                shiny::uiOutput("ref_axes_ui"),
                .sb_detail(
                  "Detailed Statistical Table",
                  shiny::tags$p(
                    class = "sb-hint",
                    "Asterisk marks circular gene overlap with a reference axis. Tumor_Purity is estimated from RNA (higher = purer); immune signatures usually correlate negatively with it."
                  ),
                  .sb_table_ui("ref_axes_table", "ref_axes_fallback")
                )
              )
            ),
            shiny::tabPanel(
              "Beyond Infiltration",
              shiny::div(
                class = "sb-panel-block",
                .sb_why("CD8 infiltration alone already predicts response in some cohorts. A new signature has to add something to it."),
                .sb_deep_pane(
                  "Tests whether the signature improves prediction of response in a model that already contains T-cell infiltration.",
                  "purity",
                  shiny::uiOutput("beyond_inf_verdict"),
                  shiny::plotOutput("beyond_inf_plot", height = "300px"),
                  shiny::selectInput(
                    "beyond_inf_axis", "Reference infiltration axis",
                    choices = c("CD8_T_Cell", "IFN_Gamma", "Cytotoxicity"),
                    selected = "CD8_T_Cell"
                  ),
                  shiny::uiOutput("beyond_inf_alerts"),
                  .sb_detail(
                    "Detailed Statistical Table",
                    shiny::uiOutput("beyond_inf_summary"),
                    .sb_table_ui("beyond_inf_table", "beyond_inf_fallback"),
                    shiny::tags$details(
                      class = "sb-acc",
                      shiny::tags$summary("Diagnostic field explanations (EPV, VIF, BH-adjusted LRT, Stouffer Z & analysis status)"),
                      shiny::tags$ul(
                        shiny::tags$li(shiny::tags$strong("lrt_p (Raw) vs lrt_p_adj_bh (BH-adjusted FDR):"), " Likelihood-ratio test p-value before and after Benjamini-Hochberg correction across evaluated cohorts. Independent value requires lrt_p_adj_bh < 0.05."),
                        shiny::tags$li(shiny::tags$strong("delta_auc_combined / sd_delta_auc / [delta_min, delta_max]:"), " Paired cross-validated test AUC gain of the combined model over infiltration alone, with repeat-level standard deviation and Repeat SD / Range (min-max) across 5-repeat CV (preprocessing fit strictly inside each training fold; formal 95% CI requires >= 20 repeats)."),
                        shiny::tags$li(shiny::tags$strong("epv (Events Per Variable) & low_epv:"), " min(n_pos, n_neg) / 2 for the 2-predictor logistic model. When EPV < 5, maximum-likelihood estimates are exploratory."),
                        shiny::tags$li(shiny::tags$strong("vif (Variance Inflation Factor) & high_collinearity:"), " 1 / (1 - r^2) between signature and reference infiltration axis. VIF >= 5 warns of multicollinearity; VIF >= 10 aborts coefficient estimation as collinearity failure."),
                        shiny::tags$li(shiny::tags$strong("direction_conflict & combined_lrt_p (Directional Stouffer Z):"), " Cross-cohort synthesis uses sample-size weighted directional Stouffer Z on raw (unadjusted) lrt_p so opposite-sign effects cancel. Treat combined_lrt_p as unadjusted synthesis; Tier-1 independent-value claims require lrt_p_adj_bh < 0.05 (n_independent / adds_independent_value).")
                      )
                    )
                  )
                )
              )
            ),
            shiny::tabPanel(
              "Beyond Tumor Purity",
              shiny::div(
                class = "sb-panel-block",
                .sb_why("Samples with little tumor and much stroma look immune-rich. If purity explains the signal, the signature says little about the tumor itself."),
                .sb_deep_pane(
                  "Tests whether the signature still predicts response after adjusting for tumor purity estimated from the same RNA.",
                  "purity",
                  shiny::uiOutput("beyond_purity_verdict"),
                  shiny::uiOutput("beyond_purity_body"),
                  .sb_detail("How to read this, and which cohorts were left out", shiny::uiOutput("beyond_purity_summary"))
                )
              )
            ),
            shiny::tabPanel(
              "Cross-Cohort Threshold Transfer",
              shiny::div(
                class = "sb-panel-block",
                .sb_why("AUC only needs patients to be ranked correctly. A clinical cutoff also needs scores to sit on the same scale in the next cohort."),
                .sb_deep_pane(
                  "Learns a cutoff in one cohort, applies it unchanged to another, and checks whether it still separates responders.",
                  "transfer",
                  shiny::uiOutput("transfer_verdict"),
                  shiny::plotOutput("threshold_transfer_plot", height = "400px"),
                  .sb_detail(
                    "Detailed Statistical Table",
                    shiny::tags$p(
                      class = "sb-hint",
                      "Always computed with mean log2 scores, whatever method is selected, because zscore and rank are already cohort-relative. Standardized transfer needs the whole test cohort, so it cannot score a single new patient."
                    ),
                    shiny::uiOutput("threshold_transfer_summary"),
                    shiny::div(class = "sb-table-scroll", shiny::tableOutput("threshold_transfer_table"))
                  )
                )
              )
            )
          ),
          shiny::div(
            class = "sb-panel-block",
            shiny::tags$h4(class = "sb-section", "More analyses"),
            .sb_detail(
              "Which genes drive the signal? (leave-one-out)",
              shiny::selectInput("gene_contrib_sig", "Signature", choices = c("Cytokine-5", "IFNG6")),
              shiny::tags$p(
                class = "sb-hint",
                "Leave-one-out delta-AUC = full_auc - loo_auc across cohorts in the last run snapshot. Positive delta-AUC identifies signal drivers."
              ),
              shiny::plotOutput("gene_contrib_plot", height = "340px"),
              .sb_table_ui("gene_contrib_table", "gene_contrib_fallback")
            ),
            .sb_detail(
              "Does the signature relate to survival? (Cox HR & Log-rank FDR)",
              shiny::tags$p(
                class = "sb-hint",
                "Evaluated when sample_meta has time-to-event columns (os_time / os_event; months). Bundled melanoma cohorts include OS (riaz_2017 / gide_2019 also PFS); remote Zenodo cohorts (imvigor210_2018, braun_2020, liu_2019) carry OS/PFS after fetch. Continuous Cox PH (p_adj_bh) uses direction-oriented scores (lower_better for direction=negative); median_surv_high / median_surv_low and Log-rank use raw (unflipped) expression strata. BH families are separate for Cox vs Log-rank; Schoenfeld ph_p is left unadjusted as a model diagnostic."
              ),
              shiny::uiOutput("survival_alerts"),
              .sb_table_ui("survival_table", "survival_fallback")
            )
          )
        ),
        shiny::tabPanel(
          "Report & Reproducibility",
          shiny::tags$p(class = "sb-lead", "Everything needed to check and repeat this run: gene coverage, the R code for the locked snapshot, and a Methods paragraph with the rules MD5 and reproducibility hash."),
          shiny::div(
            class = "sb-panel-block",
            shiny::tags$h4(class = "sb-section", "Gene coverage and missing genes"),
            shiny::tags$p(
              class = "sb-hint",
              "Per signature x cohort: genes found/total, coverage percent, and missing_genes."
            ),
            if (requireNamespace("DT", quietly = TRUE)) {
              DT::DTOutput("coverage_table")
            } else {
              shiny::tableOutput("coverage_fallback")
            }
          ),
          shiny::div(
            class = "sb-panel-block",
            shiny::tags$h4(class = "sb-section", "Copyable R code"),
            shiny::tags$p(
              class = "sb-hint",
              "Generated from the last run snapshot parameters; does not drift with live inputs."
            ),
            shiny::textAreaInput(
              "r_code_text",
              label = NULL,
              value = "",
              rows = 16,
              width = "100%"
            ),
            shiny::tags$button(
              "Copy code",
              id = "copy_r_code",
              class = "btn btn-default",
              type = "button",
              onclick = "sigbenchrCopyRcode();"
            )
          ),
          shiny::div(
            class = "sb-panel-block",
            shiny::tags$h4(class = "sb-section", "Manuscript Methods paragraph"),
            shiny::tags$p(
              class = "sb-hint",
              "Copy-paste Methods + Limitations from the locked snapshot (rules MD5 + reproducibility hash)."
            ),
            shiny::verbatimTextOutput("methods_paragraph_text"),
            shiny::tags$h4(class = "sb-section", "Scientific limits and provenance"),
            shiny::tags$ul(
              shiny::tags$li("Research exploration tool only; not designed for clinical decisions."),
              shiny::tags$li("Bundled datasets_ici are melanoma demo gene subsets with OS(/PFS); registry adds remote urothelial/RCC/melanoma full transcriptomes via fetch_cohort()."),
              shiny::tags$li("Plots, R code, and HTML report are driven only by the results() snapshot (res, sigs, params)."),
              shiny::tags$li("Cytokine-5 includes derived_from (independent = FALSE); IFNG6 / Random3 are independent; Custom is independent = NA."),
              shiny::tags$li("B7_Immune_Exclusion, Checkpoint_Axis, and Myeloid_Suppression are curator-assembled pathway axes (category = curated_axis), not published prognostic ICI scores.")
            )
          )
        )
      ))
    )
  )
)

server <- function(input, output, session) {
  # Shiny varsayilani gercek ICI kohortlari; sentetik demo_A/demo_B testlerde kalir.
  # Kullanici kohortlari (yalniz allow_upload = TRUE) reactiveVal ile eklenir;
  # snapshot kilidi current_params / results ile korunur.
  user_datasets <- shiny::reactiveVal(list())

  # Cohort-only results (prepared matrices, ESTIMATE purity, fingerprints) are
  # reused within this session. Keys are content digests, so changing signatures
  # reuses them and changing data does not.
  cohort_cache <- SigBenchR::new_session_cache()
  .cached <- function(expr) SigBenchR::with_session_cache(cohort_cache, expr)
  upload_status_msg <- shiny::reactiveVal("")
  registry_status_msg <- shiny::reactiveVal("")

  # Session-start local cache probe only (never hits the network).
  cached_full_cohorts <- local({
    out <- list()
    reg_ids <- tryCatch(
      as.character(SigBenchR::list_cohort_registry()$cohort_id),
      error = function(e) names(datasets_ici)
    )
    for (cid in unique(c(names(datasets_ici), reg_ids))) {
      ds <- tryCatch(
        suppressMessages(
          SigBenchR::load_cohort(
            cid,
            prefer_full = TRUE,
            allow_subset_fallback = FALSE
          )
        ),
        error = function(e) NULL
      )
      if (!is.null(ds) && isFALSE(ds$info$is_subset)) {
        out[[cid]] <- ds
      }
    }
    out
  })

  output$upload_status <- shiny::renderText(upload_status_msg())
  output$registry_status <- shiny::renderText(registry_status_msg())

  active_dataset_pool <- shiny::reactive({
    base <- datasets_ici
    for (nm in names(cached_full_cohorts)) {
      base[[nm]] <- cached_full_cohorts[[nm]]
    }
    c(base, user_datasets())
  })

  # The cohort picker is drawn by the server because the selectable set
  # depends on the local cache probe and on cohorts added during the session.
  # The counter only forces a redraw; it never touches the R RNG stream.
  cohort_picker_state <- shiny::reactiveVal(NULL)
  cohort_table <- shiny::reactive(.sb_cohort_table(active_dataset_pool()))

  .refresh_cohort_checkboxes <- function(selected = NULL) {
    pool_ids <- names(shiny::isolate(active_dataset_pool()))
    user_ids <- names(shiny::isolate(user_datasets()))
    st <- .cohort_ui_state(
      available_ids = pool_ids,
      extra_ids = user_ids
    )
    if (is.null(selected)) {
      selected <- st$selected
    } else {
      selected <- intersect(as.character(selected), pool_ids)
      selected <- intersect(selected, unname(st$choices))
    }
    if (length(selected) < 1L) {
      selected <- st$selected
    }
    prev <- shiny::isolate(cohort_picker_state())
    cohort_picker_state(list(
      selected = selected,
      tick = if (is.null(prev)) 1L else prev$tick + 1L
    ))
  }

  output$cohort_picker <- shiny::renderUI({
    st <- cohort_picker_state()
    tbl <- cohort_table()
    selected <- if (is.null(st)) {
      # First draw: same default as .refresh_cohort_checkboxes(selected = NULL)
      .cohort_ui_state(
        available_ids = tbl$id[tbl$available],
        extra_ids = shiny::isolate(names(user_datasets()))
      )$selected
    } else {
      st$selected
    }
    .sb_cohort_picker(tbl, selected)
  })

  # One-click cohort selections: change the selection only, never the pool.
  lapply(c("all", "melanoma", "urothelial", "renal", "pan_ici"), function(key) {
    shiny::observeEvent(input[[paste0("cohort_f_", key)]], {
      ids <- .sb_cohort_filter_ids(cohort_table(), key)
      if (length(ids) < 1L) {
        shiny::showNotification(
          "No cohort of this group is downloaded yet. Run SigBenchR::fetch_all_cohorts() in R, then restart the app.",
          type = "warning"
        )
        return()
      }
      shiny::updateCheckboxGroupInput(session, "datasets", selected = ids)
    })
  })

  # Signature presets
  shiny::observeEvent(input$sig_p_core, {
    shiny::updateCheckboxGroupInput(session, "sig_choice", selected = .sb_signature_presets()$core)
  })
  shiny::observeEvent(input$sig_p_full, {
    shiny::updateCheckboxGroupInput(session, "sig_choice", selected = .sb_signature_presets()$full)
  })
  shiny::observeEvent(input$sig_p_controls, {
    shiny::updateCheckboxGroupInput(
      session, "sig_choice",
      selected = union(as.character(input$sig_choice), .sb_signature_presets()$controls)
    )
  })
  shiny::observeEvent(input$sig_p_clear, {
    shiny::updateCheckboxGroupInput(session, "sig_choice", selected = character(0))
  })

  output$gene_bg_banner <- shiny::renderUI({
    sel <- as.character(input$datasets)
    sel <- sel[nzchar(sel)]
    if (length(sel) < 1L) return(NULL)
    pool <- active_dataset_pool()
    using_subset <- vapply(sel, function(nm) {
      if (!nm %in% names(pool)) return(TRUE)
      ds <- pool[[nm]]
      if (!is.null(ds$info$is_subset)) {
        isTRUE(ds$info$is_subset)
      } else {
        # Align with interpretation_rules.yml gene_background.narrow_max_genes
        as.integer(nrow(ds$expr)) < 10000L
      }
    }, logical(1))
    if (!any(using_subset)) {
      return(shiny::div(
        class = "sb-alert-item sb-alert-info",
        shiny::tags$strong("Full transcriptome active: "),
        "Selected cached cohorts use a full protein-coding gene background."
      ))
    }
    shiny::div(
      class = "sb-alert-item sb-alert-info",
      shiny::tags$strong("Demo gene subset in use: "),
      "Bundled ~2.8k-gene matrices are active for one or more selected cohorts. ",
      "To use the full transcriptomes, run in R: ",
      shiny::tags$code("SigBenchR::fetch_all_cohorts()"),
      " then restart the app. No automatic download is performed here."
    )
  })

  shiny::observeEvent(input$upload_add, {
    shiny::req(isTRUE(.sigbenchr_allow_upload))
    shiny::req(input$upload_expr, input$upload_meta)
    nm <- trimws(as.character(input$upload_dataset_name))
    if (!nzchar(nm)) nm <- "user_cohort"
    warn_msgs <- character(0)
    ds <- tryCatch(
      withCallingHandlers(
        SigBenchR::read_user_dataset(
          expr_path = input$upload_expr$datapath,
          meta_path = input$upload_meta$datapath,
          genes_in_rows = isTRUE(input$upload_genes_in_rows),
          gene_id_type = as.character(input$upload_gene_id_type),
          normalization = as.character(input$upload_normalization),
          scale = as.character(input$upload_scale),
          sample_id_col = as.character(input$upload_sample_id_col),
          response_col = as.character(input$upload_response_col),
          dataset_name = nm
        ),
        warning = function(w) {
          warn_msgs <<- c(warn_msgs, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) e
    )
    if (inherits(ds, "error")) {
      upload_status_msg(paste0("Error: ", conditionMessage(ds)))
      return()
    }
    ds$info$species <- if (!is.null(input$upload_species) && nzchar(input$upload_species)) {
      as.character(input$upload_species)
    } else {
      "human"
    }
    pool <- user_datasets()
    pool[[nm]] <- ds
    user_datasets(pool)
    cur_sel <- as.character(input$datasets)
    cur_sel <- cur_sel[nzchar(cur_sel)]
    .refresh_cohort_checkboxes(selected = unique(c(cur_sel, nm)))
    msg <- paste0(
      "Added: ", nm,
      " | genes=", ds$info$n_genes,
      " | samples=", ds$info$n_samples,
      " | norm=", ds$info$normalization,
      " | scale=", ds$info$scale
    )
    if (length(warn_msgs) > 0L) {
      msg <- paste0(msg, "\nWarnings:\n- ", paste(warn_msgs, collapse = "\n- "))
    }
    upload_status_msg(msg)
  })

  shiny::observeEvent(input$registry_load, {
    shiny::req(input$registry_cohort)
    cid <- as.character(input$registry_cohort)[1]
    ds <- tryCatch(
      suppressMessages(
        SigBenchR::load_cohort(
          cid,
          prefer_full = TRUE,
          allow_subset_fallback = TRUE
        )
      ),
      error = function(e) e
    )
    if (inherits(ds, "error")) {
      registry_status_msg(paste0(
        "Error: ", conditionMessage(ds),
        " Uncached remotes need SigBenchR::fetch_cohort(\"", cid, "\")."
      ))
      return()
    }
    if (!cid %in% names(active_dataset_pool())) {
      pool <- user_datasets()
      pool[[cid]] <- ds
      user_datasets(pool)
    }
    cur_sel <- as.character(input$datasets)
    cur_sel <- cur_sel[nzchar(cur_sel)]
    .refresh_cohort_checkboxes(selected = unique(c(cur_sel, cid)))
    registry_status_msg(sprintf(
      "Loaded '%s' (species=%s, genes=%d, samples=%d, subset=%s)",
      cid,
      if (!is.null(ds$info$species)) ds$info$species else "human",
      nrow(ds$expr),
      ncol(ds$expr),
      isTRUE(ds$info$is_subset)
    ))
  })

  active_sig_names <- shiny::reactive({
    chosen <- as.character(input$sig_choice)
    chosen <- chosen[nzchar(chosen)]
    custom_txt <- if (is.null(input$custom_genes)) "" else as.character(input$custom_genes)[1]
    up_txt <- if (is.null(input$custom_genes_up)) "" else as.character(input$custom_genes_up)[1]
    down_txt <- if (is.null(input$custom_genes_down)) "" else as.character(input$custom_genes_down)[1]
    if (nzchar(trimws(custom_txt)) || nzchar(trimws(up_txt)) || nzchar(trimws(down_txt))) {
      chosen <- c(chosen, "Custom")
    }
    unique(chosen)
  })

  build_sigs <- function(direction,
                         sig_choice,
                         custom_genes,
                         custom_genes_up = NULL,
                         custom_genes_down = NULL) {
    chosen <- as.character(sig_choice)
    chosen <- chosen[nzchar(chosen)]
    sigs <- list()
    for (nm in chosen) {
      shiny::validate(shiny::need(nm %in% names(.builtin_sigs_pool), paste0("Unknown signature: ", nm)))
      sig <- .builtin_sigs_pool[[nm]]
      if (is.null(sig$direction) || !nzchar(as.character(sig$direction)[1])) {
        sig$direction <- direction
      }
      sigs[[nm]] <- sig
    }
    custom_txt <- if (is.null(custom_genes)) "" else as.character(custom_genes)[1]
    up_txt <- if (is.null(custom_genes_up)) "" else as.character(custom_genes_up)[1]
    down_txt <- if (is.null(custom_genes_down)) "" else as.character(custom_genes_down)[1]
    has_flat <- !is.na(custom_txt) && nzchar(trimws(custom_txt))
    has_updown <- (!is.na(up_txt) && nzchar(trimws(up_txt))) ||
      (!is.na(down_txt) && nzchar(trimws(down_txt)))

    shiny::validate(shiny::need(
      !(has_flat && has_updown),
      "Provide either 'Custom signature' or signed 'genes_up / genes_down', not both."
    ))

    if (has_updown) {
      v_res <- tryCatch(
        .validate_custom_signature(
          genes_up = up_txt,
          genes_down = down_txt,
          custom_name = "Custom",
          existing_names = names(sigs)
        ),
        error = function(e) e
      )
      shiny::validate(shiny::need(
        !inherits(v_res, "error"),
        if (inherits(v_res, "error")) conditionMessage(v_res) else ""
      ))
      # derived_from omitted -> independent = NA (fail-closed)
      sigs[[v_res$name]] <- list(
        genes_up = if (length(v_res$genes_up) > 0L) v_res$genes_up else NULL,
        genes_down = if (length(v_res$genes_down) > 0L) v_res$genes_down else NULL,
        direction = direction
      )
    } else if (has_flat) {
      v_res <- tryCatch(
        .validate_custom_signature(
          genes_text = custom_txt,
          custom_name = "Custom",
          existing_names = names(sigs)
        ),
        error = function(e) e
      )
      shiny::validate(shiny::need(
        !inherits(v_res, "error"),
        if (inherits(v_res, "error")) conditionMessage(v_res) else ""
      ))
      # derived_from omitted -> independent = NA (fail-closed)
      sigs[[v_res$name]] <- list(genes = v_res$genes, direction = direction)
    }
    shiny::validate(shiny::need(length(sigs) >= 1, "Select at least one built-in signature or add a custom signature."))
    sigs
  }

  .safe_int <- function(val) {
    if (is.null(val) || length(val) == 0L) return(NA_integer_)
    v <- suppressWarnings(as.integer(val[1]))
    if (length(v) == 0L) NA_integer_ else v
  }

  current_params <- shiny::reactive({
    hm_cur <- as.character(input$heatmap_method)
    hm_cur <- hm_cur[nzchar(hm_cur)]
    if (length(hm_cur) < 1L) {
      m_cur <- as.character(input$methods)
      m_cur <- m_cur[nzchar(m_cur)]
      hm_cur <- SigBenchR::prefer_primary_method(m_cur, primary = "zscore")
    }
    fs_cur <- as.character(input$forest_sig)
    fs_cur <- fs_cur[nzchar(fs_cur)]
    if (length(fs_cur) < 1L) {
      s_cur <- active_sig_names()
      fs_cur <- if (length(s_cur) >= 1L) s_cur[1] else character(0)
    }
    list(
      methods = as.character(input$methods),
      direction = as.character(input$direction),
      coverage_threshold = as.numeric(input$coverage_threshold),
      sensitivity_threshold = as.numeric(input$sensitivity_threshold),
      n_boot = if (isTRUE(input$compute_pr) && isFALSE(input$compute_pr_ci)) {
        0L
      } else {
        .safe_int(input$n_boot)
      },
      n_perm = .safe_int(input$n_perm),
      seed = .safe_int(input$seed),
      compute_pr = isTRUE(input$compute_pr),
      compute_null = isTRUE(input$compute_null),
      compute_sd_sensitivity = isTRUE(input$compute_sd_sensitivity),
      sd_handling = as.character(input$sd_handling),
      match_expression = isTRUE(input$match_expression),
      datasets = {
        raw_ds <- as.character(input$datasets)
        raw_ds <- raw_ds[nzchar(raw_ds)]
        # Never pass uncached remotes into run params
        intersect(raw_ds, names(active_dataset_pool()))
      },
      sig_choice = as.character(input$sig_choice),
      custom_genes = if (is.null(input$custom_genes)) "" else as.character(input$custom_genes),
      custom_genes_up = if (is.null(input$custom_genes_up)) "" else as.character(input$custom_genes_up),
      custom_genes_down = if (is.null(input$custom_genes_down)) "" else as.character(input$custom_genes_down),
      heatmap_method = hm_cur,
      forest_signature = fs_cur,
      beyond_inf_axis = {
        ax <- if (!is.null(input$beyond_inf_axis) &&
                  length(input$beyond_inf_axis) >= 1L &&
                  nzchar(as.character(input$beyond_inf_axis)[1])) {
          as.character(input$beyond_inf_axis)[1]
        } else {
          "CD8_T_Cell"
        }
        ax
      },
      beyond_inf_sig = {
        bs <- if (!is.null(input$beyond_inf_sig) &&
                  length(input$beyond_inf_sig) >= 1L &&
                  nzchar(as.character(input$beyond_inf_sig)[1])) {
          as.character(input$beyond_inf_sig)[1]
        } else {
          ""
        }
        bs
      }
    )
  })

  # Dinamik dropdown: yontemler (YAML primary_method = zscore tercih edilir)
  shiny::observe({
    meth <- as.character(input$methods)
    meth <- meth[nzchar(meth)]
    if (length(meth) < 1L) {
      return()
    }
    cur <- input$heatmap_method
    pref <- SigBenchR::prefer_primary_method(meth, primary = "zscore")
    sel <- if (!is.null(cur) && cur %in% meth) cur else pref
    shiny::updateRadioButtons(
      session, "heatmap_method",
      choices = meth,
      selected = sel,
      inline = TRUE
    )
  })

  # Dinamik dropdown: imzalar (Custom dahil)
  shiny::observe({
    sigs <- active_sig_names()
    if (length(sigs) < 1L) {
      sigs <- c("Cytokine-5", "IFNG6")
    }
    cur_f <- input$forest_sig
    sel_f <- if (!is.null(cur_f) && cur_f %in% sigs) cur_f else sigs[1]
    shiny::updateSelectInput(session, "forest_sig", choices = sigs, selected = sel_f)

    cur1 <- input$cmp_sig1
    cur2 <- input$cmp_sig2
    sel1 <- if (!is.null(cur1) && cur1 %in% sigs) cur1 else sigs[1]
    sel2 <- if (!is.null(cur2) && cur2 %in% sigs) {
      cur2
    } else if (length(sigs) >= 2L) {
      sigs[2]
    } else {
      sigs[1]
    }
    shiny::updateSelectInput(session, "cmp_sig1", choices = sigs, selected = sel1)
    shiny::updateSelectInput(session, "cmp_sig2", choices = sigs, selected = sel2)
    cur_gc <- input$gene_contrib_sig
    sel_gc <- if (!is.null(cur_gc) && cur_gc %in% sigs) cur_gc else sigs[1]
    shiny::updateSelectInput(session, "gene_contrib_sig", choices = sigs, selected = sel_gc)
    cur_bi <- input$beyond_inf_sig
    sel_bi <- if (!is.null(cur_bi) && cur_bi %in% sigs) cur_bi else sigs[1]
    shiny::updateSelectInput(session, "beyond_inf_sig", choices = sigs, selected = sel_bi)
  })

  # Secili kohortlara gore ROC / DeLong dataset secenekleri.
  # Uncached remotes are never checkbox values; still intersect with pool.
  shiny::observeEvent(input$datasets, {
    pool_ids <- names(active_dataset_pool())
    ds <- intersect(as.character(input$datasets), pool_ids)
    ds <- ds[nzchar(ds)]
    if (length(ds) < 1L) {
      return()
    }
    cur_roc <- input$roc_dataset
    cur_cmp <- input$cmp_dataset
    sel_roc <- if (!is.null(cur_roc) && cur_roc %in% ds) cur_roc else ds[1]
    sel_cmp <- if (!is.null(cur_cmp) && cur_cmp %in% ds) cur_cmp else ds[1]
    shiny::updateSelectInput(session, "roc_dataset", choices = ds, selected = sel_roc)
    shiny::updateSelectInput(session, "cmp_dataset", choices = ds, selected = sel_cmp)
  }, ignoreNULL = FALSE)

  # Fills the existing n_perm field, so the snapshot, R code and hash all
  # carry the value that was really used.
  shiny::observeEvent(input$precision, {
    b <- .sb_n_perm_presets[as.character(input$precision)[1]]
    if (!is.na(b)) shiny::updateNumericInput(session, "n_perm", value = unname(b))
  }, ignoreInit = TRUE)

  .n_clicks <- function(x) if (is.null(x)) 0L else as.integer(x)
  .has_run <- function() .n_clicks(input$run) + .n_clicks(input$run_publication) > 0L
  .run_event <- function() {
    if (.has_run()) c(.n_clicks(input$run), .n_clicks(input$run_publication)) else NULL
  }
  # An absent input (headless session) keeps the complete analysis
  .on <- function(x) is.null(x) || isTRUE(x)

  # Publication Mode: every stress test, at least the publication B, PR bootstrap
  # and the stable-disease policy check. Larger values set by the user are kept.
  .publication_params <- function(p) {
    n_boot <- .safe_int(input$n_boot)
    p$compute_null <- TRUE
    p$n_perm <- max(.sb_n_perm_presets[["publication"]], p$n_perm, na.rm = TRUE)
    p$compute_pr <- TRUE
    p$n_boot <- if (is.na(n_boot) || n_boot < 1L) 200L else n_boot
    p$compute_sd_sensitivity <- TRUE
    p
  }
  .show_publication_inputs <- function(p) {
    for (id in c(
      "compute_null", "stress_purity", "stress_transfer",
      "compute_pr", "compute_pr_ci", "compute_sd_sensitivity"
    )) {
      shiny::updateCheckboxInput(session, id, value = TRUE)
    }
    if (identical(input$precision, "fast")) {
      shiny::updateRadioButtons(session, "precision", selected = "publication")
    }
    shiny::updateNumericInput(session, "n_perm", value = p$n_perm)
    shiny::updateNumericInput(session, "n_boot", value = p$n_boot)
  }
  run_seen <- new.env(parent = emptyenv())
  run_seen$publication <- 0L
  run_seen$count <- 0L

  # One click: the core benchmark plus the stress tests that were selected
  core_run <- shiny::eventReactive(.run_event(), {
    publication <- .n_clicks(input$run_publication) > run_seen$publication
    run_seen$publication <- .n_clicks(input$run_publication)
    run_seen$count <- run_seen$count + 1L
    params <- current_params()
    if (publication) {
      params <- .publication_params(params)
    }
    shiny::req(length(params$datasets) > 0, length(params$methods) > 0)
    min_boot <- if (isTRUE(params$compute_pr) && (publication || .on(input$compute_pr_ci))) 1L else 0L
    shiny::validate(
      shiny::need(
        !is.na(params$n_boot) && is.finite(params$n_boot) && params$n_boot >= min_boot,
        paste0("n_boot must be an integer >= ", min_boot, ".")
      ),
      shiny::need(
        !is.na(params$n_perm) && is.finite(params$n_perm) && params$n_perm >= 1L,
        "n_perm must be an integer >= 1."
      ),
      shiny::need(
        !is.na(params$seed) && is.finite(params$seed) && params$seed >= 1L,
        "Seed must be an integer >= 1."
      )
    )
    sigs <- build_sigs(
      params$direction,
      params$sig_choice,
      params$custom_genes,
      params$custom_genes_up,
      params$custom_genes_down
    )
    pool <- active_dataset_pool()
    keep_ds <- intersect(params$datasets, names(pool))
    shiny::validate(shiny::need(
      length(keep_ds) > 0L,
      "No available cohorts selected. Keep at least one bundled melanoma cohort (or fetch remotes first)."
    ))
    ds <- pool[keep_ds]
    hm_init <- as.character(params$heatmap_method)
    hm_init <- hm_init[nzchar(hm_init)]
    params$heatmap_method <- if (length(hm_init) >= 1L && hm_init[1] %in% params$methods) {
      hm_init[1]
    } else {
      SigBenchR::prefer_primary_method(params$methods, primary = "zscore")
    }
    fs_init <- as.character(params$forest_signature)
    fs_init <- fs_init[nzchar(fs_init)]
    params$forest_signature <- if (length(fs_init) >= 1L && fs_init[1] %in% names(sigs)) {
      fs_init[1]
    } else {
      names(sigs)[1]
    }

    shiny::withProgress(message = "1/4 Scoring cohorts...", value = 0, {
      with_purity <- publication || .on(input$stress_purity)
      out <- .cached(SigBenchR::run_benchmark(
        signatures = sigs,
        datasets = ds,
        methods = params$methods,
        direction = params$direction,
        coverage_threshold = params$coverage_threshold,
        sd_handling = params$sd_handling,
        compute_pr = params$compute_pr,
        n_boot = params$n_boot,
        compute_null = params$compute_null,
        n_perm = params$n_perm,
        seed = params$seed,
        match_expression = params$match_expression,
        compute_purity = with_purity,
        progress = function(done, total, dataset, signature) {
          shiny::setProgress(
            value = done / total,
            detail = paste0(.sb_cohort_title(dataset), " \u2022 ", signature)
          )
        }
      ))
      # Without a bootstrap there is no interval that could be unreliable
      if (identical(params$n_boot, 0L)) {
        out$ci_unreliable <- NA
      }
      # Uploaded cohorts can be replaced under the same name
      user_ids <- intersect(names(ds), names(user_datasets()))
      snap <- list(
        res = out,
        sigs = sigs,
        datasets = ds,
        params = params,
        user_data_key = digest::digest(ds[user_ids]),
        with_purity = with_purity
      )
    })
    stages <- c(
      if (publication || isTRUE(input$stress_purity)) "purity",
      if (publication || isTRUE(input$stress_transfer)) "transfer"
    )
    .ensure_stages(snap, stages)
    if (publication) .show_publication_inputs(params)
    snap
  }, ignoreInit = TRUE)

  # The snapshot shown and exported: the core run plus the columns of stress
  # tests that were started later. The core benchmark is not repeated for them.
  results <- shiny::reactive({
    snap <- core_run()
    shiny::req(snap)
    if (!isTRUE(snap$params$compute_null) && .column_key(snap, "null") %in% columns_done()) {
      snap$res <- .merge_columns(snap$res, .stage_columns(snap, "null"))
      snap$params$compute_null <- TRUE
    }
    if (!isTRUE(snap$with_purity) && .deep_key(snap, "purity") %in% deep_done()) {
      snap$res <- .merge_columns(snap$res, .stage_columns(snap, "purity"))
      snap$with_purity <- TRUE
    }
    snap
  })

  # Columns of run_benchmark() that belong to one stress test. Same call, same
  # per-cell seeds and same FDR families as a run with the test selected.
  column_cache <- new.env(parent = emptyenv())
  columns_done <- shiny::reactiveVal(character(0))
  .column_key <- function(snap, stage) {
    p <- snap$params
    .deep_key(
      snap, "columns", stage, p$methods,
      if (identical(stage, "null")) list(p$n_perm, p$match_expression)
    )
  }
  .stage_columns <- function(snap, stage) {
    key <- .column_key(snap, stage)
    if (is.null(column_cache[[key]])) {
      p <- snap$params
      is_null <- identical(stage, "null")
      label <- if (is_null) "Null & co-expression test..." else "Tumor purity..."
      out <- shiny::withProgress(message = label, value = 0, suppressWarnings(
        .cached(SigBenchR::run_benchmark(
          signatures = snap$sigs, datasets = snap$datasets, methods = p$methods,
          direction = p$direction, coverage_threshold = p$coverage_threshold,
          sd_handling = p$sd_handling, compute_pr = FALSE,
          compute_null = is_null, n_perm = p$n_perm, seed = p$seed,
          match_expression = p$match_expression, compute_purity = !is_null,
          progress = function(done, total, dataset, signature) {
            shiny::setProgress(
              value = done / total,
              detail = paste0(.sb_cohort_title(dataset), " \u2022 ", signature)
            )
          }
        ))
      ))
      cols <- if (is_null) {
        c(grep("^(null_|rho_bar_)", names(out), value = TRUE), "background_type", "universe_size")
      } else {
        grep("^purity_", names(out), value = TRUE)
      }
      column_cache[[key]] <- out[c("dataset", "signature", "method", cols)]
    }
    column_cache[[key]]
  }
  .merge_columns <- function(res, cols) {
    id <- function(d) paste(d$dataset, d$signature, d$method, sep = "\r")
    row <- match(id(res), id(cols))
    stopifnot(!anyNA(row))
    for (nm in setdiff(names(cols), c("dataset", "signature", "method"))) {
      res[[nm]] <- cols[[nm]][row]
    }
    res
  }

  stale_inputs <- shiny::reactive({
    if (!.has_run()) {
      return(FALSE)
    }
    snap <- results()
    if (is.null(snap)) {
      return(FALSE)
    }
    cur <- current_params()
    keys <- c(
      "methods", "direction", "coverage_threshold", "sensitivity_threshold",
      "n_boot", "n_perm", "seed",
      "compute_pr", "compute_sd_sensitivity", "sd_handling", "match_expression",
      "datasets", "sig_choice", "custom_genes",
      "custom_genes_up", "custom_genes_down",
      "beyond_inf_axis"
    )
    # A stress test that is newly selected can also be started from its own tab;
    # one that was already run stays valid after its box is cleared.
    !identical(cur[keys], snap$params[keys]) ||
      (isTRUE(cur$compute_null) && !isTRUE(snap$params$compute_null)) ||
      (isTRUE(input$stress_purity) && !purity_ready()) ||
      (isTRUE(input$stress_transfer) && !transfer_ready())
  })

  view_export_mismatch <- shiny::reactive({
    snap <- tryCatch(results(), error = function(e) NULL)
    if (is.null(snap) || is.null(snap$params)) {
      return(FALSE)
    }
    view_hm <- if (!is.null(input$heatmap_method) &&
                   length(input$heatmap_method) >= 1L &&
                   nzchar(as.character(input$heatmap_method)[1])) {
      as.character(input$heatmap_method)[1]
    } else {
      NA_character_
    }
    snap_hm <- as.character(snap$params$heatmap_method)[1]
    is.finite(nchar(view_hm)) && nzchar(view_hm) && nzchar(snap_hm) &&
      !identical(view_hm, snap_hm)
  })

  output$stale_note <- shiny::renderUI({
    notes <- list()
    if (isTRUE(stale_inputs())) {
      notes[[length(notes) + 1L]] <- shiny::div(
        class = "sb-stale",
        "Parameters changed - press 'Run Benchmark' to refresh results."
      )
    }
    if (isTRUE(view_export_mismatch())) {
      snap <- results()
      notes[[length(notes) + 1L]] <- shiny::div(
        class = "sb-stale",
        sprintf(
          "Active view method ('%s') differs from the locked export/verdict method ('%s'). Heatmaps and ROC use the view method; HTML report, publication bundle, and verdict cards use the snapshot method from the last Run.",
          as.character(input$heatmap_method)[1],
          as.character(snap$params$heatmap_method)[1]
        )
      )
    }
    if (length(notes) == 0L) {
      return(NULL)
    }
    shiny::tagList(notes)
  })

  sd_sens_res <- shiny::reactive({
    snap <- core_run()
    shiny::req(snap)
    if (!isTRUE(snap$params$compute_sd_sensitivity)) {
      return(NULL)
    }
    tryCatch(
      suppressWarnings(
        .cached(SigBenchR::check_sd_sensitivity(
          signatures = snap$sigs,
          datasets = snap$datasets,
          methods = snap$params$methods,
          direction = snap$params$direction,
          coverage_threshold = snap$params$coverage_threshold,
          seed = snap$params$seed
        ))
      ),
      error = function(e) NULL
    )
  })

  # ---- Report models ------------------------------------------------------
  # core_model():   everything except the three deep analyses (fast)
  # report_model(): the complete model; every export uses this one
  # view_model():   what the page shows: complete once deep analyses exist
  .reference_axes <- function(snap, method) {
    tryCatch(
      suppressWarnings(.cached(SigBenchR::correlate_reference_axes(
        datasets = snap$datasets,
        signatures = snap$sigs,
        method = method,
        sd_handling = snap$params$sd_handling,
        include_purity = isTRUE(snap$with_purity)
      ))),
      error = function(e) NULL
    )
  }
  # Do not depend on stress tests, so starting one later does not repeat them
  survival_base <- shiny::reactive({
    snap <- core_run()
    shiny::req(snap)
    tryCatch(
      suppressWarnings(.cached(
        SigBenchR::run_survival_benchmark(
          datasets = snap$datasets,
          signatures = snap$sigs,
          method = .snap_method(snap)
        )
      )),
      error = function(e) NULL
    )
  })
  base_inputs <- shiny::reactive({
    snap <- results()
    shiny::req(snap)
    shiny::withProgress(message = "2/4 Immune axes...", value = 0.1, {
      ref_axes <- .reference_axes(snap, .snap_method(snap))
      shiny::setProgress(0.4, message = "3/4 Survival...")
      surv <- survival_base()
      sd_sens <- sd_sens_res()
      shiny::setProgress(0.9, message = "4/4 Verdicts...")
      list(ref_axes = ref_axes, surv = surv, sd_sens = sd_sens, sens = sens())
    })
  })

  .build_model <- function(deep = NULL) {
    snap <- results()
    base <- base_inputs()
    SigBenchR::build_report_model(
      results = snap$res,
      summary_tbl = NULL,
      sensitivity_tbl = base$sens,
      params_list = utils::modifyList(
        snap$params,
        list(heatmap_method = .snap_method(snap), forest_signature = .snap_forest_sig(snap))
      ),
      ref_axes = base$ref_axes,
      surv_res = base$surv,
      beyond_inf = deep$beyond_inf,
      sd_sens = base$sd_sens,
      datasets = snap$datasets,
      beyond_purity = deep$beyond_purity,
      threshold_transfer = deep$threshold_transfer
    )
  }

  # Deep results per session, keyed by everything they depend on. n_perm and
  # n_boot are not part of the key: the deep analyses do not use them.
  deep_cache <- new.env(parent = emptyenv())
  deep_log <- new.env(parent = emptyenv())
  deep_log$computed <- 0L
  deep_done <- shiny::reactiveVal(character(0))

  .snap_axis <- function(snap) {
    ax <- as.character(snap$params$beyond_inf_axis)
    if (length(ax) >= 1L && !is.na(ax[1]) && nzchar(ax[1])) ax[1] else "CD8_T_Cell"
  }
  .deep_key <- function(snap, ...) {
    p <- snap$params
    digest::digest(list(
      names(snap$datasets), snap$user_data_key, snap$sigs, .snap_method(snap),
      p$sd_handling, p$direction, p$coverage_threshold, p$seed, .snap_axis(snap), ...
    ))
  }

  .per_signature <- function(snap, offset, fun) {
    n_sig <- length(snap$sigs)
    tryCatch(
      suppressWarnings(stats::setNames(lapply(seq_len(n_sig), function(i) {
        shiny::setProgress(offset + 0.5 * (i - 1) / n_sig, detail = names(snap$sigs)[i])
        .cached(fun(snap$sigs[[i]]))
      }), names(snap$sigs))),
      error = function(e) NULL
    )
  }
  .compute_stage <- list(
    purity = function(snap) {
      hm_snap <- .snap_method(snap)
      # Lock beyond-infiltration axis to the run snapshot (not live UI)
      bi_axis <- .snap_axis(snap)
      shiny::withProgress(message = "Beyond infiltration...", value = 0, {
        bi <- .per_signature(snap, 0, function(sig) {
          SigBenchR::test_beyond_infiltration(
            datasets = snap$datasets,
            signature = sig,
            infiltration_axis = bi_axis,
            method = hm_snap,
            sd_handling = snap$params$sd_handling,
            direction = snap$params$direction
          )
        })
        shiny::setProgress(0.5, message = "Beyond tumor purity...")
        bp <- .per_signature(snap, 0.5, function(sig) {
          SigBenchR::test_beyond_purity(
            datasets = snap$datasets,
            signature = sig,
            method = hm_snap,
            sd_handling = snap$params$sd_handling,
            direction = snap$params$direction
          )
        })
        list(beyond_inf = bi, beyond_purity = bp)
      })
    },
    transfer = function(snap) {
      shiny::withProgress(message = "Cutoff transfer...", value = 0.5, {
        tt <- if (length(snap$datasets) >= 2L) {
          tryCatch(
            suppressWarnings(.cached(SigBenchR::cross_cohort_transfer(
              datasets = snap$datasets,
              signatures = snap$sigs,
              method = "mean",
              sd_handling = snap$params$sd_handling,
              direction = snap$params$direction,
              coverage_threshold = snap$params$coverage_threshold,
              seed = snap$params$seed
            ))),
            error = function(e) NULL
          )
        }
        list(threshold_transfer = tt)
      })
    }
  )

  # Compute the missing stages once and return all requested results
  .ensure_stages <- function(snap, stages) {
    keys <- vapply(stages, function(st) .deep_key(snap, st), character(1))
    todo <- stages[!vapply(keys, function(k) exists(k, envir = deep_cache, inherits = FALSE), logical(1))]
    for (st in todo) {
      assign(keys[[st]], .compute_stage[[st]](snap), envir = deep_cache)
      deep_log[[st]] <- sum(deep_log[[st]], 1L)
    }
    if (length(todo) > 0L) {
      deep_log$computed <- deep_log$computed + 1L
      shiny::isolate(deep_done(union(deep_done(), unname(keys))))
    }
    do.call(c, unname(lapply(keys, function(k) deep_cache[[k]])))
  }
  .deep_stages <- c(purity = "purity", transfer = "transfer")

  deep_res <- shiny::reactive({
    snap <- core_run()
    shiny::req(snap)
    .ensure_stages(snap, .deep_stages)
  })

  .start_stress_test <- function(stages) {
    snap <- tryCatch(core_run(), error = function(e) NULL)
    if (is.null(snap)) return(invisible(NULL))
    if ("null" %in% stages && !isTRUE(snap$params$compute_null)) {
      .stage_columns(snap, "null")
      columns_done(union(columns_done(), .column_key(snap, "null")))
    }
    deep <- .deep_stages[.deep_stages %in% stages]
    if (length(deep) > 0L) .ensure_stages(snap, deep)
    invisible(NULL)
  }
  shiny::observeEvent(input$run_deep, .start_stress_test(.deep_stages), ignoreInit = TRUE)
  shiny::observeEvent(input$stress_run, .start_stress_test(as.character(input$stress_run)))

  # The button always sends a value in the browser. Without one (headless
  # sessions) results are computed when something asks for them.
  .stage_ready <- function(stage) {
    snap <- core_run()
    shiny::req(snap)
    is.null(input$run_deep) || .deep_key(snap, stage) %in% deep_done()
  }
  purity_ready <- shiny::reactive(.stage_ready("purity"))
  transfer_ready <- shiny::reactive(.stage_ready("transfer"))
  null_ready <- shiny::reactive(isTRUE(results()$params$compute_null))
  deep_ready <- shiny::reactive(purity_ready() && transfer_ready())
  .need_stage <- function(ready) {
    shiny::validate(shiny::need(ready(), "Not run yet. Use Run this test."))
  }

  .state_output <- function(ready) {
    force(ready)
    shiny::renderText({
      if (isTRUE(tryCatch(ready(), error = function(e) FALSE))) "ready" else "pending"
    })
  }
  output$deep_state <- .state_output(deep_ready)
  output$purity_state <- .state_output(purity_ready)
  output$transfer_state <- .state_output(transfer_ready)
  output$null_state <- .state_output(null_ready)
  for (id in c("deep_state", "purity_state", "transfer_state", "null_state")) {
    shiny::outputOptions(output, id, suspendWhenHidden = FALSE)
  }

  output$deep_note <- shiny::renderUI({
    shiny::tags$p(class = "sb-deep-note", if (isTRUE(deep_ready())) {
      "Ready for the current run."
    } else {
      if (isTRUE(purity_ready())) {
        "Cutoff transfer not run yet for the current run."
      } else if (isTRUE(transfer_ready())) {
        "Infiltration and purity tests not run yet for the current run."
      } else {
        "Not run yet for the current run."
      }
    })
  })

  # Without deep results the rules call these tests "unevaluable". They were
  # simply not run, so say that. Verdicts and tiers do not depend on them.
  .mark_not_run <- function(model) {
    cards <- model$tier1$signature_cards
    if (!is.data.frame(cards) || nrow(cards) == 0L) return(model)
    msg <- "Not run yet. Start the Purity & Infiltration Adjustment test."
    open <- !(cards$circularity_warn %in% TRUE)
    cards$beyond_inf_status[open] <- "Not run yet"
    cards$beyond_inf_detail[open] <- msg
    if ("beyond_purity_status" %in% names(cards)) {
      cards$beyond_purity_status <- "Not run yet"
      cards$beyond_purity_detail <- msg
    }
    model$tier1$signature_cards <- cards
    model
  }

  core_model <- shiny::reactive({
    shiny::req(results())
    .mark_not_run(.build_model())
  })
  report_model <- shiny::reactive({
    shiny::req(results())
    .build_model(deep_res())
  })
  view_model <- shiny::reactive({
    if (isTRUE(deep_ready())) {
      report_model()
    } else if (isTRUE(purity_ready())) {
      .build_model(.ensure_stages(core_run(), .deep_stages["purity"]))
    } else if (isTRUE(transfer_ready())) {
      .mark_not_run(.build_model(.ensure_stages(core_run(), .deep_stages["transfer"])))
    } else {
      core_model()
    }
  })

  .sb_selection_counts <- function() {
    tbl <- cohort_table()
    sel <- intersect(as.character(input$datasets), tbl$id[tbl$available])
    meth <- as.character(input$methods)
    list(
      tbl = tbl,
      selected = sel,
      n_cohorts = length(sel),
      n_sigs = length(active_sig_names()),
      n_methods = length(meth[nzchar(meth)])
    )
  }

  .sb_plural <- function(n, word) {
    sprintf("%d %s%s", as.integer(n), word, if (as.integer(n) == 1L) "" else "s")
  }

  output$selection_line <- shiny::renderUI({
    ct <- .sb_selection_counts()
    shiny::tags$p(
      class = "sb-selection-line",
      paste(
        .sb_plural(ct$n_cohorts, "cohort"),
        .sb_plural(ct$n_sigs, "signature"),
        .sb_plural(ct$n_methods, "method"),
        sep = " \u2022 "
      )
    )
  })

  .sb_welcome_ui <- function() {
    ct <- .sb_selection_counts()
    tbl <- ct$tbl
    cards <- lapply(intersect(.sb_cancer_order, tbl$group), function(g) {
      sub <- tbl[tbl$group == g, , drop = FALSE]
      n_sel <- sum(sub$id %in% ct$selected)
      trt <- unique(sub$treatment[nzchar(sub$treatment)])
      bg <- unique(.sb_background_label(sub$available, sub$full))
      shiny::div(
        class = paste("sb-cancer-card", if (n_sel > 0L) "sb-is-selected" else ""),
        shiny::tags$p(class = "sb-cancer-name", g),
        shiny::tags$p(
          class = "sb-cancer-meta",
          sprintf(
            "%s \u2022 %s samples \u2022 %d selected",
            .sb_plural(nrow(sub), "cohort"),
            format(sum(sub$n, na.rm = TRUE), big.mark = ","),
            n_sel
          )
        ),
        shiny::tags$p(class = "sb-cancer-cohorts", paste(sub$title, collapse = ", ")),
        shiny::span(
          class = "sb-pick-tags",
          lapply(trt, .sb_tag, tone = "sb-tag-primary"),
          lapply(bg, function(b) {
            .sb_tag(b, if (identical(b, "Full transcriptome")) "sb-tone-good" else if (identical(b, "Demo 2.8k genes")) "sb-tone-warn" else "")
          })
        )
      )
    })
    ready <- ct$n_cohorts > 0L && ct$n_sigs > 0L && ct$n_methods > 0L
    shiny::div(
      class = "sb-hero",
      shiny::tags$p(class = "sb-eyebrow", "Start here"),
      shiny::tags$h2("Does your gene signature predict immunotherapy response?"),
      shiny::tags$p(
        class = "sb-hero-lead",
        "SigBenchR scores a signature in independent immune-checkpoint cohorts and reports what holds up: discrimination, null controls, confounding by infiltration and tumor purity, and whether a cutoff transfers."
      ),
      shiny::tags$h3("Cohorts by cancer type"),
      shiny::div(class = "sb-cancer-grid", cards),
      shiny::tags$h3("What a run answers"),
      shiny::tags$ol(class = "sb-q-list", lapply(.sb_questions, shiny::tags$li)),
      shiny::div(
        class = "sb-hero-cta",
        shiny::tags$button(
          type = "button",
          class = "sb-btn-run",
          onclick = "document.getElementById('run').click();",
          "Run Benchmark"
        ),
        shiny::tags$p(
          class = "sb-hero-pack",
          if (ready) {
            shiny::tagList(
              shiny::tags$strong(paste(
                .sb_plural(ct$n_cohorts, "cohort"),
                .sb_plural(ct$n_sigs, "signature"),
                .sb_plural(ct$n_methods, "scoring method"),
                sep = ", "
              )),
              shiny::span(
                sprintf(
                  " \u2022 %s. Change the selection on the left.",
                  {
                    n_tests <- sum(
                      isTRUE(input$compute_null), isTRUE(input$stress_purity), isTRUE(input$stress_transfer)
                    )
                    if (n_tests == 0L) "no stress tests" else .sb_plural(n_tests, "stress test")
                  }
                )
              )
            )
          } else {
            shiny::span("Select at least one cohort, one signature and one scoring method on the left.")
          }
        )
      )
    )
  }

  .sb_alert_notes <- function(items, label = "Analysis notes") {
    if (length(items) == 0L) return(NULL)
    is_info <- vapply(items, function(it) {
      cls <- it$attribs$class
      if (is.null(cls)) cls <- ""
      grepl("sb-alert-info", paste(cls, collapse = " "), fixed = TRUE)
    }, logical(1))
    n_info <- sum(is_info)
    n_imp <- length(items) - n_info
    shiny::tags$details(
      class = "sb-notes",
      shiny::tags$summary(
        sprintf(
          "%s: %d to review \u2022 %d informational \u25be",
          label, as.integer(n_imp), as.integer(n_info)
        )
      ),
      shiny::div(class = "sb-alert-strip", items)
    )
  }

  .is_preview <- function(snap) {
    isTRUE(snap$params$compute_null) &&
      isTRUE(snap$params$n_perm < .sb_n_perm_presets[["publication"]])
  }

  output$kpi_strip <- shiny::renderUI({
    if (.n_clicks(input$run_publication) == 0L &&
        (is.null(input$run) || identical(as.integer(input$run), 0L))) {
      return(.sb_welcome_ui())
    }
    snap <- results()
    if (is.null(snap)) {
      return(.sb_welcome_ui())
    }

    m <- view_model()
    best <- m$tier1$best_signature
    alerts <- m$tier1$alerts

    best_label <- if (!is.null(best) && nrow(best) > 0L) {
      sprintf("%s (%s, k=%d)", best$signature[1], best$method[1], best$k[1])
    } else {
      "No independent result"
    }
    pooled_auc_label <- if (!is.null(best) && nrow(best) > 0L && is.finite(best$auc_re[1])) {
      if (is.finite(best$auc_re_ci_low[1]) && is.finite(best$auc_re_ci_high[1])) {
        sprintf("%.3f (%.3f\u2013%.3f)", best$auc_re[1], best$auc_re_ci_low[1], best$auc_re_ci_high[1])
      } else {
        sprintf("%.3f", best$auc_re[1])
      }
    } else {
      "\u2014"
    }
    i2_label <- if (!is.null(best) && nrow(best) > 0L && is.finite(best$i2_logit[1])) {
      sprintf("%.1f%%", best$i2_logit[1])
    } else {
      "\u2014"
    }
    tier_txt <- if (!is.null(best) && nrow(best) > 0L) best$priority_tier[1] else "Unevaluable"
    tier_cls <- if (grepl("high", tolower(tier_txt))) {
      "sb-tier-pill sb-tier-high"
    } else if (grepl("medium", tolower(tier_txt))) {
      "sb-tier-pill sb-tier-med"
    } else {
      "sb-tier-pill sb-tier-low"
    }

    honesty_items <- list()
    if (!isTRUE(deep_ready())) {
      pending <- c(
        if (!isTRUE(purity_ready())) "confounding by infiltration and purity",
        if (!isTRUE(transfer_ready())) "cutoff transfer"
      )
      honesty_items[[length(honesty_items) + 1L]] <- shiny::div(
        class = "sb-alert-item sb-alert-info",
        shiny::span(class = "sb-rule-id", "DEEP-PENDING"),
        shiny::tags$strong("Stress tests not run yet: "),
        sprintf("Not tested for this run: %s. These tests may add further notes.", paste(pending, collapse = " and "))
      )
    }
    if (!isTRUE(snap$params$compute_null)) {
      honesty_items[[length(honesty_items) + 1L]] <- shiny::div(
        class = "sb-alert-item sb-alert-info",
        shiny::span(class = "sb-rule-id", "NULL-PENDING"),
        shiny::tags$strong("Null tests not run yet: "),
        "The AUC values have not been compared with random gene sets or permuted labels. Run the Null & Co-expression Test before drawing conclusions."
      )
    }
    if (isTRUE(snap$params$compute_null) && !isTRUE(snap$params$match_expression)) {
      honesty_items[[length(honesty_items) + 1L]] <- shiny::div(
        class = "sb-alert-item sb-alert-info",
        shiny::span(class = "sb-rule-id", "NULL-MATCH"),
        shiny::tags$strong("Expression-matched null is OFF: "),
        "Null draws are not matched on expression mean x SD. Enable match_expression for stricter calibration on full-transcriptome cohorts."
      )
    }
    if (is.data.frame(snap$res) && "background_type" %in% names(snap$res)) {
      bg <- unique(as.character(snap$res$background_type[
        !is.na(snap$res$background_type) & nzchar(as.character(snap$res$background_type))
      ]))
      if (any(bg %in% c("subsampled_panel_cohort", "partial_ortholog_subset"))) {
        honesty_items[[length(honesty_items) + 1L]] <- shiny::div(
          class = "sb-alert-item sb-alert-info",
          shiny::span(class = "sb-rule-id", "NULL-UNIVERSE"),
          shiny::tags$strong("Bundled cohorts are a ~2,800-gene panel: "),
          "Null calibration here reflects a subsampled panel, not a full transcriptome. Load local full-transcriptome data for broader null universes."
        )
      }
    }
    na_tbl <- tryCatch(
      SigBenchR::summarize_expression_missingness(snap$datasets, threshold = 0.05),
      error = function(e) NULL
    )
    if (is.data.frame(na_tbl) && nrow(na_tbl) > 0L && any(na_tbl$flagged %in% TRUE)) {
      bad <- na_tbl[na_tbl$flagged %in% TRUE, , drop = FALSE]
      honesty_items[[length(honesty_items) + 1L]] <- shiny::div(
        class = "sb-alert-item sb-alert-info",
        shiny::span(class = "sb-rule-id", "EXPR-NA"),
        shiny::tags$strong("High non-finite expression fraction: "),
        sprintf(
          "%s. Scoring uses na.rm; inspect missingness patterns before strong claims.",
          paste(sprintf("%s (%.1f%%)", bad$cohort, 100 * bad$na_fraction), collapse = "; ")
        )
      )
    }

    alert_items <- list()
    if (is.data.frame(alerts) && nrow(alerts) > 0L) {
      alert_items <- lapply(seq_len(nrow(alerts)), function(i) {
        cls <- if (identical(alerts$severity[i], "info")) "sb-alert-item sb-alert-info" else "sb-alert-item"
        shiny::div(
          class = cls,
          shiny::span(class = "sb-rule-id", alerts$rule_id[i]),
          shiny::tags$strong(paste0(alerts$title[i], ": ")),
          alerts$message[i]
        )
      })
    }
    all_alerts <- c(honesty_items, alert_items)
    alert_ui <- .sb_alert_notes(all_alerts, label = "Analysis notes")

    narr <- m$tier1$run_narrative
    narrative_ui <- if (is.list(narr) && length(narr$paragraphs) > 0L) {
      shiny::div(
        class = "sb-run-narrative",
        lapply(narr$paragraphs, function(p) shiny::tags$p(p))
      )
    } else if (is.list(narr) && is.character(narr$text) && nzchar(narr$text)) {
      shiny::div(class = "sb-run-narrative", shiny::tags$p(narr$text))
    } else {
      NULL
    }

    n_eval <- sum(!(snap$res$skipped %in% TRUE), na.rm = TRUE)
    n_skip <- sum(snap$res$skipped %in% TRUE, na.rm = TRUE)
    stage_bar <- shiny::div(
      class = "sb-stage-bar",
      shiny::span(
        if (.is_preview(snap)) .sb_tag(sprintf("Preview: null B = %d", snap$params$n_perm), "sb-tone-warn"),
        shiny::tags$strong("Active snapshot: "),
        sprintf(
          "%d signature(s) x %d cohort(s) x %d method(s) | Evaluated: %d | Skipped: %d",
          length(snap$sigs), length(snap$datasets), length(snap$params$methods), n_eval, n_skip
        )
      ),
      shiny::span(
        sprintf(
          "PR-AUC: %s | Null permutation: %s (seed=%d)",
          if (!isTRUE(snap$params$compute_pr)) "OFF" else if (identical(snap$params$n_boot, 0L)) "ON (no bootstrap CI)" else paste0("ON (B=", snap$params$n_boot, ")"),
          if (isTRUE(snap$params$compute_null)) paste0("ON (B=", snap$params$n_perm, ")") else "OFF",
          snap$params$seed
        )
      )
    )

    shiny::tagList(
      stage_bar,
      narrative_ui,
      shiny::div(
        class = "sb-kpi-row",
        shiny::div(
          class = "sb-kpi",
          shiny::tags$p(class = "sb-kpi-label", "Best independent signature"),
          shiny::tags$p(class = "sb-kpi-value", best_label)
        ),
        shiny::div(
          class = "sb-kpi",
          shiny::tags$p(class = "sb-kpi-label", "Pooled REML AUC (95% CI)"),
          shiny::tags$p(class = "sb-kpi-value", pooled_auc_label)
        ),
        shiny::div(
          class = "sb-kpi",
          shiny::tags$p(class = "sb-kpi-label", "Logit heterogeneity (I2 logit)"),
          shiny::tags$p(class = "sb-kpi-value", i2_label)
        ),
        shiny::div(
          class = "sb-kpi",
          shiny::tags$p(class = "sb-kpi-label", "Priority band"),
          shiny::tags$p(class = "sb-kpi-value", shiny::span(class = tier_cls, tier_txt))
        )
      ),
      alert_ui
    )
  })

  output$sig_context_panel <- shiny::renderUI({
    sel <- as.character(input$sig_choice)
    lines <- SigBenchR::format_signature_context_lines(sel, include_controls = TRUE)
    if (length(lines) == 0L) {
      return(shiny::tags$p(
        class = "sb-hint",
        "Select built-in signatures to see short biology notes and known limits."
      ))
    }
    shiny::tags$ul(
      class = "sb-sig-context",
      lapply(lines, function(ln) shiny::tags$li(ln))
    )
  })

  sens <- shiny::reactive({
    shiny::req(results())
    snap <- results()
    SigBenchR::check_sensitivity(
      snap$res,
      threshold = snap$params$sensitivity_threshold
    )
  })

  .validated_hm_method <- function(snap) {
    hm <- if (!is.null(input$heatmap_method) &&
              length(input$heatmap_method) >= 1L &&
              nzchar(as.character(input$heatmap_method)[1])) {
      as.character(input$heatmap_method)[1]
    } else {
      as.character(snap$params$heatmap_method)[1]
    }
    shiny::validate(shiny::need(
      !is.na(hm) && nzchar(hm) && hm %in% snap$params$methods,
      paste0("Selected method '", hm, "' is not in the last run snapshot; press 'Run Benchmark'.")
    ))
    hm
  }

  .snap_method <- function(snap) {
    hm <- as.character(snap$params$heatmap_method)
    hm <- hm[nzchar(hm)]
    if (length(hm) >= 1L && hm[1] %in% snap$params$methods) {
      hm[1]
    } else {
      snap$params$methods[1]
    }
  }

  .snap_forest_sig <- function(snap) {
    fs <- as.character(snap$params$forest_signature)
    fs <- fs[nzchar(fs)]
    if (length(fs) >= 1L && fs[1] %in% names(snap$sigs)) {
      fs[1]
    } else {
      names(snap$sigs)[1]
    }
  }

  summary_res <- shiny::reactive({
    shiny::req(results())
    snap <- results()
    hm <- .validated_hm_method(snap)
    strat <- if (isTRUE(input$stratify_by)) {
      c("cancer_type", "treatment", "endpoint_type")
    } else {
      NULL
    }
    suppressWarnings(
      SigBenchR::summarize_auc(
        snap$res,
        method = hm,
        include_nonindependent = isTRUE(input$include_nonindependent),
        stratify_by = strat
      )
    )
  })

  # Unstratified summary for forest reference (avoids multi-row stratify_by clash)
  summary_res_forest <- shiny::reactive({
    shiny::req(results())
    snap <- results()
    hm <- .validated_hm_method(snap)
    suppressWarnings(
      SigBenchR::summarize_auc(snap$res, method = hm, stratify_by = NULL)
    )
  })

  shiny::observe({
    if (!.has_run()) {
      shiny::updateTextAreaInput(
        session, "r_code_text",
        value = "# Run the analysis to generate reproducible R code here."
      )
      return()
    }
    snap <- results()
    if (is.null(snap)) {
      shiny::updateTextAreaInput(
        session, "r_code_text",
        value = "# Run the analysis to generate reproducible R code here."
      )
      return()
    }
    p <- snap$params
    demo_names <- as.character(p$sig_choice)
    demo_names <- demo_names[nzchar(demo_names)]
    custom_txt <- if (is.null(p$custom_genes)) "" else as.character(p$custom_genes)[1]
    up_txt <- if (is.null(p$custom_genes_up)) "" else as.character(p$custom_genes_up)[1]
    down_txt <- if (is.null(p$custom_genes_down)) "" else as.character(p$custom_genes_down)[1]
    genes <- if (nzchar(trimws(custom_txt))) {
      SigBenchR::parse_genes(custom_txt)
    } else {
      NULL
    }
    genes_up <- if (nzchar(trimws(up_txt))) {
      SigBenchR::parse_genes(up_txt)
    } else {
      NULL
    }
    genes_down <- if (nzchar(trimws(down_txt))) {
      SigBenchR::parse_genes(down_txt)
    } else {
      NULL
    }
    sig_arg <- if (length(demo_names) > 0L) demo_names else NULL
    snap <- tryCatch(results(), error = function(e) NULL)
    prefer_full <- FALSE
    cohort_n_genes <- NULL
    if (!is.null(snap) && is.list(snap$datasets)) {
      prefer_full <- any(vapply(snap$datasets, function(ds) {
        isFALSE(ds$info$is_subset)
      }, logical(1)))
      cohort_n_genes <- vapply(snap$datasets, function(ds) {
        as.integer(nrow(ds$expr))
      }, integer(1))
    }
    code <- tryCatch(
      SigBenchR::generate_r_code(
        signature_name = sig_arg,
        genes = genes,
        methods = p$methods,
        direction = p$direction,
        coverage_threshold = p$coverage_threshold,
        n_boot = p$n_boot,
        n_perm = p$n_perm,
        seed = p$seed,
        dataset_names = p$datasets,
        compute_pr = p$compute_pr,
        compute_null = p$compute_null,
        sd_handling = p$sd_handling,
        match_expression = p$match_expression,
        genes_up = genes_up,
        genes_down = genes_down,
        prefer_full = prefer_full,
        cohort_n_genes = cohort_n_genes,
        heatmap_method = p$heatmap_method,
        compute_sd_sensitivity = isTRUE(p$compute_sd_sensitivity)
      ),
      error = function(e) paste0("# Could not generate code: ", conditionMessage(e))
    )
    shiny::updateTextAreaInput(session, "r_code_text", value = code)
  })

  output$methods_paragraph_text <- shiny::renderText({
    shiny::req(results())
    snap <- results()
    mp <- tryCatch(
      SigBenchR::format_methods_paragraph(
        results = snap$res,
        params_list = snap$params,
        report_model = view_model(),
        # Same hash either way; the complete manifest would start the deep analyses
        manifest = if (isTRUE(deep_ready())) reproducibility_manifest() else .manifest_for(core_model())
      ),
      error = function(e) list(text = paste("Could not build methods paragraph:", conditionMessage(e)))
    )
    mp$text
  })

  output$download_report <- shiny::downloadHandler(
    filename = function() {
      paste0("sigbenchr_report_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".html")
    },
    content = function(file) {
      shiny::req(results())
      if (!requireNamespace("rmarkdown", quietly = TRUE)) {
        stop("Install 'rmarkdown' to download the HTML report.", call. = FALSE)
      }
      snap <- results()
      hm_snap <- .snap_method(snap)
      fsig_snap <- .snap_forest_sig(snap)
      m <- report_model()
      man <- reproducibility_manifest()
      summary_unstrat <- if (is.data.frame(m$tier2$summary_tbl)) {
        m$tier2$summary_tbl
      } else {
        suppressWarnings(
          SigBenchR::summarize_auc(snap$res, method = hm_snap, stratify_by = NULL)
        )
      }
      dl_params <- utils::modifyList(
        snap$params,
        list(
          heatmap_method = hm_snap,
          forest_signature = fsig_snap,
          bio_context = m$tier2$ref_axes,
          datasets = snap$datasets,
          signatures = snap$sigs
        )
      )
      SigBenchR::export_report(
        results = snap$res,
        summary_tbl = summary_unstrat,
        sensitivity_tbl = sens(),
        params_list = dl_params,
        output_file = file,
        report_model = m,
        manifest = man
      )
    }
  )

  .manifest_for <- function(m) {
    snap <- results()
    .cached(SigBenchR::build_reproducibility_manifest(
      results = snap$res,
      summary_tbl = m$tier2$summary_tbl,
      report_model = m,
      params_list = utils::modifyList(
        snap$params,
        list(heatmap_method = .snap_method(snap), forest_signature = .snap_forest_sig(snap))
      ),
      datasets = snap$datasets,
      signatures = snap$sigs
    ))
  }
  reproducibility_manifest <- shiny::reactive({
    shiny::req(results())
    .manifest_for(report_model())
  })

  output$download_manifest <- shiny::downloadHandler(
    filename = function() {
      paste0("sigbenchr_manifest_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".json")
    },
    content = function(file) {
      shiny::req(reproducibility_manifest())
      SigBenchR::export_manifest(reproducibility_manifest(), path = file, format = "json")
    }
  )

  output$download_pub_bundle <- shiny::downloadHandler(
    filename = function() {
      paste0("sigbenchr_publication_bundle_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip")
    },
    content = function(file) {
      shiny::req(results())
      snap <- results()
      hm_snap <- .snap_method(snap)
      fsig_snap <- .snap_forest_sig(snap)
      m <- report_model()
      man <- reproducibility_manifest()
      dl_params <- utils::modifyList(
        snap$params,
        list(
          heatmap_method = hm_snap,
          forest_signature = fsig_snap,
          datasets = snap$datasets,
          signatures = snap$sigs
        )
      )
      SigBenchR::export_publication_bundle(
        results = snap$res,
        output_path = file,
        summary_tbl = m$tier2$summary_tbl,
        report_model = m,
        manifest = man,
        params_list = dl_params,
        method = hm_snap,
        signature = fsig_snap,
        coverage_threshold = snap$params$coverage_threshold,
        zip = TRUE
      )
    }
  )

  .format_summary_display <- function(sm) {
    if (!is.data.frame(sm) || nrow(sm) == 0L) {
      return(sm)
    }
    strata_cols <- intersect(c("treatment", "endpoint_type"), names(sm))
    SigBenchR::format_meta_summary(
      sm,
      stratum_col = if (length(strata_cols) > 0L) strata_cols else NULL
    )
  }

  .translate_analysis_status <- function(st) {
    vapply(as.character(st), function(s) {
      if (is.na(s) || !nzchar(s)) return("Not evaluated (NA)")
      switch(
        s,
        ok = "Valid adjusted model (EPV >= 5, VIF < 5, converged)",
        exploratory_low_epv_or_collinear = "Exploratory: low EPV (< 5) or elevated collinearity (5 <= VIF < 10)",
        failed_collinearity = "Aborted: severe multicollinearity with infiltration axis (VIF >= 10)",
        failed_separation_or_convergence = "Unreliable: quasi-complete separation or GLM non-convergence",
        s
      )
    }, character(1), USE.NAMES = FALSE)
  }

  .translate_background_type <- function(bg) {
    # Keep labels aligned with interpretation_rules.yml gene_background thresholds
    vapply(as.character(bg), function(b) {
      if (is.na(b) || !nzchar(b)) return("Not computed (null test not run)")
      switch(
        b,
        subsampled_panel_cohort = "Subsampled panel cohort (n < 10,000 genes)",
        intermediate_gene_background = "Intermediate gene background (10,000-14,999 genes)",
        full_transcriptome = "Full transcriptome (n >= 15,000 genes)",
        partial_ortholog_subset = "Partial ortholog-mapped subset (restricted background)",
        b
      )
    }, character(1), USE.NAMES = FALSE)
  }

  .dt_round <- function(df) {
    if (!requireNamespace("DT", quietly = TRUE)) {
      return(df)
    }
    int_like <- c("n", "n_pos", "n_neg", "n_found", "n_total", "n_boot_valid", "universe_size", "n_samples", "n_events", "n_cohorts", "n_datasets")
    num_cols <- setdiff(names(df)[vapply(df, is.numeric, logical(1))], int_like)
    dt <- DT::datatable(
      df,
      options = list(scrollX = TRUE, autoWidth = TRUE, pageLength = 8),
      rownames = FALSE
    )
    if (length(num_cols) > 0L) {
      dt <- DT::formatRound(dt, columns = num_cols, digits = 3)
    }
    dt
  }

  output$overview_stat_alerts <- shiny::renderUI({
    shiny::req(results())
    snap <- results()
    df <- snap$res
    if (!is.data.frame(df) || nrow(df) == 0L) return(NULL)

    items <- list()
    if (isTRUE(snap$params$compute_pr)) {
      if ("small_positive_class" %in% names(df) && any(df$small_positive_class %in% TRUE, na.rm = TRUE)) {
        sc_rows <- unique(df$dataset[df$small_positive_class %in% TRUE])
        items[[length(items) + 1L]] <- shiny::div(
          class = "sb-alert-item",
          shiny::tags$strong("[PR-SMALL-CLASS] Small positive/negative class warning: "),
          sprintf(
            "Cohort(s) %s have fewer than 5 responder or non-responder samples (n_pos < 5 or n_neg < 5). PR-AUC point estimates and stratified bootstrap intervals require cautious interpretation.",
            paste(sc_rows, collapse = ", ")
          )
        )
      }
      if ("ci_unreliable" %in% names(df) && any(df$ci_unreliable %in% TRUE, na.rm = TRUE)) {
        n_unrel <- sum(df$ci_unreliable %in% TRUE, na.rm = TRUE)
        items[[length(items) + 1L]] <- shiny::div(
          class = "sb-alert-item",
          shiny::tags$strong("[PR-CI-UNSTABLE] Unstable PR-AUC confidence interval: "),
          sprintf(
            "%d signature x cohort evaluation(s) flagged ci_unreliable = TRUE due to small minority class size, heavy score ties (>50%%), or <50%% valid bootstrap resamples (n_boot_valid). Do not treat these intervals as confirmatory.",
            n_unrel
          )
        )
      }
    }

    if (isTRUE(snap$params$compute_null) && "background_type" %in% names(df)) {
      bgs <- unique(stats::na.omit(as.character(df$background_type)))
      if (length(bgs) > 0L) {
        bg_labels <- unique(.translate_background_type(bgs))
        is_part <- "partial_ortholog_subset" %in% bgs
        items[[length(items) + 1L]] <- shiny::div(
          class = if (is_part) "sb-alert-item sb-alert-danger" else "sb-alert-item sb-alert-info",
          shiny::tags$strong("[NULL-UNIVERSE] Null permutation background universe: "),
          sprintf(
            "Random gene sets were sampled from: %s. Both within-method BH FDR (null_p_adj_bh) and across-method global BH FDR (null_p_adj_bh_global) are reported below.",
            paste(bg_labels, collapse = "; ")
          )
        )
      }
    }

    skip_sum <- SigBenchR::summarize_skip_reasons(df)
    if (is.data.frame(skip_sum) && nrow(skip_sum) > 0L) {
      items[[length(items) + 1L]] <- shiny::div(
        class = "sb-alert-item",
        shiny::tags$strong("[SKIPPED] Evaluations skipped: "),
        paste(
          sprintf(
            "%s (n=%d; cohorts: %s)",
            skip_sum$skip_reason,
            skip_sum$n_rows,
            skip_sum$datasets
          ),
          collapse = " | "
        )
      )
    }

    if (length(items) == 0L) return(NULL)
    .sb_alert_notes(items, label = "Overview alerts")
  })

  output$verdict_cards <- shiny::renderUI({
    shiny::req(results())
    m <- view_model()
    SigBenchR::render_verdict_cards(m$tier1$signature_cards, glossary = SigBenchR::stat_glossary())
  })

  # ---- Five-question summary (reads the report model; computes nothing) ----
  question_tbl <- shiny::reactive({
    shiny::req(results())
    q <- SigBenchR::build_question_summary(view_model())
    if (!isTRUE(transfer_ready())) {
      q$answer[q$id == "cutoff"] <- if (length(results()$datasets) < 2L) {
        "Cutoff transfer needs at least two evaluable cohorts."
      } else {
        "Not run yet. Start the Cross-Cohort Threshold Transfer test."
      }
    }
    q
  })
  .sb_question_head <- function(i) {
    shiny::renderUI({
      q <- question_tbl()[i, , drop = FALSE]
      shiny::div(
        class = "sb-q-head",
        shiny::span(class = "sb-q-num", i),
        shiny::div(
          class = "sb-q-main",
          shiny::div(
            class = "sb-q-titleline",
            shiny::tags$h4(class = "sb-q-title", q$question),
            shiny::span(class = paste0("sb-q-badge sb-tone-", q$tone), q$badge)
          ),
          shiny::tags$p(class = "sb-q-answer", q$answer),
          shiny::tags$p(class = "sb-q-why", shiny::tags$strong("Why it matters: "), q$why)
        )
      )
    })
  }
  output$q_cohorts <- .sb_question_head(1L)
  output$q_signal <- .sb_question_head(2L)
  output$q_null <- .sb_question_head(3L)
  output$q_confounding <- .sb_question_head(4L)
  output$q_cutoff <- .sb_question_head(5L)

  output$cohort_used_table <- shiny::renderTable({
    shiny::req(results())
    snap <- results()
    tbl <- .sb_cohort_table(snap$datasets)
    tbl <- tbl[tbl$id %in% names(snap$datasets), , drop = FALSE]
    data.frame(
      Cohort = tbl$title,
      `Cancer type` = tbl$group,
      Treatment = tbl$treatment,
      Endpoint = tbl$endpoint,
      Samples = tbl$n,
      Genes = tbl$n_genes,
      `Gene background` = .sb_background_label(tbl$available, tbl$full),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  })

  output$null_compare_table <- shiny::renderTable({
    shiny::req(results())
    snap <- results()
    df <- snap$res
    shiny::validate(shiny::need(
      isTRUE(snap$params$compute_null) &&
        all(c("null_p", "null_p_label", "null_concordance") %in% names(df)),
      "Null tests were not run. Use Run this test above."
    ))
    hm <- .validated_hm_method(snap)
    df <- df[df$method == hm & !(df$skipped %in% TRUE), , drop = FALSE]
    shiny::validate(shiny::need(nrow(df) > 0L, "No evaluable signature-cohort pair for the active method."))
    agree <- c(
      both_significant = "Both pass",
      competitive_only = "Random-gene only",
      label_only = "Label permutation only",
      neither_significant = "Neither"
    )
    pick <- function(nm) if (nm %in% names(df)) df[[nm]] else rep(NA_real_, nrow(df))
    data.frame(
      Signature = df$signature,
      Cohort = df$dataset,
      AUC = df$auc,
      `Random-gene p` = df$null_p,
      `Label-permutation p` = df$null_p_label,
      Agreement = unname(agree[as.character(df$null_concordance)]),
      `Gene correlation: signature` = pick("rho_bar_obs"),
      `Gene correlation: random sets` = pick("rho_bar_null_mean"),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }, digits = 3, na = "\u2014")

  output$confounding_table <- shiny::renderUI({
    shiny::req(results())
    cards <- view_model()$tier1$signature_cards
    if (!is.data.frame(cards) || nrow(cards) == 0L) return(NULL)
    cell <- function(col, i) {
      if (!col %in% names(cards)) return(shiny::tags$td("\u2014"))
      v <- as.character(cards[[col]][i])
      shiny::tags$td(shiny::span(
        class = paste0("sb-status-pill sb-tone-", SigBenchR::status_tone(v)), v
      ))
    }
    shiny::tags$table(
      class = "sb-conf-table",
      shiny::tags$thead(shiny::tags$tr(
        shiny::tags$th("Signature"),
        shiny::tags$th("Beyond T-cell infiltration"),
        shiny::tags$th("Beyond estimated tumor purity")
      )),
      shiny::tags$tbody(lapply(seq_len(nrow(cards)), function(i) {
        shiny::tags$tr(
          shiny::tags$td(as.character(cards$signature[i])),
          cell("beyond_inf_status", i),
          cell("beyond_purity_status", i)
        )
      }))
    )
  })

  output$threshold_overview_plot <- shiny::renderPlot({
    shiny::req(results())
    .need_stage(transfer_ready)
    tt <- view_model()$tier2$threshold_transfer
    shiny::validate(shiny::need(
      is.list(tt) && is.data.frame(tt$pairs) && nrow(tt$pairs) > 0L,
      "Cutoff transfer needs at least two cohorts. Select more cohorts and run again."
    ))
    SigBenchR::plot_threshold_transfer(tt)
  })

  output$sd_sensitivity_table <- if (requireNamespace("DT", quietly = TRUE)) {
    DT::renderDT({
      shiny::req(results())
      sd <- sd_sens_res()
      shiny::validate(shiny::need(
        is.data.frame(sd) && nrow(sd) > 0L,
        "SD sensitivity not computed (enable in Advanced settings and re-run)."
      ))
      .dt_round(sd)
    })
  } else NULL
  output$sd_sensitivity_fallback <- shiny::renderTable({
    shiny::req(results())
    sd <- sd_sens_res()
    shiny::validate(shiny::need(
      is.data.frame(sd) && nrow(sd) > 0L,
      "SD sensitivity not computed."
    ))
    sd
  })

  # Follows the active view method; the snapshot method reuses the run's result
  ref_axes_res <- shiny::reactive({
    shiny::req(results())
    snap <- results()
    hm <- .validated_hm_method(snap)
    ra <- if (identical(hm, .snap_method(snap))) {
      base_inputs()$ref_axes
    } else {
      .reference_axes(snap, hm)
    }
    shiny::validate(shiny::need(
      is.data.frame(ra) && nrow(ra) > 0L,
      "Reference-axis correlations unavailable for this snapshot."
    ))
    ra
  })
  output$ref_axes_ui <- shiny::renderUI({
    n_sig <- length(unique(ref_axes_res()$signature))
    shiny::plotOutput("ref_axes_plot", height = paste0(max(340L, 200L + 26L * n_sig), "px"))
  })
  output$ref_axes_plot <- shiny::renderPlot({
    SigBenchR::plot_reference_axes(ref_axes_res(), method = .validated_hm_method(results()))
  })
  output$axes_verdict <- shiny::renderUI({
    ra <- ref_axes_res()
    ra <- ra[ra$signature %in% .depth_sig(), , drop = FALSE]
    shiny::validate(shiny::need(nrow(ra) > 0L, "No reference-axis correlation for this signature."))
    med <- function(axis) {
      v <- ra$cor[ra$reference_axis %in% axis]
      if (any(is.finite(v))) stats::median(v, na.rm = TRUE) else NA_real_
    }
    tcell <- med("T_Cell_Infiltration")
    pur <- med("Tumor_Purity")
    known <- c(
      if (is.finite(tcell)) sprintf("%.2f with T-cell infiltration", tcell),
      if (is.finite(pur)) sprintf("%.2f with estimated tumor purity", pur)
    )
    purity_run <- isTRUE(results()$with_purity)
    missing <- c(
      if (!is.finite(tcell)) "T-cell infiltration",
      if (!is.finite(pur) && purity_run) "tumor purity"
    )
    shared <- unique(as.character(ra$reference_axis[ra$overlap_flag %in% TRUE]))
    .sb_banner(
      if (length(shared) > 0L) "Shares genes with a reference axis" else "Correlation, not proof",
      paste0(
        if (length(known) > 0L) {
          paste0(.depth_sig(), " has a median correlation of ", paste(known, collapse = " and "), ". ")
        },
        if (length(missing) > 0L) {
          paste0("These cohorts lack the genes to measure ", paste(missing, collapse = " and "), ". ")
        },
        if (!purity_run) "Tumor purity was not estimated in this run; start the Purity & Infiltration Adjustment test to add it. ",
        if (length(shared) > 0L) {
          paste0("It shares many genes with ", paste(shared, collapse = ", "), ", so that correlation is partly built in. ")
        },
        "Values near 1 or -1 mean the signature largely tracks that axis; the next two tabs test whether it adds anything."
      ),
      if (length(shared) > 0L) "warn" else "neutral"
    )
  })
  output$ref_axes_table <- if (requireNamespace("DT", quietly = TRUE)) {
    DT::renderDT({
      shiny::req(results())
      ra <- ref_axes_res()
      shiny::validate(shiny::need(is.data.frame(ra) && nrow(ra) > 0L, "No reference-axis rows."))
      .dt_round(ra)
    })
  } else NULL
  output$ref_axes_fallback <- shiny::renderTable({
    shiny::req(results())
    ra <- ref_axes_res()
    shiny::validate(shiny::need(is.data.frame(ra) && nrow(ra) > 0L, "No reference-axis rows."))
    ra
  })

  output$table <- if (requireNamespace("DT", quietly = TRUE)) {
    DT::renderDT({
      shiny::req(results())
      df <- results()$res
      if ("background_type" %in% names(df)) {
        df$background_type_label <- .translate_background_type(df$background_type)
      }
      cols <- c(
        "dataset", "signature", "method", "n", "n_pos", "n_neg",
        "coverage_label", "found_genes", "missing_genes", "low_coverage",
        "auc", "auc_ci_low", "auc_ci_high", "auc_var", "var_zero", "small_cohort",
        "pr_auc", "pr_baseline", "pr_ci_low", "pr_ci_high",
        "small_positive_class", "n_boot_valid", "ci_unreliable",
        "null_p", "null_p_adj_bh", "null_p_adj_bh_global",
        "null_p_label", "null_p_label_adj_bh", "null_concordance",
        "rho_bar_obs", "rho_bar_null_mean",
        "background_type", "background_type_label",
        "purity_auc", "purity_cor", "purity_status",
        "independent", "skipped", "skip_reason"
      )
      .dt_round(df[, intersect(cols, names(df)), drop = FALSE])
    })
  } else NULL

  output$table_fallback <- shiny::renderTable({
    shiny::req(results())
    results()$res[, intersect(
      c(
        "dataset", "signature", "method", "auc", "auc_ci_low", "auc_ci_high",
        "pr_auc", "pr_ci_low", "pr_ci_high", "small_positive_class", "ci_unreliable",
        "null_p", "null_p_adj_bh", "null_p_adj_bh_global",
        "null_p_label", "null_p_label_adj_bh", "null_concordance",
        "rho_bar_obs", "rho_bar_null_mean", "background_type",
        "purity_auc", "purity_cor", "purity_status",
        "low_coverage", "missing_genes"
      ),
      names(results()$res)
    ), drop = FALSE]
  })

  output$coverage_table <- if (requireNamespace("DT", quietly = TRUE)) {
    DT::renderDT({
      shiny::req(results())
      df <- results()$res
      cols <- c(
        "dataset", "signature", "method",
        "n_found", "n_total", "coverage_pct", "coverage_label",
        "low_coverage", "found_genes", "missing_genes"
      )
      cov <- df[, intersect(cols, names(df)), drop = FALSE]
      if (all(c("dataset", "signature") %in% names(cov))) {
        cov <- cov[!duplicated(cov[, c("dataset", "signature"), drop = FALSE]), , drop = FALSE]
      }
      .dt_round(cov)
    })
  } else NULL
  output$coverage_fallback <- shiny::renderTable({
    shiny::req(results())
    df <- results()$res
    cols <- intersect(
      c("dataset", "signature", "coverage_label", "low_coverage", "missing_genes"),
      names(df)
    )
    cov <- df[, cols, drop = FALSE]
    if (all(c("dataset", "signature") %in% names(cov))) {
      cov <- cov[!duplicated(cov[, c("dataset", "signature"), drop = FALSE]), , drop = FALSE]
    }
    cov
  })

  output$heatmap_ui <- shiny::renderUI({
    snap <- tryCatch(results(), error = function(e) NULL)
    n_sig <- if (!is.null(snap) && is.data.frame(snap$res) && "signature" %in% names(snap$res)) {
      length(unique(as.character(snap$res$signature)))
    } else {
      4L
    }
    h <- max(320L, min(720L, 80L + 36L * as.integer(n_sig)))
    shiny::plotOutput("heatmap", height = paste0(h, "px"))
  })

  output$heatmap <- shiny::renderPlot({
    shiny::req(results())
    snap <- results()
    df <- snap$res
    hm <- .validated_hm_method(snap)
    shiny::validate(shiny::need(
      any(df$method == hm & !(df$skipped %in% TRUE)),
      "No AUC available."
    ))
    SigBenchR::plot_auc_heatmap(
      df,
      method = hm,
      coverage_threshold = snap$params$coverage_threshold
    )
  })

  output$sensitivity_table <- if (requireNamespace("DT", quietly = TRUE)) {
    DT::renderDT({ shiny::req(sens()); .dt_round(sens()) })
  } else NULL
  output$sensitivity_fallback <- shiny::renderTable({ shiny::req(sens()); sens() })

  output$roc_plot <- shiny::renderPlot({
    if (!.has_run() || is.null(results())) {
      shiny::validate(shiny::need(FALSE, "Run the analysis before viewing ROC curves."))
    }
    shiny::req(input$roc_dataset)
    snap <- results()
    ds_nm <- as.character(input$roc_dataset)[1]
    hm <- .validated_hm_method(snap)
    shiny::validate(shiny::need(
      !is.na(ds_nm) && nzchar(ds_nm) && ds_nm %in% names(snap$datasets),
      paste0("Selected cohort '", ds_nm, "' is not in the last run snapshot; press 'Run Benchmark'.")
    ))
    SigBenchR::plot_roc_curves(
      datasets = snap$datasets,
      signatures = snap$sigs,
      dataset_name = ds_nm,
      method = hm,
      direction = snap$params$direction,
      sd_handling = snap$params$sd_handling
    )
  })

  cmp_res <- shiny::eventReactive(input$run_cmp, {
    snap <- results()
    shiny::validate(
      shiny::need(!is.null(snap), "Run the analysis before running DeLong comparison."),
      shiny::need(
        !identical(input$cmp_sig1, input$cmp_sig2),
        "Select two different signatures for DeLong (Signature 1 != Signature 2)."
      )
    )
    shiny::withProgress(message = "DeLong comparison...", value = 0.4, {
      sigs <- snap$sigs
      ds_pool <- snap$datasets
      p <- snap$params

      shiny::validate(
        shiny::need(
          input$cmp_sig1 %in% names(sigs),
          paste0("Signature 1 not in last run snapshot: ", input$cmp_sig1)
        ),
        shiny::need(
          input$cmp_sig2 %in% names(sigs),
          paste0("Signature 2 not in last run snapshot: ", input$cmp_sig2)
        ),
        shiny::need(
          input$cmp_dataset %in% names(ds_pool),
          paste0("Dataset not in last run snapshot: ", input$cmp_dataset)
        )
      )

      sig1 <- sigs[[input$cmp_sig1]]
      sig2 <- sigs[[input$cmp_sig2]]
      g1_set <- sort(unique(toupper(c(sig1$genes, sig1$genes_up, sig1$genes_down))))
      g2_set <- sort(unique(toupper(c(sig2$genes, sig2$genes_up, sig2$genes_down))))
      shiny::validate(
        shiny::need(
          !identical(g1_set, g2_set),
          "Signature 1 and Signature 2 have identical gene sets; self-comparison is not informative."
        )
      )
      ds_use <- ds_pool[[input$cmp_dataset]]
      meth <- if (!is.null(input$heatmap_method) && input$heatmap_method %in% p$methods) {
        input$heatmap_method
      } else {
        p$methods[1]
      }
      dir1 <- SigBenchR::normalize_roc_direction(sig1$direction, default = p$direction)
      dir2 <- SigBenchR::normalize_roc_direction(sig2$direction, default = p$direction)

      s1 <- tryCatch(
        SigBenchR::score_for_dataset(
          ds_use,
          genes = sig1$genes,
          genes_up = sig1$genes_up,
          genes_down = sig1$genes_down,
          method = meth,
          direction = dir1,
          sd_handling = p$sd_handling,
          signature = sig1
        ),
        error = function(e) e
      )
      shiny::validate(shiny::need(
        !inherits(s1, "error"),
        paste0("Could not score Signature 1: ", if (inherits(s1, "error")) conditionMessage(s1) else "")
      ))

      s2 <- tryCatch(
        SigBenchR::score_for_dataset(
          ds_use,
          genes = sig2$genes,
          genes_up = sig2$genes_up,
          genes_down = sig2$genes_down,
          method = meth,
          direction = dir2,
          sd_handling = p$sd_handling,
          signature = sig2
        ),
        error = function(e) e
      )
      shiny::validate(shiny::need(
        !inherits(s2, "error"),
        paste0("Could not score Signature 2: ", if (inherits(s2, "error")) conditionMessage(s2) else "")
      ))

      cmp <- tryCatch(
        SigBenchR::compare_signatures(
          scores1 = s1$scores,
          scores2 = s2$scores,
          response = s1$response,
          dataset1 = input$cmp_dataset,
          dataset2 = input$cmp_dataset,
          direction1 = dir1,
          direction2 = dir2,
          name1 = input$cmp_sig1,
          name2 = input$cmp_sig2
        ),
        error = function(e) e
      )
      shiny::validate(shiny::need(
        !inherits(cmp, "error"),
        paste0("DeLong comparison error: ", if (inherits(cmp, "error")) conditionMessage(cmp) else "")
      ))
      cmp
    })
  }, ignoreInit = TRUE)

  output$cmp_status <- shiny::renderText({
    if (identical(input$cmp_sig1, input$cmp_sig2)) {
      return("Warning: Signature 1 and Signature 2 must differ.")
    }
    if (is.null(input$run_cmp) || identical(as.integer(input$run_cmp), 0L) || is.null(cmp_res())) {
      return("Select two signatures on the same dataset and run DeLong.")
    }
    r <- cmp_res()
    sprintf(
      "p=%.4g | p_adj_bh=%.4g (equals raw p for a single comparison) | AUC1=%.3f | AUC2=%.3f",
      r$p_value, r$p_adj_bh, r$auc1, r$auc2
    )
  })
  output$cmp_table <- if (requireNamespace("DT", quietly = TRUE)) {
    DT::renderDT({ shiny::req(cmp_res()); .dt_round(cmp_res()) })
  } else NULL
  output$cmp_fallback <- shiny::renderTable({ shiny::req(cmp_res()); cmp_res() })

  output$summary_table <- if (requireNamespace("DT", quietly = TRUE)) {
    DT::renderDT({
      shiny::req(summary_res())
      .dt_round(.format_summary_display(summary_res()))
    })
  } else NULL
  output$summary_fallback <- shiny::renderTable({
    shiny::req(summary_res())
    .format_summary_display(summary_res())
  })

  output$forest_plot <- shiny::renderPlot({
    shiny::req(results())
    snap <- results()
    hm <- .validated_hm_method(snap)
    fsig <- if (!is.null(input$forest_sig) &&
                length(input$forest_sig) >= 1L &&
                nzchar(as.character(input$forest_sig)[1])) {
      as.character(input$forest_sig)[1]
    } else {
      .snap_forest_sig(snap)
    }
    shiny::validate(
      shiny::need(
        !is.na(fsig) && nzchar(fsig) && fsig %in% names(snap$sigs),
        paste0("Selected forest signature '", fsig, "' is not in the last run snapshot; press 'Run Benchmark'.")
      ),
      shiny::need(
        any(snap$res$signature == fsig &
              snap$res$method == hm &
              !(snap$res$skipped %in% TRUE)),
        "No AUC for the selected signature/method."
      )
    )
    .sb_wrap_caption(SigBenchR::plot_auc_forest(
      snap$res,
      signature = fsig,
      method = hm,
      summary = summary_res_forest()
    ))
  })

  # Rows of the selected signature under the active view method
  cohort_rows <- shiny::reactive({
    shiny::req(results())
    snap <- results()
    hm <- .validated_hm_method(snap)
    fsig <- if (isTRUE(input$forest_sig %in% names(snap$sigs))) input$forest_sig else .snap_forest_sig(snap)
    df <- snap$res[snap$res$signature == fsig & snap$res$method == hm, , drop = FALSE]
    df$cancer_group <- .sb_cancer_label(df$cancer_type)
    df$background <- .sb_background_label(TRUE, !(df$cohort_is_subset %in% TRUE))
    df
  })
  output$cohort_takeaway <- shiny::renderUI({
    all_rows <- cohort_rows()
    df <- all_rows[!(all_rows$skipped %in% TRUE) & is.finite(all_rows$auc), , drop = FALSE]
    if (nrow(df) == 0L) {
      return(.sb_banner("Not evaluable", "This signature could not be scored in any selected cohort."))
    }
    k <- nrow(df)
    n_above <- sum(df$auc > 0.5)
    n_clear <- sum(df$auc_ci_low > 0.5, na.rm = TRUE)
    n_wrong <- sum(df$auc_ci_high < 0.5, na.rm = TRUE)
    n_derived <- sum(df$independent %in% FALSE)
    sm <- summary_res_forest()
    i2 <- sm$i2_logit[match(df$signature[1], sm$signature)]
    groups <- unique(df$cancer_group)
    by_type <- vapply(groups, function(g) {
      d <- df[df$cancer_group == g, , drop = FALSE]
      sprintf("%s %d of %d", g, sum(d$auc > 0.5), nrow(d))
    }, character(1))
    badge <- if (n_wrong > 0L) {
      "Opposite direction in some cohorts"
    } else {
      sprintf("Clearly above chance in %d of %d cohorts", n_clear, k)
    }
    shiny::tagList(
      .sb_banner(
        badge,
        paste0(
          sprintf(
            "%s points in the expected direction in %d of %d cohorts (AUC %.2f to %.2f), and the 95%% interval excludes chance in %d. ",
            df$signature[1], n_above, k, min(df$auc), max(df$auc), n_clear
          ),
          if (n_derived > 0L) {
            sprintf(
              "The signature was derived from %d of these cohorts, so only the other %d count as independent evidence. ",
              n_derived, k - n_derived
            )
          },
          if (length(groups) > 1L) {
            paste0("By cancer type: ", paste(by_type, collapse = "; "), ". ")
          } else {
            paste0("Only ", groups, " was tested, so this says nothing about other cancer types. ")
          },
          if (length(i2) == 1L && is.finite(i2)) {
            sprintf("Differences between cohorts beyond chance: I2 = %.0f%%.", i2)
          }
        ),
        if (n_wrong > 0L) "bad" else if (n_clear == k && n_derived == 0L) "good" else if (n_clear > 0L) "warn" else "neutral"
      ),
      shiny::div(
        class = "sb-tag-row",
        lapply(groups, .sb_tag, tone = "sb-tag-primary"),
        lapply(unique(paste("Normalization:", df$normalization)), .sb_tag),
        lapply(unique(df$background), function(b) {
          .sb_tag(b, if (identical(b, "Full transcriptome")) "sb-tone-good" else "sb-tone-warn")
        }),
        if (n_derived > 0L) .sb_tag(sprintf("%d not independent", n_derived), "sb-tone-warn"),
        if (nrow(all_rows) > k) .sb_tag(sprintf("%d not evaluable", nrow(all_rows) - k), "sb-tone-warn")
      )
    )
  })
  .cohort_key_df <- function(df) {
    ok <- is.finite(df$auc)
    data.frame(
      Cohort = .sb_cohort_title(df$dataset),
      `Cancer type` = df$cancer_group,
      Patients = ifelse(is.na(df$n), "\u2014", as.character(df$n)),
      AUC = ifelse(ok, sprintf("%.2f", df$auc), "Not evaluable"),
      `95% CI` = ifelse(
        ok & is.finite(df$auc_ci_low) & is.finite(df$auc_ci_high),
        sprintf("%.2f to %.2f", df$auc_ci_low, df$auc_ci_high), "\u2014"
      ),
      `Gene background` = df$background,
      check.names = FALSE, stringsAsFactors = FALSE
    )
  }
  output$cohort_key_table <- shiny::renderTable(.cohort_key_df(cohort_rows()))
  .cohort_detail_df <- function() {
    df <- cohort_rows()
    df[, setdiff(names(df), c("cancer_group", "background", "found_genes")), drop = FALSE]
  }
  output$cohort_detail_table <- if (requireNamespace("DT", quietly = TRUE)) {
    DT::renderDT(.dt_round(.cohort_detail_df()))
  } else {
    shiny::renderTable(.cohort_detail_df())
  }

  # Best non-control signature under each scoring method that was run
  method_best <- shiny::reactive({
    snap <- results()
    vapply(snap$params$methods, function(m) {
      sm <- tryCatch(
        suppressWarnings(SigBenchR::summarize_auc(snap$res, method = m, stratify_by = NULL)),
        error = function(e) NULL
      )
      if (!is.data.frame(sm) || !"auc_re" %in% names(sm)) return(NA_character_)
      sm <- sm[is.finite(sm$auc_re) & !.sb_is_control(sm$signature), , drop = FALSE]
      if (nrow(sm) == 0L) NA_character_ else as.character(sm$signature[which.max(sm$auc_re)])
    }, character(1))
  })
  output$method_takeaway <- shiny::renderUI({
    s <- sens()
    tested <- s[!is.na(s$fragile), , drop = FALSE]
    hint <- if (!"ss_rank" %in% results()$params$methods) {
      shiny::tags$p(
        class = "sb-hint",
        "Only the methods of this run are compared. Tick ss_rank under Method and clinical policy to include a single-sample rank score."
      )
    }
    if (nrow(tested) == 0L) {
      return(shiny::tagList(
        .sb_banner("Not tested", "Only one scoring method was run, so stability across methods is unknown. Select at least two and run again."),
        hint
      ))
    }
    n_frag <- sum(tested$fragile)
    best <- method_best()
    best <- best[!is.na(best)]
    shiny::tagList(
      .sb_banner(
        if (n_frag == 0L && length(unique(best)) > 1L) {
          "Stable AUC, but the top signature changes"
        } else if (n_frag == 0L) "Stable across scoring methods" else sprintf("%d of %d results depend on the method", n_frag, nrow(tested)),
        paste0(
          sprintf(
            "The AUC changes by more than %.2f between %s in %d of %d signature-cohort results (largest change %.2f). ",
            tested$threshold[1], paste(results()$params$methods, collapse = ", "),
            n_frag, nrow(tested), max(tested$auc_range)
          ),
          if (length(best) >= 2L) {
            if (length(unique(best)) == 1L) {
              sprintf("%s ranks first with every method.", best[1])
            } else {
              paste0("The top signature changes: ", paste(sprintf("%s (%s)", best, names(best)), collapse = ", "), ".")
            }
          }
        ),
        if (n_frag > 0L || length(unique(best)) > 1L) "warn" else "good"
      ),
      hint
    )
  })
  output$method_plot_ui <- shiny::renderUI({
    df <- results()$res
    df <- df[!(df$skipped %in% TRUE), , drop = FALSE]
    n_row <- ceiling(length(unique(df$dataset)) / 3)
    h <- 110L + n_row * (50L + 24L * length(unique(df$signature)))
    shiny::plotOutput("method_plot", height = paste0(h, "px"))
  })
  output$method_plot <- shiny::renderPlot({
    df <- results()$res
    shiny::validate(shiny::need(
      any(!(df$skipped %in% TRUE) & is.finite(df$auc)), "No AUC available."
    ))
    .sb_plot_methods(df)
  })
  output$method_key_table <- shiny::renderTable({
    s <- sens()
    data.frame(
      Signature = s$signature,
      Cohort = .sb_cohort_title(s$dataset),
      `Lowest AUC` = s$min_auc,
      `Highest AUC` = s$max_auc,
      Difference = s$auc_range,
      `Stable?` = ifelse(is.na(s$fragile), "Not tested", ifelse(s$fragile, "No", "Yes")),
      check.names = FALSE, stringsAsFactors = FALSE
    )
  }, digits = 2)

  output$jaccard_table <- if (requireNamespace("DT", quietly = TRUE)) {
    DT::renderDT({
      shiny::req(results())
      snap <- results()
      shiny::validate(shiny::need(
        length(snap$sigs) >= 2L,
        "Select at least two signatures for Jaccard overlap."
      ))
      .dt_round(SigBenchR::jaccard_signatures(snap$sigs))
    })
  } else NULL
  output$jaccard_fallback <- shiny::renderTable({
    shiny::req(results())
    snap <- results()
    shiny::validate(shiny::need(
      length(snap$sigs) >= 2L,
      "Select at least two signatures for Jaccard overlap."
    ))
    SigBenchR::jaccard_signatures(snap$sigs)
  })

  output$corr_table <- if (requireNamespace("DT", quietly = TRUE)) {
    DT::renderDT({
      shiny::req(results())
      snap <- results()
      hm <- .validated_hm_method(snap)
      shiny::validate(shiny::need(
        length(snap$sigs) >= 2L &&
          length(unique(snap$res$signature[!(snap$res$skipped %in% TRUE)])) >= 2L,
        "Run at least two signatures for correlation."
      ))
      .dt_round(SigBenchR::auc_correlation(snap$res, method = hm))
    })
  } else NULL
  output$corr_fallback <- shiny::renderTable({
    shiny::req(results())
    snap <- results()
    hm <- .validated_hm_method(snap)
    shiny::validate(shiny::need(
      length(snap$sigs) >= 2L &&
        length(unique(snap$res$signature[!(snap$res$skipped %in% TRUE)])) >= 2L,
      "Run at least two signatures for correlation."
    ))
    SigBenchR::auc_correlation(snap$res, method = hm)
  })

  gene_contrib_res <- shiny::reactive({
    shiny::req(results())
    snap <- results()
    sig_nm <- if (!is.null(input$gene_contrib_sig) &&
                  length(input$gene_contrib_sig) >= 1L &&
                  nzchar(as.character(input$gene_contrib_sig)[1])) {
      as.character(input$gene_contrib_sig)[1]
    } else {
      names(snap$sigs)[1]
    }
    shiny::validate(shiny::need(
      sig_nm %in% names(snap$sigs),
      paste0("Selected signature '", sig_nm, "' is not in the last run snapshot; press 'Run Benchmark'.")
    ))
    hm_active <- .validated_hm_method(snap)
    SigBenchR::analyze_gene_contributions(
      datasets = snap$datasets,
      signature = snap$sigs[[sig_nm]],
      method = hm_active,
      sd_handling = snap$params$sd_handling,
      direction = snap$params$direction
    )
  })

  output$gene_contrib_plot <- shiny::renderPlot({
    gc <- gene_contrib_res()
    shiny::validate(shiny::need(
      is.data.frame(gc$summary) && nrow(gc$summary) > 0L,
      "Not enough matched genes (>= 2) in the selected signature/snapshot."
    ))
    SigBenchR::plot_gene_contributions(gc)
  })

  output$gene_contrib_table <- if (requireNamespace("DT", quietly = TRUE)) {
    DT::renderDT({
      gc <- gene_contrib_res()
      .dt_round(gc$summary)
    })
  } else NULL
  output$gene_contrib_fallback <- shiny::renderTable({
    gene_contrib_res()$summary
  })

  surv_bench_res <- shiny::reactive({
    shiny::req(results())
    snap <- results()
    hm <- .validated_hm_method(snap)
    if (identical(hm, .snap_method(snap)) && is.data.frame(base_inputs()$surv)) {
      return(base_inputs()$surv)
    }
    suppressWarnings(
      tryCatch(
        SigBenchR::run_survival_benchmark(
          datasets = snap$datasets,
          signatures = snap$sigs,
          method = hm
        ),
        error = function(e) data.frame()
      )
    )
  })

  output$survival_alerts <- shiny::renderUI({
    shiny::req(results())
    sb <- surv_bench_res()
    if (!is.data.frame(sb) || nrow(sb) == 0L) {
      return(.sb_alert_notes(
        list(
          shiny::div(
            class = "sb-alert-item sb-alert-info",
            shiny::tags$strong("[SURVIVAL-DATA] No time-to-event columns in active cohorts: "),
            "None of the currently selected snapshot cohorts contain overall survival columns (os_time / os_event). Bundled melanoma cohorts and remote Zenodo cohorts normally include OS (and often PFS); check that the active pool loaded the intended datasets, or supply user cohorts with survival follow-up."
          )
        ),
        label = "Survival alerts"
      ))
    }
    items <- list()
    if ("ph_violated" %in% names(sb) && any(sb$ph_violated %in% TRUE, na.rm = TRUE)) {
      n_ph <- sum(sb$ph_violated %in% TRUE, na.rm = TRUE)
      items[[length(items) + 1L]] <- shiny::div(
        class = "sb-alert-item",
        shiny::tags$strong("[SURV-PH-DIAGNOSTIC] Proportional hazards assumption warning: "),
        sprintf(
          "%d evaluation(s) have unadjusted Schoenfeld residual test ph_p < 0.05 (ph_violated = TRUE). Interpret constant Cox hazard ratios cautiously; ph_p is left unadjusted intentionally so model violations are not masked by FDR correction.",
          n_ph
        )
      )
    }
    if (length(items) == 0L) return(NULL)
    .sb_alert_notes(items, label = "Survival alerts")
  })

  output$survival_table <- if (requireNamespace("DT", quietly = TRUE)) {
    DT::renderDT({
      shiny::req(results())
      sb <- surv_bench_res()
      cols <- c(
        "cohort", "signature", "method", "endpoint", "n_samples", "n_events",
        "hr", "hr_ci_low", "hr_ci_high", "cox_p", "p_adj_bh", "c_index",
        "logrank_p", "logrank_p_adj_bh",
        "median_surv_high", "median_surv_low",
        "ph_p", "ph_violated", "small_sample", "surv_note"
      )
      out <- sb[, intersect(cols, names(sb)), drop = FALSE]
      # Clarify KM strata are raw expression (not Cox-oriented)
      if ("median_surv_high" %in% names(out)) {
        names(out)[names(out) == "median_surv_high"] <- "median_surv_high_raw"
      }
      if ("median_surv_low" %in% names(out)) {
        names(out)[names(out) == "median_surv_low"] <- "median_surv_low_raw"
      }
      .dt_round(out)
    })
  } else NULL

  output$survival_fallback <- shiny::renderTable({
    shiny::req(results())
    sb <- surv_bench_res()
    cols <- c(
      "cohort", "signature", "method", "n_samples", "n_events",
      "hr", "cox_p", "p_adj_bh", "logrank_p", "logrank_p_adj_bh",
      "median_surv_high", "median_surv_low",
      "ph_p", "ph_violated"
    )
    out <- sb[, intersect(cols, names(sb)), drop = FALSE]
    if ("median_surv_high" %in% names(out)) {
      names(out)[names(out) == "median_surv_high"] <- "median_surv_high_raw"
    }
    if ("median_surv_low" %in% names(out)) {
      names(out)[names(out) == "median_surv_low"] <- "median_surv_low_raw"
    }
    out
  })

  # Signature shown in every Biological Depth tab
  .depth_sig <- function() {
    sigs <- names(results()$sigs)
    if (isTRUE(input$beyond_inf_sig %in% sigs)) input$beyond_inf_sig else sigs[1]
  }

  beyond_inf_res <- shiny::reactive({
    shiny::req(results())
    .need_stage(purity_ready)
    snap <- results()
    sig_nm <- if (!is.null(input$beyond_inf_sig) &&
                  length(input$beyond_inf_sig) >= 1L &&
                  nzchar(as.character(input$beyond_inf_sig)[1])) {
      as.character(input$beyond_inf_sig)[1]
    } else {
      names(snap$sigs)[1]
    }
    shiny::validate(shiny::need(
      sig_nm %in% names(snap$sigs),
      paste0("Selected signature '", sig_nm, "' is not in the last run snapshot; press 'Run Benchmark'.")
    ))
    ax <- if (!is.null(input$beyond_inf_axis) && nzchar(input$beyond_inf_axis)) {
      input$beyond_inf_axis
    } else {
      "CD8_T_Cell"
    }
    hm_active <- .validated_hm_method(snap)
    if (identical(ax, .snap_axis(snap)) && identical(hm_active, .snap_method(snap))) {
      hit <- .ensure_stages(core_run(), .deep_stages["purity"])$beyond_inf[[sig_nm]]
      if (!is.null(hit)) return(hit)
    }
    # Another axis or view method: one extra signature, then cached
    key <- .deep_key(snap, "beyond_inf", sig_nm, ax, hm_active)
    if (is.null(deep_cache[[key]])) {
      deep_cache[[key]] <- shiny::withProgress(
        message = "Beyond infiltration...", detail = paste(sig_nm, "vs", ax), value = 0.5,
        .cached(SigBenchR::test_beyond_infiltration(
          datasets = snap$datasets,
          signature = snap$sigs[[sig_nm]],
          infiltration_axis = ax,
          method = hm_active,
          sd_handling = snap$params$sd_handling,
          direction = snap$params$direction
        ))
      )
    }
    deep_cache[[key]]
  })

  # Same order of checks and same labels as the verdict-card rules
  # Green only when the result holds in every tested cohort
  .partial_tone <- function(label, n_pass, k) {
    tone <- SigBenchR::status_tone(label)
    if (identical(tone, "good") && n_pass < k) "warn" else tone
  }
  output$beyond_inf_verdict <- shiny::renderUI({
    bi <- beyond_inf_res()
    sig <- .depth_sig()
    ax <- if (nrow(bi$summary) > 0L) bi$summary$infiltration_axis[1] else "the reference axis"
    k <- if (is.data.frame(bi$per_cohort)) nrow(bi$per_cohort) else 0L
    if (k == 0L) {
      return(.sb_banner("Not evaluable", "No selected cohort has the genes and samples this test needs. The bundled demo cohorts lack the CD8 T-cell genes; run SigBenchR::fetch_all_cohorts() in R for the full transcriptomes."))
    }
    n_ind <- sum(bi$per_cohort$adds_independent_value %in% TRUE)
    overlap <- max(bi$per_cohort$jaccard_overlap)
    cards <- view_model()$tier1$signature_cards
    circ <- isTRUE(cards$circularity_warn[match(sig, cards$signature)])
    label <- if (circ) {
      "Circularity with reference axis"
    } else if (n_ind > 0L) {
      "Adds value beyond infiltration"
    } else if (any(bi$per_cohort$exploratory_independent %in% TRUE)) {
      "Exploratory beyond-infiltration signal"
    } else {
      "No clear added value"
    }
    d <- bi$summary$mean_delta_auc[1]
    .sb_banner(
      label,
      paste0(
        sprintf("%s adds predictive value on top of %s in %d of %d cohorts", sig, ax, n_ind, k),
        if (is.finite(d)) sprintf(" (mean AUC change %+.3f). ", d) else ". ",
        if (circ) {
          sprintf("It shares genes with a reference immune axis (overlap with this one: %.0f%%), so the comparison is partly circular.", 100 * overlap)
        } else if (n_ind == 0L) {
          "In small cohorts this is not proof that it adds nothing."
        }
      ),
      .partial_tone(label, n_ind, k)
    )
  })

  output$beyond_inf_alerts <- shiny::renderUI({
    bi_all <- beyond_inf_res()
    pc <- bi_all$per_cohort
    sm <- bi_all$summary
    sk <- bi_all$skipped_cohorts

    items <- list()
    if (is.data.frame(sk) && nrow(sk) > 0L) {
      items[[length(items) + 1L]] <- shiny::div(
        class = "sb-alert-item sb-alert-info",
        shiny::span(class = "sb-rule-id", "BI-SKIP"),
        shiny::tags$strong("Some cohorts were skipped before beyond-infiltration fitting: "),
        paste(sprintf("%s (%s)", sk$cohort, sk$reason), collapse = "; ")
      )
    }
    if (!is.data.frame(pc) || nrow(pc) == 0L) {
      if (length(items) == 0L) return(NULL)
      return(.sb_alert_notes(items, label = "Beyond-infiltration alerts"))
    }

    if (is.data.frame(sm) && nrow(sm) > 0L && isTRUE(sm$direction_conflict[1])) {
      items[[length(items) + 1L]] <- shiny::div(
        class = "sb-alert-item sb-alert-danger",
        shiny::tags$strong("[DIRECTION-CONFLICT] Cross-cohort effect direction conflict (direction_conflict = TRUE): "),
        sprintf(
          "The adjusted signature effect (beta_adjusted) has opposite signs across cohorts. Directional Stouffer Z combined_lrt_p = %.4g properly accounts for cancellation, whereas unsigned Fisher omnibus p (%.4g) would misleadingly pool opposing effects.",
          sm$combined_lrt_p[1], sm$fisher_omnibus_p[1]
        )
      )
    }

    if ("low_epv" %in% names(pc) && any(pc$low_epv %in% TRUE, na.rm = TRUE)) {
      low_c <- pc$cohort[pc$low_epv %in% TRUE]
      min_epv <- min(pc$epv[pc$low_epv %in% TRUE], na.rm = TRUE)
      items[[length(items) + 1L]] <- shiny::div(
        class = "sb-alert-item",
        shiny::tags$strong("[LOW-EPV] Small sample events-per-variable warning (EPV < 5): "),
        sprintf(
          "Cohort(s) %s have low Events Per Variable (minimum EPV = %.1f < 5). Adjusted logistic regression coefficients and LRT p-values have limited statistical reliability and should be treated as exploratory.",
          paste(low_c, collapse = ", "), min_epv
        )
      )
    }

    if ("high_collinearity" %in% names(pc) && any(pc$high_collinearity %in% TRUE, na.rm = TRUE)) {
      col_c <- pc$cohort[pc$high_collinearity %in% TRUE]
      max_vif <- max(pc$vif[pc$high_collinearity %in% TRUE], na.rm = TRUE)
      aborted <- any(pc$analysis_status == "failed_collinearity", na.rm = TRUE)
      items[[length(items) + 1L]] <- shiny::div(
        class = if (aborted) "sb-alert-item sb-alert-danger" else "sb-alert-item",
        shiny::tags$strong("[HIGH-VIF] Multicollinearity with reference infiltration axis: "),
        sprintf(
          "Cohort(s) %s exhibit high Variance Inflation Factor (max VIF = %.2f >= 5) with %s. %s",
          paste(col_c, collapse = ", "),
          max_vif,
          sm$infiltration_axis[1],
          if (aborted) "Cohorts with VIF >= 10 were aborted (failed_collinearity) because the signature is statistically indistinguishable from baseline infiltration." else "Elevated collinearity inflates beta_adjusted standard errors."
        )
      )
    }

    if (length(items) == 0L) return(NULL)
    .sb_alert_notes(items, label = "Beyond-infiltration alerts")
  })

  output$beyond_inf_summary <- shiny::renderUI({
    bi <- beyond_inf_res()
    narr <- SigBenchR::format_beyond_inf_narrative(bi)
    body <- if (length(narr$paragraphs) > 0L) {
      lapply(narr$paragraphs, function(p) shiny::tags$p(p))
    } else {
      list(shiny::tags$p("No beyond-infiltration summary available for this selection."))
    }
    tech <- if (nzchar(narr$technical_line)) {
      shiny::tagList(
        shiny::tags$p(class = "sb-hint", narr$technical_line),
        shiny::tags$details(
          class = "sb-acc",
          shiny::tags$summary("Technical one-liner"),
          shiny::tags$code(narr$technical_line)
        )
      )
    } else {
      NULL
    }
    skipped <- if (length(narr$skipped_lines) > 0L) {
      shiny::tags$details(
        class = "sb-acc",
        shiny::tags$summary(sprintf("Skipped cohorts (%d)", length(narr$skipped_lines))),
        shiny::tags$ul(lapply(narr$skipped_lines, function(ln) shiny::tags$li(ln)))
      )
    } else {
      NULL
    }
    shiny::div(class = "sb-run-narrative", body, tech, skipped)
  })

  output$beyond_inf_plot <- shiny::renderPlot({
    bi <- beyond_inf_res()
    shiny::validate(shiny::need(
      is.list(bi) && is.data.frame(bi$per_cohort) &&
        nrow(bi$per_cohort) > 0L && any(is.finite(bi$per_cohort$delta_auc_combined)),
      "No finite cross-validated delta-AUC values available to plot."
    ))
    SigBenchR::plot_beyond_infiltration(bi)
  })

  # Beyond-purity results of the last run, for the signature selected above
  beyond_purity_sel <- shiny::reactive({
    .need_stage(purity_ready)
    bp <- view_model()$tier2$beyond_purity
    shiny::validate(shiny::need(is.list(bp), "Beyond-purity analysis unavailable for this snapshot."))
    sig_nm <- .depth_sig()
    lapply(bp, function(d) d[d$signature %in% sig_nm, , drop = FALSE])
  })
  .purity_rows <- function(bp) {
    if (is.data.frame(bp$per_cohort)) nrow(bp$per_cohort) else 0L
  }
  output$beyond_purity_verdict <- shiny::renderUI({
    bp <- beyond_purity_sel()
    k <- .purity_rows(bp)
    if (k == 0L) {
      return(shiny::div(
        class = "sb-banner sb-banner-neutral",
        shiny::span(class = "sb-q-badge sb-tone-neutral", "Not evaluable with these cohorts"),
        shiny::tags$p(
          class = "sb-banner-text",
          "Estimating tumor purity needs most of the 282 ESTIMATE genes, and the selected cohorts do not cover enough of them. This is expected for the bundled demo cohorts (about 2.8k genes)."
        ),
        shiny::tags$p(
          class = "sb-note",
          "To run this test, download the full transcriptomes in R with ",
          shiny::tags$code("SigBenchR::fetch_all_cohorts()"),
          ", restart the app, and choose cohorts tagged Full transcriptome."
        )
      ))
    }
    cards <- view_model()$tier1$signature_cards
    label <- as.character(cards$beyond_purity_status[match(.depth_sig(), cards$signature)])
    if (length(label) != 1L || is.na(label)) label <- "Beyond purity unevaluable"
    sm <- bp$summary[1L, , drop = FALSE]
    .sb_banner(
      label,
      paste0(
        sprintf(
          "%s keeps predictive value after adjusting for estimated purity in %d of %d cohorts. ",
          .depth_sig(), sm$n_independent, k
        ),
        if (sm$n_purity_confounded > 0L) {
          sprintf("In %d the association is consistent with purity alone. ", sm$n_purity_confounded)
        },
        "Purity is estimated from the same RNA, so this cannot fully exclude confounding."
      ),
      .partial_tone(label, sm$n_independent, k)
    )
  })
  output$beyond_purity_body <- shiny::renderUI({
    if (.purity_rows(beyond_purity_sel()) == 0L) return(NULL)
    shiny::tagList(
      shiny::plotOutput("beyond_purity_plot", height = "300px"),
      .sb_detail(
        "Detailed Statistical Table",
        shiny::div(class = "sb-table-scroll", shiny::tableOutput("beyond_purity_table"))
      )
    )
  })
  output$beyond_purity_plot <- shiny::renderPlot({
    bp <- beyond_purity_sel()
    shiny::validate(shiny::need(
      .purity_rows(bp) > 0L && any(is.finite(bp$per_cohort$delta_auc_purity)),
      "No finite cross-validated delta-AUC values available to plot."
    ))
    SigBenchR::plot_beyond_purity(bp)
  })
  output$beyond_purity_summary <- shiny::renderUI({
    bp <- beyond_purity_sel()
    narr <- SigBenchR::format_beyond_purity_narrative(bp)
    confounded <- isTRUE(bp$summary$n_purity_confounded[1] > 0L)
    shiny::tagList(
      if (confounded) {
        shiny::div(
          class = "sb-alert-item sb-alert-danger",
          shiny::tags$strong("[PURITY-CONFOUNDED] "),
          "This signature's association with response is consistent with tumor purity in at least one cohort."
        )
      },
      shiny::div(
        class = "sb-run-narrative",
        lapply(narr$paragraphs, shiny::tags$p),
        if (length(narr$skipped_lines) > 0L) {
          shiny::tags$ul(lapply(narr$skipped_lines, shiny::tags$li))
        }
      )
    )
  })
  output$beyond_purity_table <- shiny::renderTable({
    pc <- beyond_purity_sel()$per_cohort
    if (!is.data.frame(pc) || nrow(pc) == 0L) return(NULL)
    pc[, c(
      "cohort", "n", "epv", "purity_auc", "r_with_purity", "vif",
      "auc_purity_only", "auc_combined", "delta_auc_purity",
      "delta_auc_ci_low", "delta_auc_ci_high",
      "beta_unadjusted", "beta_adjusted", "lrt_p", "lrt_p_adj_bh",
      "n_sig_genes_in_purity_sets", "purity_confounding_status", "analysis_status"
    )]
  }, digits = 3)

  # Cutoff transfer of the last run, for the signature selected above
  threshold_transfer_sel <- shiny::reactive({
    .need_stage(transfer_ready)
    tt <- view_model()$tier2$threshold_transfer
    shiny::validate(shiny::need(
      is.list(tt),
      "Cutoff transfer needs at least two cohorts. Select more cohorts and run again."
    ))
    sig_nm <- .depth_sig()
    lapply(tt[c("pairs", "summary", "skipped")], function(d) {
      if (nrow(d) == 0L) d else d[d$signature %in% sig_nm, , drop = FALSE]
    })
  })
  output$transfer_verdict <- shiny::renderUI({
    sm <- threshold_transfer_sel()$summary
    if (nrow(sm) == 0L || !isTRUE(sm$n_informative[1] > 0L)) {
      why <- if (nrow(sm) == 0L) {
        ""
      } else {
        sprintf(
          " Of %d pairs, %d have low gene coverage and %d include a cohort the signature was derived from.",
          sm$n_pairs[1], sm$n_low_coverage[1], sm$n_non_independent[1]
        )
      }
      return(.sb_banner(
        "Not informative",
        paste0(
          "No independent cohort pair has enough gene coverage and a clear enough signal in both cohorts, so cutoff transfer cannot be judged.",
          why
        )
      ))
    }
    n <- sm$n_informative[1]
    raw <- sm$n_collapsed_raw[1]
    .sb_banner(
      if (raw > 0L) {
        sprintf("Raw cutoff collapses in %d of %d pairs", raw, n)
      } else if (sm$n_flagged[1] > 0L) {
        "Cutoff shifts between cohorts"
      } else {
        "No collapse in informative pairs"
      },
      sprintf(
        "Patients are still ranked with a median AUC of %.2f in the test cohort, but the same cutoff misses almost all responders or almost all non-responders in %d of %d informative cohort pairs. After standardizing scores within each cohort this happens in %d.",
        sm$median_test_auc[1], raw, n, sm$n_collapsed_z[1]
      ),
      if (raw > 0L) "bad" else if (sm$n_flagged[1] > 0L) "warn" else "good"
    )
  })
  output$threshold_transfer_summary <- shiny::renderUI({
    tt <- threshold_transfer_sel()
    sm <- tt$summary
    shiny::tagList(
      if (nrow(sm) > 0L) {
        shiny::tags$p(sprintf(
          "%d of %d cohort pairs are informative (enough gene coverage, train and test AUC of at least 0.60). In these, the raw cutoff collapses in %d and the standardized cutoff in %d; %d raw transfers are flagged.",
          sm$n_informative, sm$n_pairs, sm$n_collapsed_raw, sm$n_collapsed_z, sm$n_flagged
        ))
      },
      if (nrow(sm) > 0L && sm$n_low_coverage > 0L) {
        shiny::tags$p(sprintf("%d pairs have low gene coverage and are not counted.", sm$n_low_coverage))
      },
      if (nrow(tt$skipped) > 0L) {
        shiny::tags$ul(lapply(
          paste0(tt$skipped$cohort, ": ", tt$skipped$reason), shiny::tags$li
        ))
      }
    )
  })
  output$threshold_transfer_plot <- shiny::renderPlot({
    pairs <- threshold_transfer_sel()$pairs
    shiny::validate(shiny::need(nrow(pairs) > 0L, "No evaluable cohort pairs for this signature."))
    SigBenchR::plot_threshold_transfer(pairs, "heatmap", signature = pairs$signature[1])
  })
  output$threshold_transfer_table <- shiny::renderTable({
    pairs <- threshold_transfer_sel()$pairs
    if (nrow(pairs) == 0L) return(NULL)
    pairs[, c(
      "train_cohort", "test_cohort", "test_auc", "sens_raw", "spec_raw", "ba_raw",
      "sens_z", "spec_z", "ba_z", "oracle_ba", "oracle_cv_ba",
      "transfer_drop_raw", "transfer_drop_cv_raw", "threshold_shift_flag",
      "transfer_status", "normalization_match", "low_coverage"
    )]
  }, digits = 3)

  .format_beyond_inf_df <- function(pc) {
    if (!is.data.frame(pc) || nrow(pc) == 0L) return(pc)
    pc$analysis_status_explanation <- .translate_analysis_status(pc$analysis_status)
    cols <- c(
      "cohort", "n", "n_pos", "n_neg", "epv", "low_epv",
      "r_with_infiltration", "vif", "high_collinearity", "jaccard_overlap",
      "auc_infiltration_only", "auc_combined",
      "delta_auc_combined", "sd_delta_auc", "delta_min", "delta_max",
      "delta_auc_ci_low", "delta_auc_ci_high",
      "beta_adjusted", "or_adjusted", "p_adjusted", "lrt_p", "lrt_p_adj_bh",
      "adds_independent_value", "exploratory_independent",
      "analysis_status", "analysis_status_explanation",
      "converged", "separation_flag"
    )
    pc[, intersect(cols, names(pc)), drop = FALSE]
  }

  output$beyond_inf_table <- if (requireNamespace("DT", quietly = TRUE)) {
    DT::renderDT({
      bi <- beyond_inf_res()
      .dt_round(.format_beyond_inf_df(bi$per_cohort))
    })
  } else NULL
  output$beyond_inf_fallback <- shiny::renderTable({
    .format_beyond_inf_df(beyond_inf_res()$per_cohort)
  })
}

shiny::shinyApp(ui, server)
