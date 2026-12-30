#' Heatmap of signature vs reference immune-axis correlations
#'
#' Aggregates cohort-level rows to **one cell per** `(signature, reference_axis)`
#' using the median correlation across cohorts. Optional `method` filters a
#' `method` column when present (e.g. multi-method tables).
#'
#' @param ref_axes Output of [correlate_reference_axes()].
#' @param metric Column to plot (`"cor"` default).
#' @param method Optional scoring method to keep when `ref_axes` has a
#'   `method` column. Used in the subtitle even when filtering is a no-op.
#'
#' @return A ggplot object.
#' @export
plot_reference_axes <- function(ref_axes, metric = "cor", method = NULL) {
  if (!is.data.frame(ref_axes) || nrow(ref_axes) == 0L) {
    stop("`ref_axes` cannot be empty.", call. = FALSE)
  }
  if (!metric %in% names(ref_axes)) {
    stop("Column '", metric, "' not found in ref_axes.", call. = FALSE)
  }
  need <- c("signature", "reference_axis")
  miss <- setdiff(need, names(ref_axes))
  if (length(miss) > 0L) {
    stop(
      "`ref_axes` missing required column(s): ",
      paste(miss, collapse = ", "),
      call. = FALSE
    )
  }

  df <- ref_axes
  method_lab <- NULL
  if (!is.null(method) && length(method) >= 1L && nzchar(as.character(method)[1])) {
    method_lab <- as.character(method)[1]
  }
  if ("method" %in% names(df)) {
    if (is.null(method_lab)) {
      method_lab <- as.character(df$method[1])
    }
    df <- df[as.character(df$method) == method_lab, , drop = FALSE]
    if (nrow(df) == 0L) {
      stop(
        "No reference-axis rows available for method '", method_lab, "'.",
        call. = FALSE
      )
    }
  }

  df$plot_metric_raw <- as.numeric(df[[metric]])
  n_cohorts <- if ("cohort" %in% names(df)) {
    length(unique(as.character(df$cohort[!is.na(df$cohort) & nzchar(as.character(df$cohort))])))
  } else {
    NA_integer_
  }
  if (!is.finite(n_cohorts) || n_cohorts < 1L) {
    n_cohorts <- max(
      as.integer(tapply(
        seq_len(nrow(df)),
        list(df$signature, df$reference_axis),
        length
      )),
      na.rm = TRUE
    )
    if (!is.finite(n_cohorts) || n_cohorts < 1L) n_cohorts <- 1L
  }

  keys <- interaction(df$signature, df$reference_axis, drop = TRUE, sep = "\r", lex.order = FALSE)
  agg <- lapply(split(seq_len(nrow(df)), keys), function(idx) {
    sub <- df[idx, , drop = FALSE]
    med <- stats::median(sub$plot_metric_raw, na.rm = TRUE)
    if (!is.finite(med)) med <- NA_real_
    ov <- if ("overlap_flag" %in% names(sub)) any(sub$overlap_flag %in% TRUE) else FALSE
    data.frame(
      signature = as.character(sub$signature[1]),
      reference_axis = as.character(sub$reference_axis[1]),
      plot_metric = med,
      overlap_flag = isTRUE(ov),
      stringsAsFactors = FALSE
    )
  })
  plot_df <- do.call(rbind, agg)
  rownames(plot_df) <- NULL

  plot_df$lab <- ifelse(
    is.finite(plot_df$plot_metric),
    sprintf("%.2f", plot_df$plot_metric),
    "NA"
  )
  plot_df$lab <- ifelse(plot_df$overlap_flag %in% TRUE, paste0(plot_df$lab, "*"), plot_df$lab)
  # Readable contrast on saturated blue/orange tiles
  plot_df$lab_col <- ifelse(
    is.finite(plot_df$plot_metric) & abs(plot_df$plot_metric) >= 0.45,
    "#FFFFFF",
    "#0F172A"
  )

  if (is.null(method_lab) || !nzchar(method_lab)) {
    method_lab <- "unspecified"
  }
  subtitle <- sprintf(
    "Median correlation across k = %d cohorts (method: %s); * indicates Jaccard >= 0.50",
    as.integer(n_cohorts),
    method_lab
  )

  caption <- paste(
    "Cell values are cohort-median Spearman correlations on SD-filtered samples.",
    "Asterisk (*) marks circular gene overlap in any contributing cohort (Jaccard >= 0.50)."
  )
  has_purity <- .purity_axis_name %in% plot_df$reference_axis
  if (has_purity) {
    caption <- paste0(
      caption,
      "\nTumor_Purity: estimated from RNA (ESTIMATE), higher = purer.\nNegative purity correlations are expected for immune signatures."
    )
  }

  pal <- sigbenchr_palette()
  ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = .data$reference_axis,
      y = .data$signature,
      fill = .data$plot_metric
    )
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.4) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$lab, colour = .data$lab_col),
      size = 3.2,
      fontface = "bold",
      show.legend = FALSE
    ) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_gradient2(
      low = unname(pal[["driver"]]),
      mid = "white",
      high = unname(pal[["noise"]]),
      midpoint = 0,
      limits = c(-1, 1),
      breaks = c(-1, -0.5, 0, 0.5, 1),
      labels = c("-1.0", "-0.5", "0", "0.5", "1.0"),
      na.value = unname(pal[["na"]]),
      name = metric
    ) +
    ggplot2::labs(
      title = "Signature vs reference immune axes",
      subtitle = subtitle,
      x = "Reference axis",
      y = "Signature",
      caption = caption
    ) +
    theme_sigbenchr(base_size = 12) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 25, hjust = 1),
      plot.subtitle = ggplot2::element_text(color = "#475569", size = 10, margin = ggplot2::margin(b = 8)),
      legend.text = ggplot2::element_text(color = "#334155", size = 10),
      legend.title = ggplot2::element_text(color = "#1E293B", size = 11)
    )
}
