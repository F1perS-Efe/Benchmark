#' Imza x veri seti AUC isi haritasi
#'
#' Kapsama esigi altindaki (`low_coverage`) hucreler gri cizilir; bu durum
#' lejant/caption'da acikca belirtilir (sessizce gecilmez).
#'
#' @param results `run_benchmark()` ciktisi.
#' @param method Belirli bir skorlama yontemi suz. `NULL` ise ilk yontem.
#' @param coverage_threshold 0-1. Varsayilan 0.70.
#' @param show_normalization If `TRUE` (default) and a `normalization` column
#'   is present, cohort axis labels become `"cohort [TPM]"` style and a
#'   heterogeneous-scale caption note is appended.
#'
#' @return `ggplot` nesnesi.
#' @export
plot_auc_heatmap <- function(results,
                             method = NULL,
                             coverage_threshold = 0.70,
                             show_normalization = TRUE) {
  if (!is.data.frame(results) || nrow(results) == 0L) {
    stop("`results` cannot be empty.", call. = FALSE)
  }

  df <- results
  if (is.null(method)) {
    method <- df$method[1]
  }
  df <- df[df$method == method & !(df$skipped %in% TRUE), , drop = FALSE]
  if (nrow(df) == 0L) {
    stop("No non-skipped rows available to plot for the selected method.", call. = FALSE)
  }
  # One tile per (signature, dataset) -- guard against accidental duplicates
  if (all(c("dataset", "signature") %in% names(df))) {
    key <- paste(as.character(df$dataset), as.character(df$signature), sep = "\r")
    if (anyDuplicated(key) > 0L) {
      warning(
        "Duplicate signature x cohort rows for method '", method,
        "'; keeping the first row per cell.",
        call. = FALSE
      )
      df <- df[!duplicated(key), , drop = FALSE]
    }
  }

  # Dusuk kapsama: merkezi siniflandirma ile esigi yeniden hesapla
  if ("coverage_pct" %in% names(df)) {
    df$low_coverage <- .classify_coverage(
      df$coverage_pct,
      ok_threshold = coverage_threshold
    )$low_coverage
  } else if (!"low_coverage" %in% names(df)) {
    df$low_coverage <- FALSE
  }

  df$auc_plot <- df$auc
  df$auc_plot[df$low_coverage] <- NA_real_

  cov_txt <- if ("coverage_label" %in% names(df)) {
    as.character(df$coverage_label)
  } else {
    sprintf("%.0f%%", df$coverage_pct)
  }
  df$cell_label <- ifelse(
    df$low_coverage,
    paste0("low\n", cov_txt),
    sprintf("%.2f", df$auc)
  )
  df$lab_col <- ifelse(
    df$low_coverage %in% TRUE | !is.finite(df$auc_plot) | df$auc_plot < 0.65,
    "#0F172A",
    "#FFFFFF"
  )

  use_norm <- isTRUE(show_normalization) && "normalization" %in% names(df)
  n_suffix <- if ("n" %in% names(df)) {
    ifelse(is.finite(df$n), paste0(" (n=", as.integer(df$n), ")"), "")
  } else {
    rep("", nrow(df))
  }
  if (use_norm) {
    norm_lab <- as.character(df$normalization)
    norm_lab[is.na(norm_lab) | !nzchar(norm_lab)] <- "unknown"
    df$dataset_label <- paste0(as.character(df$dataset), n_suffix, " [", norm_lab, "]")
  } else {
    df$dataset_label <- paste0(as.character(df$dataset), n_suffix)
  }

  caption <- paste0(
    "Grey cells = low gene coverage (< ",
    round(100 * coverage_threshold),
    "%). Grey indicates missing evidence and must not be silently ignored."
  )
  if (use_norm) {
    caption <- paste0(
      caption,
      " Note: Cohorts use heterogeneous expression scales; ",
      "direct cross-cohort expression pooling is not performed."
    )
  }

  ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data$dataset_label,
      y = .data$signature,
      fill = .data$auc_plot
    )
  ) +
    ggplot2::geom_tile(color = "white", linewidth = 0.4) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$cell_label, colour = .data$lab_col),
      size = 3,
      show.legend = FALSE
    ) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_gradientn(
      colours = unname(sigbenchr_palette()[c("low", "mid", "high")]),
      limits = c(0, 1),
      breaks = c(0, 0.25, 0.5, 0.75, 1),
      labels = c("0", "0.25", "0.50", "0.75", "1"),
      na.value = unname(sigbenchr_palette()[["na"]]),
      name = "AUC"
    ) +
    ggplot2::labs(
      title = paste0("AUC heatmap (", method, ")"),
      x = "Cohort",
      y = "Signature",
      caption = caption
    ) +
    theme_sigbenchr(base_size = 12) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
    )
}
