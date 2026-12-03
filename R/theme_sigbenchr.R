#' Shared ggplot2 theme for SigBenchR publication-quality plots
#'
#' Colorblind-friendly defaults used by heatmap, forest, ROC, and gene
#' contribution plots. Does not add package dependencies beyond ggplot2.
#'
#' @param base_size Base font size. Default `12`.
#' @return A ggplot2 theme object.
#' @export
theme_sigbenchr <- function(base_size = 12) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "#E2E8F0", linewidth = 0.3),
      axis.title = ggplot2::element_text(color = "#1E293B"),
      axis.text = ggplot2::element_text(color = "#334155"),
      plot.title = ggplot2::element_text(
        face = "bold", color = "#0F3D5E", hjust = 0, margin = ggplot2::margin(b = 6)
      ),
      plot.caption = ggplot2::element_text(
        color = "#64748B", size = base_size * 0.75, hjust = 0,
        margin = ggplot2::margin(t = 8)
      ),
      legend.title = ggplot2::element_text(color = "#1E293B"),
      legend.text = ggplot2::element_text(color = "#334155"),
      strip.text = ggplot2::element_text(face = "bold", color = "#0F3D5E")
    )
}

#' Colorblind-friendly AUC sequential palette endpoints
#'
#' @return Named character vector with `low`, `mid`, `high`, `na`, `accent`,
#'   `driver`, `noise`.
#' @export
sigbenchr_palette <- function() {
  c(
    low = "#FEF0D9",
    mid = "#FC8D59",
    high = "#B30000",
    na = "#94A3B8",
    accent = "#0F3D5E",
    chance = "#64748B",
    driver = "#0072B2",
    noise = "#D55E00"
  )
}
