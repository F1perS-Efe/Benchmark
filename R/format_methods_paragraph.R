#' Manuscript-ready Methods + Limitations paragraphs
#'
#' Builds copy-paste English Methods and Limitations text from a completed
#' benchmark snapshot (results + params + optional report model / manifest).
#' Suitable for HTML reports, publication bundles, and Shiny export.
#'
#' @param results `run_benchmark()` output `data.frame`.
#' @param params_list Named list of run parameters.
#' @param report_model Optional [build_report_model()] object.
#' @param manifest Optional [build_reproducibility_manifest()] object.
#' @param rules_path Optional interpretation rules YAML path.
#'
#' @return Named list with `methods`, `limitations`, and `text` (both joined).
#' @export
format_methods_paragraph <- function(results,
                                     params_list = list(),
                                     report_model = NULL,
                                     manifest = NULL,
                                     rules_path = NULL) {
  if (is.null(params_list)) {
    params_list <- list()
  }
  rules <- tryCatch(load_interpretation_rules(rules_path), error = function(e) NULL)
  method <- if (!is.null(params_list$heatmap_method) &&
                nzchar(as.character(params_list$heatmap_method)[1])) {
    as.character(params_list$heatmap_method)[1]
  } else if (is.list(report_model) && !is.null(report_model$tier1$active_method)) {
    as.character(report_model$tier1$active_method)[1]
  } else if (is.data.frame(results) && "method" %in% names(results)) {
    prefer_primary_method(unique(as.character(results$method)), primary = "zscore")
  } else {
    "zscore"
  }
  sd_txt <- if (!is.null(params_list$sd_handling)) {
    as.character(params_list$sd_handling)[1]
  } else {
    "exclude"
  }
  cov_thr <- if (!is.null(params_list$coverage_threshold) &&
                 is.finite(as.numeric(params_list$coverage_threshold)[1])) {
    as.numeric(params_list$coverage_threshold)[1]
  } else {
    0.70
  }
  seed_txt <- if (!is.null(params_list$seed)) as.character(params_list$seed)[1] else "NA"
  n_perm <- if (!is.null(params_list$n_perm)) as.integer(params_list$n_perm)[1] else NA_integer_
  null_on <- isTRUE(params_list$compute_null)
  rules_ver <- if (is.list(manifest) && !is.null(manifest$rules_meta$version)) {
    as.character(manifest$rules_meta$version)[1]
  } else if (is.list(rules) && !is.null(rules$version)) {
    as.character(rules$version)[1]
  } else {
    "unknown"
  }
  rules_md5 <- if (is.list(manifest) && !is.null(manifest$rules_meta$md5)) {
    as.character(manifest$rules_meta$md5)[1]
  } else {
    "NA"
  }
  repro <- if (is.list(manifest) && !is.null(manifest$reproducibility_hash)) {
    as.character(manifest$reproducibility_hash)[1]
  } else {
    "NA"
  }
  n_coh <- if (is.data.frame(results) && "dataset" %in% names(results)) {
    length(unique(as.character(results$dataset)))
  } else {
    0L
  }
  n_sig <- if (is.data.frame(results) && "signature" %in% names(results)) {
    length(unique(as.character(results$signature)))
  } else {
    0L
  }

  methods <- paste0(
    "Gene signature discrimination was evaluated with SigBenchR across ",
    n_coh, " cohort", if (n_coh == 1L) "" else "s", " and ",
    n_sig, " signature", if (n_sig == 1L) "" else "s",
    " without cross-platform expression pooling (scoring method: ", method,
    "; SD handling: ", sd_txt,
    "; gene coverage threshold: ", sprintf("%.0f%%", 100 * cov_thr),
    "; RNG seed: ", seed_txt, "). ",
    "Cohort-level ROC-AUC and 95% CIs used DeLong's method; PR-AUC used stratified bootstrap when enabled. ",
    if (null_on) {
      paste0(
        "Random-gene null permutation (",
        if (is.finite(n_perm)) paste0("n_perm = ", n_perm, "; ") else "",
        "within-method and global BH FDR) calibrated discrimination against matched backgrounds. ",
        "A label-permutation null (fixed signature, permuted response labels, same number of permutations) was reported alongside, and disagreement between the two nulls was flagged at raw p = 0.05. "
      )
    } else {
      "Null permutation was not enabled for this run. "
    },
    "Beyond-infiltration models used fold-inside preprocessing with paired CV delta-AUC and directional Stouffer synthesis on raw LRT p-values ",
    "(Tier-1 independent-value claims require BH-adjusted LRT). ",
    "Cross-cohort AUC synthesis used logit-AUC REML with truncated HKSJ intervals. ",
    "Interpretation rules version ", rules_ver, " (MD5 ", rules_md5,
    "); reproducibility hash ", repro, "."
  )

  limitations <- paste(
    "This analysis is a research exploration workflow, not a calibrated clinical decision device.",
    "Bundled melanoma ICI demo matrices are gene-panel subsets unless full-transcriptome Zenodo artifacts are cached;",
    "null calibration and ss_rank depend on the gene background in use.",
    "Weighted signatures (e.g. T_Cell_Inflamed_GEP) recover the published linear predictor only with method=mean on log2 expression.",
    "Small-k meta-analysis (k < 5), low EPV, high VIF, and unreliable PR CIs are exploratory.",
    "Bundled melanoma demo cohorts include OS months (riaz_2017/gide_2019 also PFS); remote Zenodo cohorts add urothelial/RCC/melanoma survival after fetch_cohort().",
    "Cox PH uses direction-oriented scores; Kaplan-Meier High/Low strata use raw expression scores."
  )

  list(
    methods = methods,
    limitations = limitations,
    text = paste(c(methods, "", limitations), collapse = "\n")
  )
}
