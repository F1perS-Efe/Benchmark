# P3-P5: beyond-inf axis narrative, skipped cohorts, null unavailable, missingness

test_that("test_beyond_infiltration records skipped_cohorts without changing successes", {
  set.seed(305)
  n <- 40
  y <- c(rep("CR", 20), rep("PD", 20))
  genes <- c("CD8A", "CD8B", "CD3D", "CD3E", "IFNG", "CXCL9", "STAT1", paste0("BG", 1:20))
  mat <- matrix(rnorm(length(genes) * n), nrow = length(genes), ncol = n)
  rownames(mat) <- genes
  colnames(mat) <- paste0("S", seq_len(n))
  # Make signature somewhat informative
  mat["IFNG", ] <- mat["IFNG", ] + ifelse(y == "CR", 1.2, -0.2)
  mat["CXCL9", ] <- mat["CXCL9", ] + ifelse(y == "CR", 1.0, -0.1)

  ds_ok <- list(
    expr = mat,
    sample_meta = data.frame(sample_id = colnames(mat), response_label = y, stringsAsFactors = FALSE),
    info = list(normalization = "TPM", scale = "log2")
  )
  ds_bad <- list(
    expr = mat[1:3, , drop = FALSE],
    sample_meta = data.frame(sample_id = colnames(mat), response_label = y, stringsAsFactors = FALSE),
    info = list(normalization = "TPM", scale = "log2")
  )

  bi <- suppressWarnings(test_beyond_infiltration(
    datasets = list(bad_cohort = ds_bad, good_cohort = ds_ok),
    signature = list(genes = c("IFNG", "CXCL9", "STAT1"), direction = "<"),
    infiltration_axis = "CD8_T_Cell",
    method = "zscore",
    n_folds = 3L,
    n_repeats = 2L,
    seed = 11L
  ))
  expect_true(is.data.frame(bi$skipped_cohorts))
  expect_true("bad_cohort" %in% bi$skipped_cohorts$cohort)
  expect_true("good_cohort" %in% bi$per_cohort$cohort)
  expect_true(nzchar(bi$skipped_cohorts$reason[bi$skipped_cohorts$cohort == "bad_cohort"][1]))
})

test_that("format_beyond_inf_narrative is calm English and axis-aware", {
  bi <- list(
    summary = data.frame(
      infiltration_axis = "IFN_Gamma",
      method = "zscore",
      n_cohorts = 2L,
      n_independent = 1L,
      combined_lrt_p = 0.04,
      fisher_omnibus_p = 0.03,
      stouffer_z = 1.8,
      direction_conflict = FALSE,
      mean_delta_auc = 0.05,
      stringsAsFactors = FALSE
    ),
    per_cohort = data.frame(cohort = c("a", "b"), stringsAsFactors = FALSE),
    skipped_cohorts = data.frame(
      cohort = "tiny",
      reason = "too_few_overlapping_samples",
      stringsAsFactors = FALSE
    )
  )
  narr <- format_beyond_inf_narrative(bi)
  expect_true(grepl("IFN_Gamma", narr$text, fixed = TRUE))
  expect_true(grepl("1 of 2", narr$text, fixed = TRUE))
  expect_true(grepl("Stouffer", narr$technical_line, fixed = TRUE))
  expect_true(any(grepl("tiny", narr$skipped_lines, fixed = TRUE)))
})

test_that("null unavailable is distinct from null not run", {
  rules <- load_interpretation_rules()
  expect_true(!is.null(rules$null_control$unavailable_label))

  sm <- data.frame(
    signature = "IFNG6",
    method = "zscore",
    n_cohorts = 2L,
    auc_n_weighted = 0.70,
    auc_ivw = 0.70,
    auc_re = 0.70,
    auc_re_ci_low = 0.55,
    auc_re_ci_high = 0.85,
    i2_logit = 10,
    stringsAsFactors = FALSE
  )
  res_not_run <- data.frame(
    dataset = c("c1", "c2"),
    signature = "IFNG6",
    method = "zscore",
    auc = c(0.7, 0.7),
    null_p = c(NA_real_, NA_real_),
    null_p_adj_bh = c(NA_real_, NA_real_),
    background_type = c(NA_character_, NA_character_),
    universe_size = c(NA_integer_, NA_integer_),
    low_coverage = FALSE,
    skipped = FALSE,
    stringsAsFactors = FALSE
  )
  m1 <- build_report_model(results = res_not_run, summary_tbl = sm)
  expect_match(m1$tier1$signature_cards$null_status[1], "Null not run", fixed = TRUE)

  res_unavail <- res_not_run
  res_unavail$background_type <- c("subsampled_panel_cohort", "subsampled_panel_cohort")
  res_unavail$universe_size <- c(2800L, 2800L)
  m2 <- build_report_model(results = res_unavail, summary_tbl = sm)
  expect_match(m2$tier1$signature_cards$null_status[1], "Null unavailable", fixed = TRUE)
})

test_that("summarize_expression_missingness flags high NA cohorts", {
  mat <- matrix(1, nrow = 4, ncol = 5)
  mat[1:2, 1:3] <- NA_real_
  rownames(mat) <- paste0("G", 1:4)
  colnames(mat) <- paste0("S", 1:5)
  ds <- list(
    dirty = list(
      expr = mat,
      sample_meta = data.frame(sample_id = colnames(mat), response_label = rep(c("CR", "PD"), length.out = 5), stringsAsFactors = FALSE),
      info = list(normalization = "TPM", scale = "log2")
    )
  )
  out <- summarize_expression_missingness(ds, threshold = 0.05)
  expect_equal(out$cohort[1], "dirty")
  expect_true(out$flagged[1])
  expect_gt(out$na_fraction[1], 0.05)
})

test_that("Shiny wires beyond-inf axis sync and honesty hooks", {
  skip_if_not_installed("shiny")
  app_path <- file.path("inst", "shiny", "app.R")
  if (!file.exists(app_path)) {
    app_path <- system.file("shiny", "app.R", package = "SigBenchR")
  }
  skip_if_not(nzchar(app_path) && file.exists(app_path))
  ui_html <- paste(readLines(app_path, warn = FALSE), collapse = "\n")
  expect_true(grepl("beyond_inf_axis", ui_html, fixed = TRUE))
  expect_true(grepl("format_beyond_inf_narrative", ui_html, fixed = TRUE))
  expect_true(grepl("infiltration_axis = bi_axis", ui_html, fixed = TRUE))
  expect_true(grepl("Leave-one-out robustness delta threshold", ui_html, fixed = TRUE))
  expect_true(grepl("match_expression = TRUE", ui_html, fixed = TRUE))
  expect_true(grepl("summarize_expression_missingness", ui_html, fixed = TRUE))
  expect_true(grepl("NULL-MATCH", ui_html, fixed = TRUE))
  expect_false(grepl("Robustness threshold \\(arbitrary\\)", ui_html))
})
