# Scientific honesty regressions from the 2026 JITC-style audit

test_that("gene-background thresholds are a single contract across helpers and null", {
  thr <- SigBenchR:::.gene_bg_thresholds()
  expect_identical(thr$narrow_max, 10000L)
  expect_identical(thr$full_min, 15000L)

  expect_identical(
    SigBenchR:::.classify_gene_background(2800L),
    "subsampled_panel_cohort"
  )
  expect_identical(
    SigBenchR:::.classify_gene_background(12000L),
    "intermediate_gene_background"
  )
  expect_identical(
    SigBenchR:::.classify_gene_background(16000L),
    "full_transcriptome"
  )
  expect_identical(
    SigBenchR:::.classify_gene_background(18000L, partial_ortholog = TRUE),
    "partial_ortholog_subset"
  )

  set.seed(11)
  mat <- matrix(
    rnorm(80 * 20),
    nrow = 80L,
    dimnames = list(paste0("G", 1:80), paste0("S", 1:20))
  )
  y <- rep(c(1L, 0L), each = 10L)
  names(y) <- colnames(mat)
  np <- null_permutation_test(
    mat, y, n_genes = 3L, exclude_genes = paste0("G", 1:3),
    method = "mean", n_perm = 10L, seed = 1L
  )
  expect_identical(np$background_type, "subsampled_panel_cohort")
})

test_that("weighted scores claim published scale only for method=mean and warn otherwise", {
  w <- c(STAT1 = 0.250229, CXCL9 = 0.074135, CD276 = -0.023900)
  mat <- matrix(
    rnorm(3 * 8, mean = 5),
    nrow = 3,
    dimnames = list(names(w), paste0("S", 1:8))
  )
  sc_mean <- score_signature(mat, weights = w, method = "mean", min_genes = 2L)
  expect_true(isTRUE(sc_mean$weights_as_published))
  expect_true(isTRUE(sc_mean$weighted))

  expect_warning(
    sc_z <- score_signature(mat, weights = w, method = "zscore", min_genes = 2L),
    "method = 'mean'"
  )
  expect_false(isTRUE(sc_z$weights_as_published))
})

test_that("GEP/Myeloid known_limitations document scale and bulk caveats", {
  sigs <- get_builtin_signatures(include_controls = FALSE)
  expect_true(grepl("method='mean'", sigs$T_Cell_Inflamed_GEP$known_limitations, fixed = TRUE))
  expect_true(grepl("CCL5", sigs$T_Cell_Inflamed_GEP$known_limitations, fixed = TRUE))
  expect_true(grepl("near chance", sigs$Myeloid_Suppression$known_limitations, fixed = TRUE))
  expect_true(grepl("CCL3", sigs$Chemokine_12$known_limitations, fixed = TRUE))
})

test_that("beyond infiltration reports Stouffer sign source and beta/delta conflict flags", {
  skip_if_not_installed("pROC")
  set.seed(42)
  n <- 40L
  genes <- c("IFNG", "CXCL9", "STAT1", "CD8A", "CD8B", "GZMA", paste0("BG", 1:20))
  mat <- matrix(rnorm(length(genes) * n), nrow = length(genes),
                dimnames = list(genes, paste0("S", seq_len(n))))
  # Shared inflammation axis -> high VIF / collinearity path still returns schema
  mat["IFNG", ] <- mat["CD8A", ] + rnorm(n, sd = 0.2)
  mat["CXCL9", ] <- mat["CD8A", ] + rnorm(n, sd = 0.2)
  mat["STAT1", ] <- mat["CD8A", ] + rnorm(n, sd = 0.2)
  y <- rep(c("CR", "PD"), each = 20L)
  ds <- list(c1 = list(
    expr = mat,
    sample_meta = data.frame(sample_id = colnames(mat), response_label = y, stringsAsFactors = FALSE),
    info = list(normalization = "TPM", scale = "log2")
  ))
  bi <- test_beyond_infiltration(
    datasets = ds,
    signature = list(genes = c("IFNG", "CXCL9", "STAT1"), direction = "positive"),
    infiltration_axis = "CD8_T_Cell",
    method = "mean",
    seed = 7L,
    n_folds = 4L,
    n_repeats = 2L
  )
  expect_true("stouffer_sign_source" %in% names(bi$summary))
  expect_identical(bi$summary$stouffer_sign_source[1], "beta_adjusted")
  expect_true("delta_auc_sign_conflict" %in% names(bi$summary))
  expect_true("beta_delta_sign_conflict" %in% names(bi$per_cohort))
})

test_that("report_model emits source gene gap and myeloid bulk caveat alerts", {
  skip_if_not_installed("pROC")
  res <- data.frame(
    dataset = c("van_allen_2015", "van_allen_2015"),
    signature = c("Chemokine_12", "Myeloid_Suppression"),
    method = c("zscore", "zscore"),
    n = c(42L, 42L),
    n_pos = c(19L, 19L),
    n_neg = c(23L, 23L),
    auc = c(0.61, 0.49),
    auc_var = c(0.01, 0.01),
    skipped = c(FALSE, FALSE),
    missing_genes = c("CCL3,CCL4,CCL5,CCL18", ""),
    low_coverage = c(TRUE, FALSE),
    coverage_pct = c(66.7, 100),
    coverage_status = c("low_power", "ok"),
    independent = c(TRUE, TRUE),
    stringsAsFactors = FALSE
  )
  sm <- data.frame(
    signature = c("Chemokine_12", "Myeloid_Suppression"),
    method = c("zscore", "zscore"),
    n_cohorts = c(1L, 1L),
    auc_re = c(0.61, 0.49),
    auc_re_ci_low = c(0.40, 0.30),
    auc_re_ci_high = c(0.80, 0.70),
    i2_logit = c(0, 0),
    stringsAsFactors = FALSE
  )
  m <- build_report_model(results = res, summary_tbl = sm)
  ids <- m$tier1$alerts$rule_id
  expect_true("R_SOURCE_GENE_GAP" %in% ids)
  expect_true("R_MYELOID_BULK_CAVEAT" %in% ids)
})
