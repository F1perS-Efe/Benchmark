# Gene background interpretation rules + reproducibility hash differentiation

.make_bg_ds <- function(n_genes, is_subset, name = "toy") {
  set.seed(42)
  n_samp <- 12L
  mat <- matrix(
    abs(rnorm(n_genes * n_samp)) + 0.2,
    nrow = n_genes,
    ncol = n_samp,
    dimnames = list(paste0("G", seq_len(n_genes)), paste0("S", seq_len(n_samp)))
  )
  # Ensure IFNG6 genes exist for scoring when using small panels
  must <- c("IFNG", "CXCL9", "CXCL10", "STAT1", "IDO1", "HLA-DRA")
  for (i in seq_along(must)) {
    if (i <= n_genes) rownames(mat)[i] <- must[i]
  }
  list(
    expr = mat,
    sample_meta = data.frame(
      sample_id = colnames(mat),
      response_label = rep(c("CR", "PD"), length.out = n_samp),
      stringsAsFactors = FALSE
    ),
    info = list(
      normalization = "TPM",
      scale = "log2",
      is_subset = is_subset,
      n_genes = as.integer(n_genes),
      gene_universe = if (isTRUE(is_subset)) "builtin_demo_subset" else "HGNC_protein_coding",
      treatment = "anti-PD1",
      endpoint_type = "RECIST"
    )
  )
}

test_that("narrow gene background triggers R_GENE_BG_NARROW", {
  skip_if_not_installed("pROC")
  ds <- list(narrow_A = .make_bg_ds(2800L, is_subset = TRUE))
  sigs <- list(IFNG6 = list(
    genes = c("IFNG", "CXCL9", "CXCL10", "STAT1", "IDO1", "HLA-DRA"),
    direction = "<",
    derived_from = character(0)
  ))
  res <- suppressWarnings(run_benchmark(
    sigs, ds, methods = "mean",
    compute_pr = FALSE, compute_null = FALSE, seed = 1L
  ))
  expect_true("cohort_n_genes" %in% names(res))
  expect_true(all(res$cohort_n_genes == 2800L))
  expect_true(all(res$cohort_is_subset %in% TRUE))

  m <- build_report_model(results = res, datasets = ds)
  expect_true(is.data.frame(m$tier3$gene_background))
  expect_true(any(m$tier1$alerts$rule_id == "R_GENE_BG_NARROW"))
  expect_false(any(m$tier1$alerts$rule_id == "R_GENE_BG_FULL"))
})

test_that("full transcriptome background does not trigger narrow alert", {
  skip_if_not_installed("pROC")
  # Use 15000 genes but keep matrix modest via sparse construction: still numeric matrix
  ds <- list(full_A = .make_bg_ds(15000L, is_subset = FALSE))
  sigs <- list(IFNG6 = list(
    genes = c("IFNG", "CXCL9", "CXCL10", "STAT1", "IDO1", "HLA-DRA"),
    direction = "<",
    derived_from = character(0)
  ))
  res <- suppressWarnings(run_benchmark(
    sigs, ds, methods = "mean",
    compute_pr = FALSE, compute_null = FALSE, seed = 1L
  ))
  expect_true(all(res$cohort_n_genes == 15000L))
  expect_true(all(res$cohort_is_subset %in% FALSE))

  m <- build_report_model(results = res, datasets = ds)
  expect_false(any(m$tier1$alerts$rule_id == "R_GENE_BG_NARROW"))
  expect_true(any(m$tier1$alerts$rule_id == "R_GENE_BG_FULL"))
})

test_that("reproducibility_hash differs between subset and full_transcriptome tiers", {
  skip_if_not_installed("pROC")
  sigs <- list(IFNG6 = list(
    genes = c("IFNG", "CXCL9", "CXCL10", "STAT1", "IDO1", "HLA-DRA"),
    direction = "<",
    derived_from = character(0)
  ))
  ds_sub <- list(cohort_X = .make_bg_ds(50L, is_subset = TRUE))
  # Full-tier toy: same samples/responses, more genes (append background)
  ds_full_base <- .make_bg_ds(50L, is_subset = FALSE)
  extra <- matrix(
    abs(rnorm(150L * 12L)) + 0.2,
    nrow = 150L,
    ncol = 12L,
    dimnames = list(paste0("BG", seq_len(150L)), colnames(ds_full_base$expr))
  )
  ds_full <- list(cohort_X = list(
    expr = rbind(ds_full_base$expr, extra),
    sample_meta = ds_full_base$sample_meta,
    info = utils::modifyList(
      ds_full_base$info,
      list(is_subset = FALSE, n_genes = 200L, gene_universe = "HGNC_protein_coding")
    )
  ))

  res_sub <- suppressWarnings(run_benchmark(
    sigs, ds_sub, methods = "mean",
    compute_pr = FALSE, compute_null = FALSE, seed = 7L
  ))
  res_full <- suppressWarnings(run_benchmark(
    sigs, ds_full, methods = "mean",
    compute_pr = FALSE, compute_null = FALSE, seed = 7L
  ))
  man_sub <- build_reproducibility_manifest(
    res_sub, params_list = list(methods = "mean", seed = 7L),
    datasets = ds_sub, signatures = sigs
  )
  man_full <- build_reproducibility_manifest(
    res_full, params_list = list(methods = "mean", seed = 7L),
    datasets = ds_full, signatures = sigs
  )
  expect_false(identical(man_sub$reproducibility_hash, man_full$reproducibility_hash))
  expect_identical(man_sub$cohorts_fingerprint$cohort_X$tier, "builtin_subset")
  expect_true(isTRUE(man_sub$cohorts_fingerprint$cohort_X$is_subset))
  expect_false(isTRUE(man_full$cohorts_fingerprint$cohort_X$is_subset))
})

test_that("interpretation_rules version is 1.2.0 with gene_background block", {
  rules <- load_interpretation_rules()
  expect_identical(as.character(rules$version), "1.2.0")
  expect_true(is.list(rules$gene_background))
  expect_identical(rules$gene_background$narrow_rule$id, "R_GENE_BG_NARROW")
  expect_identical(rules$gene_background$full_rule$id, "R_GENE_BG_FULL")
  expect_identical(as.integer(rules$gene_background$narrow_max_genes), 10000L)
  expect_identical(as.integer(rules$gene_background$full_min_genes), 15000L)
  expect_true(is.list(rules$source_gene_gap))
  expect_true(is.list(rules$myeloid_bulk_caveat))
  expect_true(grepl("beta_adjusted", rules$beyond_infiltration$stouffer_note, fixed = TRUE))
})
