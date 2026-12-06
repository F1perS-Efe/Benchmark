# Faz 2 vision: methods paragraph, rule_chain, registry template

test_that("format_methods_paragraph emits Methods + Limitations with rules hash hooks", {
  skip_if_not_installed("pROC")
  data(datasets_demo, package = "SigBenchR")
  data(signatures_demo, package = "SigBenchR")
  res <- suppressWarnings(run_benchmark(
    signatures_demo["IFNG6"],
    datasets_demo["demo_A"],
    methods = "mean",
    compute_pr = FALSE,
    compute_null = FALSE,
    seed = 42L
  ))
  man <- build_reproducibility_manifest(
    res,
    params_list = list(methods = "mean", heatmap_method = "mean", seed = 42L),
    datasets = datasets_demo["demo_A"],
    signatures = signatures_demo["IFNG6"]
  )
  mp <- format_methods_paragraph(
    results = res,
    params_list = list(
      heatmap_method = "mean",
      sd_handling = "exclude",
      coverage_threshold = 0.70,
      seed = 42L,
      compute_null = FALSE
    ),
    manifest = man
  )
  expect_true(nzchar(mp$methods))
  expect_true(nzchar(mp$limitations))
  expect_true(grepl("DeLong", mp$methods, fixed = TRUE))
  expect_true(grepl("not a calibrated clinical", mp$limitations, ignore.case = TRUE))
  expect_true(grepl(man$reproducibility_hash, mp$methods, fixed = TRUE))
})

test_that("signature cards expose rule_chain and k<3 CI-crossing caps Moderate to Weak", {
  rules <- load_interpretation_rules()
  summary_tbl <- data.frame(
    signature = "TinySig",
    method = "zscore",
    n_cohorts = 1L,
    auc_re = 0.72,
    auc_n_weighted = 0.72,
    auc_re_ci_low = 0.42,
    auc_re_ci_high = 0.90,
    i2_logit = NA_real_,
    stringsAsFactors = FALSE
  )
  cards <- SigBenchR:::.build_signature_cards(summary_tbl, rules)
  expect_true("rule_chain" %in% names(cards))
  expect_true(nzchar(cards$rule_chain[1]))
  expect_true(grepl("E3_NONE|Weak", cards$verdict_label[1]) ||
                identical(cards$verdict_label[1], "Weak"))
  expect_true(grepl("R_SMALL_K_META|E3_NONE|E2_MODERATE", cards$rule_chain[1]))
})

test_that("NSCLC registry template ships and is parseable YAML", {
  path <- system.file("extdata", "cohort_registry_template_nsclc.yml", package = "SigBenchR")
  if (!nzchar(path) || !file.exists(path)) {
    path <- file.path("inst", "extdata", "cohort_registry_template_nsclc.yml")
  }
  expect_true(file.exists(path))
  reg <- yaml::read_yaml(path)
  expect_true(is.list(reg$cohorts))
  expect_true("example_nsclc_pd1" %in% names(reg$cohorts))
  expect_identical(reg$cohorts$example_nsclc_pd1$cancer_type, "NSCLC")
  expect_true(is.list(reg$cohorts$example_nsclc_pd1$full_transcriptome))
})

test_that("plot_beyond_infiltration draws from per_cohort delta-AUC", {
  skip_if_not_installed("ggplot2")
  pc <- data.frame(
    cohort = c("A", "B"),
    n = c(40L, 36L),
    epv = c(8, 7),
    delta_auc_combined = c(0.05, 0.02),
    delta_auc_ci_low = c(NA_real_, NA_real_),
    delta_auc_ci_high = c(NA_real_, NA_real_),
    delta_min = c(0.01, -0.01),
    delta_max = c(0.08, 0.04),
    analysis_status = c("ok", "exploratory_low_epv_or_collinear"),
    stringsAsFactors = FALSE
  )
  p <- plot_beyond_infiltration(list(per_cohort = pc, summary = data.frame()))
  expect_s3_class(p, "ggplot")
})
