# Verdict layer + primary_method + skip summary + glossary (v0.4.5 plan)

test_that("prefer_primary_method and summarize_skip_reasons behave", {
  expect_identical(prefer_primary_method(c("mean", "zscore"), "zscore"), "zscore")
  expect_identical(prefer_primary_method(c("mean", "rank"), "zscore"), "mean")
  expect_identical(prefer_primary_method(character(0), "zscore"), character(0))

  empty <- summarize_skip_reasons(data.frame())
  expect_equal(nrow(empty), 0L)

  res <- data.frame(
    dataset = c("A", "A", "B"),
    signature = c("S1", "S2", "S1"),
    skipped = c(TRUE, FALSE, TRUE),
    skip_reason = c(
      "Single response class remaining (ROC cannot be computed).",
      NA_character_,
      "Single response class remaining (ROC cannot be computed.)"
    ),
    stringsAsFactors = FALSE
  )
  # normalize second skip reason to identical for aggregation test
  res$skip_reason[3] <- res$skip_reason[1]
  sm <- summarize_skip_reasons(res)
  expect_equal(nrow(sm), 1L)
  expect_equal(sm$n_rows[1], 2L)
  expect_true(grepl("Single response class", sm$skip_reason[1]))
})

test_that("stat_glossary loads YAML terms", {
  g <- stat_glossary()
  expect_true("REML_HKSJ" %in% names(g))
  expect_true(nzchar(stat_glossary("I2")))
  expect_identical(stat_glossary("not_a_real_term"), "")
})

test_that("k < 3 forces exploratory_meta and blocks Strong", {
  rules <- load_interpretation_rules()
  expect_identical(rules$primary_method, "zscore")
  expect_identical(as.integer(rules$small_k_meta$max_cohorts_force_exploratory), 2L)

  sm1 <- data.frame(
    signature = "SigA",
    method = "zscore",
    n_cohorts = 1L,
    auc_n_weighted = 0.80,
    auc_ivw = 0.80,
    auc_re = 0.80,
    auc_re_ci_low = 0.60,
    auc_re_ci_high = 0.95,
    i2_logit = NA_real_,
    stringsAsFactors = FALSE
  )
  m1 <- build_report_model(
    results = data.frame(
      dataset = "c1", signature = "SigA", method = "zscore",
      auc = 0.80, low_coverage = FALSE, skipped = FALSE,
      stringsAsFactors = FALSE
    ),
    summary_tbl = sm1
  )
  card <- m1$tier1$signature_cards
  expect_true(isTRUE(card$exploratory_meta[1]))
  expect_true(grepl("k < 3|exploratory", card$priority_tier[1], ignore.case = TRUE))
  expect_false(identical(card$rule_id[1], "E1_STRONG"))
  expect_true("verdict_label" %in% names(card))
  expect_true("why_text" %in% names(card))
  expect_true("null_status" %in% names(card))
})

test_that("build_report_model prefers YAML primary_method zscore without heatmap override", {
  results <- data.frame(
    dataset = rep(c("c1", "c2"), each = 2),
    signature = rep("SigA", 4),
    method = rep(c("mean", "zscore"), 2),
    n = 30L,
    auc = c(0.55, 0.72, 0.58, 0.74),
    auc_var = 0.01,
    auc_ci_low = c(0.40, 0.55, 0.42, 0.56),
    auc_ci_high = c(0.70, 0.88, 0.72, 0.90),
    independent = TRUE,
    skipped = FALSE,
    low_coverage = FALSE,
    coverage_status = "ok",
    stringsAsFactors = FALSE
  )
  m <- build_report_model(results = results, params_list = list())
  expect_identical(m$tier1$active_method, "zscore")
})

test_that("enriched cards include NegCtrl / null not-run statuses", {
  summary_tbl <- data.frame(
    signature = c("IFNG6", "NegCtrl_Housekeeping"),
    method = c("zscore", "zscore"),
    n_cohorts = c(2L, 2L),
    auc_re = c(0.72, 0.51),
    auc_n_weighted = c(0.72, 0.51),
    auc_ivw = c(0.72, 0.51),
    auc_re_ci_low = c(0.55, 0.40),
    auc_re_ci_high = c(0.85, 0.62),
    i2_logit = c(10, 5),
    tau2_reml = c(0.01, 0.01),
    note = c(NA_character_, NA_character_),
    stringsAsFactors = FALSE
  )
  results <- data.frame(
    dataset = c("c1", "c1"),
    signature = c("IFNG6", "NegCtrl_Housekeeping"),
    method = c("zscore", "zscore"),
    auc = c(0.72, 0.51),
    low_coverage = FALSE,
    skipped = FALSE,
    stringsAsFactors = FALSE
  )
  m <- build_report_model(
    results = results,
    summary_tbl = summary_tbl,
    params_list = list(heatmap_method = "zscore")
  )
  cards <- m$tier1$signature_cards
  ifng <- cards[cards$signature == "IFNG6", , drop = FALSE]
  expect_true(grepl("Null not run|not run", ifng$null_status[1], ignore.case = TRUE))
  expect_true(grepl("Above negative|NegCtrl", ifng$negctrl_status[1], ignore.case = TRUE))
})

test_that("theme_sigbenchr and plot_reference_axes return ggplot", {
  skip_if_not_installed("ggplot2")
  expect_s3_class(theme_sigbenchr(), "theme")
  ra <- data.frame(
    cohort = "c1",
    signature = c("S1", "S1"),
    reference_axis = c("IFN_Gamma", "Cytotoxicity"),
    method = "zscore",
    cor = c(0.9, 0.2),
    overlap_flag = c(TRUE, FALSE),
    stringsAsFactors = FALSE
  )
  p <- plot_reference_axes(ra, method = "zscore")
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$subtitle, "method: zscore", fixed = TRUE)
  expect_equal(nrow(p$data), 2L)
})

test_that("plot_reference_axes aggregates multi-cohort cells to one label", {
  skip_if_not_installed("ggplot2")
  ra <- data.frame(
    cohort = c("c1", "c2", "c3", "c1", "c2", "c3"),
    signature = rep("S1", 6),
    reference_axis = rep(c("IFN_Gamma", "Cytotoxicity"), each = 3),
    method = "zscore",
    cor = c(0.8, 0.9, 0.7, 0.1, 0.2, 0.3),
    overlap_flag = c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )
  p <- plot_reference_axes(ra, method = "zscore")
  expect_equal(nrow(p$data), 2L)
  ifn <- p$data[p$data$reference_axis == "IFN_Gamma", , drop = FALSE]
  expect_equal(ifn$plot_metric[1], 0.8, tolerance = 1e-8)
  expect_true(grepl("*", ifn$lab[1], fixed = TRUE))
  expect_match(p$labels$subtitle, "k = 3", fixed = TRUE)
  fill_scale <- p$scales$get_scales("fill")
  expect_equal(fill_scale$limits, c(-1, 1))
  expect_equal(fill_scale$breaks, c(-1, -0.5, 0, 0.5, 1))
})

test_that("render_verdict_cards builds shiny tags when shiny present", {
  skip_if_not_installed("shiny")
  cards <- data.frame(
    signature = "S1",
    method = "zscore",
    k = 2L,
    auc_re = 0.7,
    auc_re_ci_low = 0.55,
    auc_re_ci_high = 0.85,
    i2_logit = 10,
    priority_tier = "Exploratory Signal",
    rule_id = "E2_MODERATE",
    interpretation = "trend",
    verdict_label = "Moderate",
    why_text = "Because k is small.",
    exploratory_meta = TRUE,
    null_status = "Null not run",
    null_detail = "off",
    negctrl_status = "No NegCtrl in run",
    negctrl_detail = "missing",
    beyond_inf_status = "Beyond infiltration unevaluable",
    beyond_inf_detail = "n/a",
    sd_sensitive = NA,
    sd_status = "SD sensitivity not computed",
    sd_detail = "n/a",
    coverage_warn = FALSE,
    circularity_warn = FALSE,
    stringsAsFactors = FALSE
  )
  ui <- render_verdict_cards(cards)
  expect_true(inherits(ui, "shiny.tag") || inherits(ui, "shiny.tag.list"))
})
