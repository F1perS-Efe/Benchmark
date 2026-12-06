meta_rows <- function(treatment, endpoint_type, cancer_type = "melanoma") {
  n <- max(length(treatment), length(endpoint_type), length(cancer_type))
  data.frame(
    dataset = paste0("c", seq_len(n)),
    treatment = rep_len(treatment, n),
    endpoint_type = rep_len(endpoint_type, n),
    cancer_type = rep_len(cancer_type, n),
    stringsAsFactors = FALSE
  )
}

strong_results <- function(treatment) {
  k <- length(treatment)
  data.frame(
    dataset = paste0("c", seq_len(k)),
    signature = "SigA",
    method = "zscore",
    auc = 0.80,
    n = 60L,
    skipped = FALSE,
    independent = TRUE,
    coverage_status = "ok",
    low_coverage = FALSE,
    treatment = treatment,
    endpoint_type = "RECIST",
    cancer_type = "melanoma",
    stringsAsFactors = FALSE
  )
}

strong_summary <- function() {
  data.frame(
    signature = "SigA",
    method = "zscore",
    n_datasets = 5L,
    n_cohorts = 5L,
    auc_n_weighted = 0.80,
    auc_re = 0.80,
    auc_re_ci_low = 0.72,
    auc_re_ci_high = 0.87,
    i2_logit = 10,
    note = "",
    stringsAsFactors = FALSE
  )
}

enrich_strong <- function(treatment, pooled_unstratified) {
  rules <- load_interpretation_rules()
  cards <- SigBenchR:::.build_signature_cards(strong_summary(), rules)
  SigBenchR:::.enrich_signature_cards(
    cards = cards,
    results = strong_results(treatment),
    rules = rules,
    active_method = "zscore",
    pooled_unstratified = pooled_unstratified
  )
}

test_that("(i) cohorts differing in treatment are flagged with both values", {
  h <- SigBenchR:::.pooled_heterogeneity(meta_rows(c("anti-CTLA4", "anti-PD1"), "RECIST"))
  expect_true(h$flag)
  expect_match(h$description, "treatment=", fixed = TRUE)
  expect_match(h$description, "anti-CTLA4", fixed = TRUE)
  expect_match(h$description, "anti-PD1", fixed = TRUE)
})

test_that("(ii) cohorts differing only in endpoint_type are flagged", {
  h <- SigBenchR:::.pooled_heterogeneity(meta_rows("anti-PD1", c("RECIST", "clinical_benefit")))
  expect_true(h$flag)
  expect_match(h$description, "endpoint_type=", fixed = TRUE)
  expect_false(grepl("treatment=", h$description, fixed = TRUE))
})

test_that("(iii) identical metadata is not flagged", {
  h <- SigBenchR:::.pooled_heterogeneity(meta_rows(rep("anti-PD1", 3), "RECIST"))
  expect_false(h$flag)
})

test_that("(iv) NA treatment with otherwise identical metadata is not flagged", {
  h <- SigBenchR:::.pooled_heterogeneity(meta_rows(c(NA, "anti-PD1", "anti-PD1"), "RECIST"))
  expect_false(h$flag)
})

test_that("(v) single cohort, NULL, zero rows and missing columns are not flagged", {
  expect_false(SigBenchR:::.pooled_heterogeneity(meta_rows("anti-PD1", "RECIST"))$flag)
  expect_false(SigBenchR:::.pooled_heterogeneity(NULL)$flag)
  expect_false(SigBenchR:::.pooled_heterogeneity(meta_rows(character(0), character(0))[0, ])$flag)
  expect_false(SigBenchR:::.pooled_heterogeneity(data.frame(dataset = c("a", "b")))$flag)
})

test_that("(vi) E1_STRONG card pooled across heterogeneous cohorts is capped to E2_MODERATE", {
  het <- c("anti-CTLA4", rep("anti-PD1", 4))
  capped <- enrich_strong(het, pooled_unstratified = TRUE)
  expect_identical(capped$rule_id[1], "E2_MODERATE")
  expect_identical(capped$verdict_label[1], "Moderate")
  expect_true(isTRUE(capped$pooled_heterogeneous[1]))
  chain <- strsplit(capped$rule_chain[1], " > ", fixed = TRUE)[[1]]
  expect_true("POOLED_HETEROGENEOUS_DOWNGRADE" %in% chain)
  expect_match(
    capped$why_text[1],
    "Downgraded because the pooled estimate mixes cohorts with different treatment/endpoint/cancer type.",
    fixed = TRUE
  )

  homo <- enrich_strong(rep("anti-PD1", 5), pooled_unstratified = TRUE)
  expect_identical(homo$rule_id[1], "E1_STRONG")
  expect_false(isTRUE(homo$pooled_heterogeneous[1]))
  expect_false(grepl("POOLED_HETEROGENEOUS_DOWNGRADE", homo$rule_chain[1], fixed = TRUE))

  ui <- as.character(render_verdict_cards(capped))
  expect_match(ui, "pooled across heterogeneous treatment/endpoint/cancer type", fixed = TRUE)
})

test_that("(vi-b) unstratified build_report_model raises R_POOLED_HETEROGENEOUS", {
  res <- strong_results(c("anti-CTLA4", rep("anti-PD1", 4)))
  m <- suppressWarnings(build_report_model(
    res,
    summary_tbl = NULL,
    params_list = list(heatmap_method = "zscore")
  ))
  al <- m$tier1$alerts
  expect_true("R_POOLED_HETEROGENEOUS" %in% al$rule_id)
  mv <- al$metric_value[al$rule_id == "R_POOLED_HETEROGENEOUS"]
  expect_match(mv, "treatment=[anti-CTLA4, anti-PD1]", fixed = TRUE)
  expect_true(isTRUE(m$tier1$signature_cards$pooled_heterogeneous[1]))
})

test_that("(vii) caller-supplied stratified summary_tbl does not apply the guard", {
  res <- strong_results(c("anti-CTLA4", rep("anti-PD1", 4)))
  st <- strong_summary()
  st$treatment <- "anti-PD1"
  m <- suppressWarnings(build_report_model(
    res,
    summary_tbl = st,
    params_list = list(heatmap_method = "zscore")
  ))
  cards <- m$tier1$signature_cards
  expect_identical(cards$rule_id[1], "E1_STRONG")
  expect_false(isTRUE(cards$pooled_heterogeneous[1]))
  expect_false(grepl("POOLED_HETEROGENEOUS_DOWNGRADE", cards$rule_chain[1], fixed = TRUE))
  expect_false("R_POOLED_HETEROGENEOUS" %in% m$tier1$alerts$rule_id)
})
