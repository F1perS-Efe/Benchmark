chance_summary <- function(signature, k, auc_re, ci_low, ci_high = 0.85) {
  data.frame(
    signature = signature,
    method = "zscore",
    n_cohorts = as.integer(k),
    auc_n_weighted = auc_re,
    auc_re = auc_re,
    auc_re_ci_low = ci_low,
    auc_re_ci_high = ci_high,
    i2_logit = NA_real_,
    stringsAsFactors = FALSE
  )
}

test_that("NULL chance_level falls back to 0.50 in cards and alerts", {
  rules_null <- SigBenchR:::load_interpretation_rules()
  rules_null$auc$chance_level <- NULL
  rules_null$evidence_tiers$moderate$min_ci_low <- 0.40

  st <- chance_summary("SigX", 4L, 0.65, 0.48)

  expect_silent(
    cards <- SigBenchR:::.build_signature_cards(st, rules_null)
  )
  expect_true(grepl("CI crosses 0.50", cards$priority_tier[1], fixed = TRUE))
  expect_true(grepl("<= 0.50.", cards$interpretation[1], fixed = TRUE))
  expect_true(grepl("<= 0.50.", cards$why_text[1], fixed = TRUE))
  expect_true(
    "R_AUC_CI_CHANCE" %in% strsplit(cards$rule_chain[1], " > ", fixed = TRUE)[[1]]
  )

  expect_silent(
    alerts <- SigBenchR:::.evaluate_report_alerts(
      results = data.frame(),
      summary_tbl = st,
      ref_axes = NULL,
      rules = rules_null
    )
  )
  expect_true("R_AUC_CI_CHANCE" %in% alerts$rule_id)
})

test_that("custom chance_level = 0.55 is used in labels, narrative, chain, alerts", {
  rules_custom <- SigBenchR:::load_interpretation_rules()
  rules_custom$auc$chance_level <- 0.55
  rules_custom$evidence_tiers$moderate$min_ci_low <- 0.50

  st <- chance_summary("SigX", 4L, 0.65, 0.52)

  expect_silent(
    cards <- SigBenchR:::.build_signature_cards(st, rules_custom)
  )
  expect_identical(
    cards$priority_tier[1],
    "Exploratory Signal (CI crosses 0.55)"
  )
  expect_true(grepl("<= 0.55.", cards$interpretation[1], fixed = TRUE))
  expect_false(grepl("<= 0.50.", cards$interpretation[1], fixed = TRUE))
  expect_true(grepl("<= 0.55.", cards$why_text[1], fixed = TRUE))
  expect_false(grepl("<= 0.50.", cards$why_text[1], fixed = TRUE))
  expect_true(
    "R_AUC_CI_CHANCE" %in% strsplit(cards$rule_chain[1], " > ", fixed = TRUE)[[1]]
  )

  expect_silent(
    alerts <- SigBenchR:::.evaluate_report_alerts(
      results = data.frame(),
      summary_tbl = st,
      ref_axes = NULL,
      rules = rules_custom
    )
  )
  expect_true("R_AUC_CI_CHANCE" %in% alerts$rule_id)
})

test_that("custom chance_level = 0.55 ranks and picks SigB over SigA", {
  rules_custom <- SigBenchR:::load_interpretation_rules()
  rules_custom$auc$chance_level <- 0.55
  rules_custom$evidence_tiers$moderate$min_ci_low <- 0.50

  st2 <- rbind(
    chance_summary("SigA", 4L, 0.66, 0.52),
    chance_summary("SigB", 4L, 0.62, 0.56)
  )

  expect_silent(
    cards <- SigBenchR:::.build_signature_cards(st2, rules_custom)
  )
  expect_identical(cards$signature[1], "SigB")

  expect_silent(
    best <- SigBenchR:::.pick_best_signature(cards, rules = rules_custom)
  )
  expect_identical(best$signature[1], "SigB")
})

test_that(".pick_best_signature(cards) one-arg call still uses 0.50 default", {
  rules_custom <- SigBenchR:::load_interpretation_rules()
  rules_custom$auc$chance_level <- 0.55
  rules_custom$evidence_tiers$moderate$min_ci_low <- 0.50

  st2 <- rbind(
    chance_summary("SigA", 4L, 0.66, 0.52),
    chance_summary("SigB", 4L, 0.62, 0.56)
  )
  cards <- SigBenchR:::.build_signature_cards(st2, rules_custom)

  expect_silent(
    best_default <- SigBenchR:::.pick_best_signature(cards)
  )
  # Default 0.50: both CI lows are above chance, so higher AUC (SigA) wins.
  expect_identical(best_default$signature[1], "SigA")
})
