tier_card <- function(k, auc_re, ci_low, i2_logit = NA_real_, ci_high = NA_real_) {
  rules <- SigBenchR:::load_interpretation_rules()
  st <- data.frame(
    signature = "SigX",
    method = "zscore",
    n_cohorts = as.integer(k),
    auc_n_weighted = auc_re,
    auc_re = auc_re,
    auc_re_ci_low = ci_low,
    auc_re_ci_high = ci_high,
    i2_logit = i2_logit,
    stringsAsFactors = FALSE
  )
  SigBenchR:::.build_signature_cards(st, rules)
}

test_that("(i) k=4, AUC 0.65, CI lower 0.40 crosses chance -> E3_NONE", {
  cd <- tier_card(4L, 0.65, 0.40, ci_high = 0.85)
  expect_identical(cd$rule_id[1], "E3_NONE")
  expect_false(grepl("CI crosses", cd$priority_tier[1], fixed = TRUE))
  expect_false("R_AUC_CI_CHANCE" %in% strsplit(cd$rule_chain[1], " > ", fixed = TRUE)[[1]])
})

test_that("(ii) k=4, AUC 0.65, CI lower 0.55 above chance -> E2_MODERATE", {
  cd <- tier_card(4L, 0.65, 0.55, ci_high = 0.75)
  expect_identical(cd$rule_id[1], "E2_MODERATE")
})

test_that("(iii) k=4, AUC 0.55 below min_auc -> E3_NONE even with CI above chance", {
  cd <- tier_card(4L, 0.55, 0.52, ci_high = 0.58)
  expect_identical(cd$rule_id[1], "E3_NONE")
})

test_that("(iv) k=7, AUC 0.75, CI lower 0.55, I2 20 -> E1_STRONG (unchanged)", {
  cd <- tier_card(7L, 0.75, 0.55, i2_logit = 20, ci_high = 0.85)
  expect_identical(cd$rule_id[1], "E1_STRONG")
})

test_that("(v) k=7, AUC 0.75, CI lower 0.45 -> E3_NONE", {
  cd <- tier_card(7L, 0.75, 0.45, i2_logit = 20, ci_high = 0.90)
  expect_identical(cd$rule_id[1], "E3_NONE")
})

test_that("(vi) k=1, AUC 0.65, CI missing -> E3_NONE (k<=2 cap, unchanged)", {
  cd <- tier_card(1L, 0.65, NA_real_)
  expect_identical(cd$rule_id[1], "E3_NONE")
})

test_that("(vii) k=0 -> E0_UNEVALUABLE (unchanged)", {
  cd <- tier_card(0L, NA_real_, NA_real_)
  expect_identical(cd$rule_id[1], "E0_UNEVALUABLE")
})
