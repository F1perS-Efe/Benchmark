# Positive controls in the report model: reference only, never a finding

pc_model <- function(auc, dataset = "C1") {
  results <- do.call(rbind, lapply(seq_along(dataset), function(j) {
    data.frame(
      dataset = dataset[j], signature = names(auc), method = "zscore",
      n = 200L, n_pos = 100L, n_neg = 100L, auc = unname(auc),
      auc_ci_low = unname(auc) - 0.07, auc_ci_high = unname(auc) + 0.07, auc_var = 0.0013,
      coverage_pct = 100, coverage_status = "ok", low_coverage = FALSE,
      independent = TRUE, skipped = FALSE
    )
  }))
  suppressWarnings(build_report_model(results))$tier1
}
card <- function(m, sig) m$signature_cards[m$signature_cards$signature == sig, ]
silent <- function(m) m$alerts[m$alerts$rule_id == "POSCTRL-NO-SIGNAL", ]

test_that("control roles are assigned by catalog and by name prefix", {
  expect_identical(
    .control_role(c("PosCtrl_CD8A", "PosCtrl_Custom", "NegCtrl_Ribosomal", "Random3", "IFNG6", "Mine")),
    c("positive_control", "positive_control", "negative_control", "negative_control", "none", "none")
  )
})

test_that("a positive control is never the best signature", {
  m <- pc_model(c(IFNG6 = 0.65, PosCtrl_CD8A = 0.90, NegCtrl_Ribosomal = 0.50))
  expect_identical(m$best_signature$signature, "IFNG6")
  expect_null(pc_model(c(PosCtrl_CD8A = 0.90))$best_signature)
  expect_false(grepl("PosCtrl_CD8A currently leads", pc_model(c(PosCtrl_CD8A = 0.9))$run_narrative$text, fixed = TRUE))
})

test_that("positive controls leave tiers and the negative-control reference unchanged", {
  base <- c(IFNG6 = 0.65, TLS_Cabrita = 0.53, NegCtrl_Ribosomal = 0.50)
  a <- pc_model(base)
  b <- pc_model(c(base, PosCtrl_CD8A = 0.80, PosCtrl_CXCL9 = 0.70))
  keep <- c("negctrl_status", "negctrl_detail", "verdict_label", "rule_id", "priority_tier")
  for (s in names(base)) {
    expect_identical(as.list(card(a, s)[keep]), as.list(card(b, s)[keep]), info = s)
  }
  expect_identical(card(a, "IFNG6")$posctrl_status, "No PosCtrl in run")
  # Reference is the median of the two controls (0.75)
  expect_identical(card(b, "IFNG6")$posctrl_status, "Below positive controls")
  expect_match(card(b, "IFNG6")$posctrl_detail, "0.750; delta = -0.100", fixed = TRUE)
  expect_identical(card(b, "PosCtrl_CD8A")$posctrl_status, "n/a (positive control)")
  expect_identical(card(b, "NegCtrl_Ribosomal")$posctrl_status, "n/a (negative control)")
  expect_identical(card(pc_model(c(IFNG6 = 0.8, PosCtrl_CD8A = 0.7)), "IFNG6")$posctrl_status, "At or above positive controls")
})

test_that("cohorts without positive-control signal raise an alert only when all controls are silent", {
  m <- pc_model(c(IFNG6 = 0.52, PosCtrl_CD8A = 0.51, PosCtrl_CXCL9 = 0.45), c("B", "A"))
  expect_identical(silent(m)$metric_value, "A, B")
  expect_match(silent(m)$message, "not evidence of absence", fixed = TRUE)
  expect_identical(nrow(silent(pc_model(c(IFNG6 = 0.52, PosCtrl_CD8A = 0.51, PosCtrl_CXCL9 = 0.70)))), 0L)
  expect_identical(nrow(silent(pc_model(c(IFNG6 = 0.52)))), 0L)
})

test_that("custom rule files without positive-control texts still work", {
  rules <- load_interpretation_rules()
  rules$posctrl_comparison <- NULL
  path <- withr::local_tempfile(fileext = ".yml")
  yaml::write_yaml(rules[setdiff(names(rules), c("path", "md5"))], path)
  results <- data.frame(
    dataset = "C1", signature = c("IFNG6", "PosCtrl_CD8A"), method = "zscore",
    n = 100L, n_pos = 50L, n_neg = 50L, auc = c(0.6, 0.5),
    auc_ci_low = 0.4, auc_ci_high = 0.7, auc_var = 0.003, independent = TRUE, skipped = FALSE
  )
  m <- suppressWarnings(build_report_model(results, rules_path = path))$tier1
  expect_true(all(is.na(m$signature_cards$posctrl_status)))
  expect_identical(nrow(silent(m)), 0L)
})
