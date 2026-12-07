negctrl_cards <- function(signatures, aucs) {
  n <- length(signatures)
  summary_tbl <- data.frame(
    signature = signatures,
    method = "zscore",
    n_cohorts = 4L,
    auc_re = aucs,
    auc_n_weighted = aucs,
    auc_ivw = aucs,
    auc_re_ci_low = aucs - 0.10,
    auc_re_ci_high = aucs + 0.10,
    i2_logit = 10,
    tau2_reml = 0.01,
    note = NA_character_,
    stringsAsFactors = FALSE
  )
  results <- data.frame(
    dataset = "c1",
    signature = signatures,
    method = "zscore",
    auc = aucs,
    low_coverage = FALSE,
    skipped = FALSE,
    stringsAsFactors = FALSE
  )
  m <- build_report_model(
    results = results,
    summary_tbl = summary_tbl,
    params_list = list(heatmap_method = "zscore")
  )
  m$tier1$signature_cards
}

ng_rules <- function() SigBenchR:::load_interpretation_rules()$negctrl_comparison

test_that("(i) NegCtrl row gets the n/a label and keeps its detail text", {
  cards <- negctrl_cards(c("SigA", "NegCtrl_Housekeeping"), c(0.75, 0.50))
  neg <- cards[cards$signature == "NegCtrl_Housekeeping", , drop = FALSE]
  expect_identical(neg$negctrl_status[1], "n/a (negative control)")
  expect_identical(neg$negctrl_detail[1], "Row is itself a negative-control signature.")
})

test_that("(ii) non-NegCtrl rows in a run WITH NegCtrl keep pass/fail labels", {
  ng <- ng_rules()
  hi <- negctrl_cards(c("SigA", "NegCtrl_Housekeeping"), c(0.75, 0.50))
  expect_identical(hi$negctrl_status[hi$signature == "SigA"], ng$pass_label)
  lo <- negctrl_cards(c("SigA", "NegCtrl_Housekeeping"), c(0.52, 0.50))
  expect_identical(lo$negctrl_status[lo$signature == "SigA"], ng$fail_label)
})

test_that("(iii) run WITHOUT any NegCtrl keeps the missing label for real signatures", {
  ng <- ng_rules()
  cards <- negctrl_cards(c("SigA", "SigB"), c(0.75, 0.65))
  expect_true(all(cards$negctrl_status == ng$missing_label))
})
