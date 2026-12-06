bg_alerts <- function(is_subset, n_genes) {
  bg <- data.frame(
    cohort = c("cohort_a", "cohort_b"),
    n_genes = n_genes,
    is_subset = is_subset,
    stringsAsFactors = FALSE
  )
  SigBenchR:::.evaluate_report_alerts(
    results = NULL,
    summary_tbl = NULL,
    ref_axes = NULL,
    rules = load_interpretation_rules(),
    gene_background = bg
  )
}

narrow_metric <- function(alerts) {
  alerts$metric_value[alerts$rule_id == "R_GENE_BG_NARROW"]
}

test_that("is_subset = c(TRUE, TRUE) flags both cohorts above narrow threshold", {
  al <- bg_alerts(c(TRUE, TRUE), c(12000L, 12500L))
  expect_identical(narrow_metric(al), "cohort_a=12000; cohort_b=12500")
})

test_that("is_subset = c(FALSE, FALSE) with large n_genes flags no cohort", {
  al <- bg_alerts(c(FALSE, FALSE), c(12000L, 12500L))
  expect_length(narrow_metric(al), 0L)
})

test_that("is_subset = c(NA, TRUE) flags only the TRUE cohort", {
  al <- bg_alerts(c(NA, TRUE), c(12000L, 12500L))
  expect_identical(narrow_metric(al), "cohort_b=12500")
})

test_that("mixed is_subset = c(TRUE, FALSE) flags only the first cohort", {
  al <- bg_alerts(c(TRUE, FALSE), c(12000L, 12500L))
  expect_identical(narrow_metric(al), "cohort_a=12000")
})
