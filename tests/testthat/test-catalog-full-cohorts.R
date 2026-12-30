# Sanity checks on cached full-transcriptome cohorts. Never downloads.
#
# Cohort AUCs above 0.5 are deliberately not asserted for negative signatures:
# their published associations are conditional or come from other tumor types.

skip_on_cran()
status <- cohort_cache_status()
ids <- status$cohort_id[status$cached]
if (length(ids) < 7L) skip("Full-transcriptome cohorts are not cached")

ext <- get_builtin_signatures(catalog = "extended")
# readRDS() warns under LC_ALL=C because cohort metadata contains UTF-8 text
cohorts <- suppressWarnings(stats::setNames(
  lapply(ids, load_cohort, prefer_full = TRUE, allow_subset_fallback = FALSE), ids
))
score_of <- function(ds, name) {
  score_for_dataset(ds, signature = ext[[name]], method = "zscore")$scores
}
rho <- function(a, b) {
  vapply(cohorts, function(ds) {
    stats::cor(score_of(ds, a), score_of(ds, b), method = "spearman")
  }, numeric(1))
}
res <- suppressWarnings(run_benchmark(ext, cohorts, methods = "zscore"))

test_that("every new signature reaches the coverage threshold in every cohort", {
  new <- res[res$signature %in% names(ext)[-(1:12)], ]
  expect_identical(nrow(new), 17L * 7L)
  expect_true(all(new$coverage_status == "ok"))
  expect_gte(min(new$coverage_pct), 80)
  expect_false(any(new$skipped %in% TRUE))
})

test_that("Pan_F_TBRS is oriented as declared and measures stroma", {
  flipped <- ext["Pan_F_TBRS"]
  flipped$Pan_F_TBRS$direction <- "positive"
  pos <- suppressWarnings(run_benchmark(flipped, cohorts, methods = "zscore"))
  neg <- res[res$signature == "Pan_F_TBRS", ]
  expect_equal(neg$auc, 1 - pos$auc[match(neg$dataset, pos$dataset)])

  r <- rho("Pan_F_TBRS", "Hallmark_EMT")
  expect_true(all(r > 0.5))
  # The source cohort is excluded from pooling
  expect_identical(neg$dataset[neg$independent %in% FALSE], "imvigor210_2018")
})

test_that("PosCtrl_CD8A tracks cytolytic activity but not ribosomal expression", {
  expect_true(all(rho("PosCtrl_CD8A", "Cytolytic_Activity") > 0.6))
  expect_lt(abs(stats::median(rho("PosCtrl_CD8A", "NegCtrl_Ribosomal"))), 0.2)
})

test_that("positive controls exceed negative controls overall, but not in every cohort", {
  role <- vapply(ext, `[[`, character(1), "control_role")[res$signature]
  expect_gt(
    stats::median(res$auc[role == "positive_control"]),
    stats::median(res$auc[role == "negative_control"]) + 0.05
  )
  # Documented: no immune signal from either positive control in these cohorts
  expect_identical(
    .posctrl_silent_cohorts(res, "zscore", 0.55), c("braun_2020", "hugo_2016")
  )
})
