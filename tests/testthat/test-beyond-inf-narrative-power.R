bi_fixture <- function(status) {
  n <- length(status)
  list(
    summary = data.frame(
      infiltration_axis = "CD8_T_Cell",
      method = "zscore",
      n_cohorts = n,
      n_independent = 0L,
      combined_lrt_p = 0.40,
      stouffer_z = 0.25,
      direction_conflict = FALSE,
      mean_delta_auc = -0.03,
      stringsAsFactors = FALSE
    ),
    per_cohort = data.frame(
      cohort = paste0("c", seq_len(n)),
      analysis_status = status,
      stringsAsFactors = FALSE
    ),
    skipped_cohorts = data.frame(cohort = character(), reason = character(), stringsAsFactors = FALSE)
  )
}

mixed_status <- c(
  "ok", "ok",
  "exploratory_low_epv_or_collinear", "exploratory_low_epv_or_collinear",
  "exploratory_low_epv_or_collinear", "exploratory_low_epv_or_collinear",
  "failed_collinearity"
)

test_that("(i) all cohorts 'ok' -> no extra power paragraph", {
  narr <- format_beyond_inf_narrative(bi_fixture(rep("ok", 5)))
  expect_length(narr$paragraphs, 2L)
  expect_false(grepl("not evidence of absence", narr$text, fixed = TRUE))
})

test_that("(ii) exploratory / collinear cohorts add one explanatory paragraph", {
  narr <- format_beyond_inf_narrative(bi_fixture(mixed_status))
  expect_length(narr$paragraphs, 3L)
  extra <- narr$paragraphs[3]
  expect_true(grepl("Of the 7 evaluable cohorts", extra, fixed = TRUE))
  expect_true(grepl("4 were exploratory", extra, fixed = TRUE))
  expect_true(grepl("low EPV or collinear", extra, fixed = TRUE))
  expect_true(grepl("1 was not testable because of collinearity (VIF >= 10)", extra, fixed = TRUE))
  expect_true(grepl("not evidence of absence", extra, fixed = TRUE))
  expect_true(grepl("not evidence of absence", narr$text, fixed = TRUE))
})

test_that("(iii) existing paragraphs and technical line are unchanged", {
  base <- format_beyond_inf_narrative(bi_fixture(rep("ok", 7)))
  mixed <- format_beyond_inf_narrative(bi_fixture(mixed_status))
  expect_identical(mixed$paragraphs[1:2], base$paragraphs[1:2])
  expect_identical(mixed$technical_line, base$technical_line)
})

test_that("per_cohort without analysis_status adds no paragraph", {
  bi <- bi_fixture(rep("ok", 3))
  bi$per_cohort$analysis_status <- NULL
  expect_length(format_beyond_inf_narrative(bi)$paragraphs, 2L)
})
