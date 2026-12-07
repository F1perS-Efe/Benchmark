cyto5 <- function() get_builtin_signatures(include_controls = FALSE)[["Cytokine-5"]]

test_that("Cytokine-5 known_limitations no longer claims derivation from bundled cohorts", {
  lim <- cyto5()$known_limitations
  expect_false(grepl("derived across", lim, ignore.case = TRUE))
  expect_false(grepl("bundled melanoma ICI cohorts", lim, fixed = TRUE))
})

test_that("Cytokine-5 known_limitations documents the conservative non-independence flag", {
  lim <- cyto5()$known_limitations
  expect_true(grepl("conservative", lim, fixed = TRUE))
  expect_true(grepl("independent = FALSE", lim, fixed = TRUE))
  expect_true(grepl("overlap", lim, fixed = TRUE))
  expect_true(grepl("unverified", lim, fixed = TRUE))
  for (cohort in c("van_allen_2015", "hugo_2016", "riaz_2017", "gide_2019")) {
    expect_true(grepl(cohort, lim, fixed = TRUE))
  }
})

test_that("Cytokine-5 biological_interpretation mentions elastic net pan-ICI selection", {
  bio <- cyto5()$biological_interpretation
  expect_true(grepl("elastic net", bio, fixed = TRUE))
  expect_true(grepl("pan-ICI", bio, fixed = TRUE))
})

test_that("Cytokine-5 derived_from and independence behaviour are unchanged", {
  s <- cyto5()
  expect_identical(
    s$derived_from,
    c("van_allen_2015", "hugo_2016", "riaz_2017", "gide_2019")
  )
  expect_identical(s$category, "literature_ici")

  skip_if_not_installed("pROC")
  data(datasets_ici, package = "SigBenchR")
  res <- run_benchmark(
    signatures = list(`Cytokine-5` = s),
    datasets = datasets_ici["hugo_2016"],
    methods = "mean",
    compute_pr = FALSE,
    compute_null = FALSE
  )
  expect_true(nrow(res) > 0L)
  expect_true(all(res$independent == FALSE))
})
