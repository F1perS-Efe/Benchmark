cyto5 <- function() get_builtin_signatures(include_controls = FALSE)[["Cytokine-5"]]

test_that("Cytokine-5 carries the full TCGEx citation, doi and PMID", {
  s <- cyto5()
  expect_true(grepl("TCGEx", s$citation, fixed = TRUE))
  expect_true(grepl("EMBO Rep", s$citation, fixed = TRUE))
  expect_true(grepl("2025;26(7):1863-1890", s$citation, fixed = TRUE))
  expect_true(grepl("TCGEx", s$original_reference, fixed = TRUE))
  expect_identical(s$doi, "10.1038/s44319-025-00407-7")
  expect_identical(s$pmid, "40033050")
})

test_that("Cytokine-5 known_limitations documents selection method and training overlap", {
  lim <- cyto5()$known_limitations
  expect_true(grepl("elastic net", lim, fixed = TRUE))
  expect_true(grepl("not cross-checked against this package's cohorts", lim, fixed = TRUE))
  expect_true(grepl("optimistic", lim, fixed = TRUE))
  # existing statement is kept
  expect_true(grepl("independent = FALSE", lim, fixed = TRUE))
})

test_that("Cytokine-5 genes, derived_from and category are unchanged", {
  s <- cyto5()
  expect_identical(s$genes, c("IFNG", "CXCL9", "CXCL13", "IL21", "CCL5"))
  expect_identical(
    s$derived_from,
    c("van_allen_2015", "hugo_2016", "riaz_2017", "gide_2019")
  )
  expect_identical(s$category, "literature_ici")
})

test_that("other built-in signatures still build with an empty pmid", {
  sigs <- get_builtin_signatures(include_controls = TRUE)
  expect_true(all(vapply(sigs, function(s) is.character(s$pmid) && length(s$pmid) == 1L, logical(1))))
  expect_identical(sigs$IFNG6$pmid, "")
})
