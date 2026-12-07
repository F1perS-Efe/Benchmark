curated <- c("B7_Immune_Exclusion", "Checkpoint_Axis", "Myeloid_Suppression")
literature <- c("IFNG6", "Ayers_Expanded18", "T_Cell_Inflamed_GEP",
                "Cytolytic_Activity", "Chemokine_12", "Cytokine-5")
controls <- c("NegCtrl_Housekeeping", "NegCtrl_Ribosomal", "NegCtrl_Reference_geNorm")

cat_of <- function(sigs) vapply(sigs, function(s) as.character(s$category)[1], character(1))

test_that("(i) curator-assembled panels have category curated_axis", {
  cats <- cat_of(get_builtin_signatures(include_controls = TRUE))
  expect_true(all(cats[curated] == "curated_axis"))
})

test_that("(ii) other literature signatures keep literature_ici", {
  cats <- cat_of(get_builtin_signatures(include_controls = TRUE))
  expect_true(all(cats[literature] == "literature_ici"))
})

test_that("(iii) negative controls keep negative_control", {
  cats <- cat_of(get_builtin_signatures(include_controls = TRUE))
  expect_true(all(cats[controls] == "negative_control"))
})

test_that("(iv) include_controls = FALSE still returns all 9 non-control signatures", {
  sigs <- get_builtin_signatures(include_controls = FALSE)
  expect_length(sigs, 9L)
  expect_true(all(curated %in% names(sigs)))
  expect_true(all(literature %in% names(sigs)))
  expect_false(any(controls %in% names(sigs)))
})

test_that("(v) include_controls = TRUE (also the default) returns 12 signatures", {
  expect_length(get_builtin_signatures(include_controls = TRUE), 12L)
  expect_length(get_builtin_signatures(), 12L)
})

test_that("(vi) exactly the three curated panels carry category curated_axis", {
  cats <- cat_of(get_builtin_signatures(include_controls = TRUE))
  expect_setequal(names(cats)[cats == "curated_axis"], curated)
  expect_identical(
    SigBenchR:::.make_builtin_sig("X", genes = c("A", "B", "C"), category = "curated_axis")$category,
    "curated_axis"
  )
})
