het_rows <- function(treatment, endpoint_type = "RECIST", cancer_type = "melanoma") {
  n <- max(length(treatment), length(endpoint_type), length(cancer_type))
  data.frame(
    dataset = paste0("c", seq_len(n)),
    treatment = rep_len(treatment, n),
    endpoint_type = rep_len(endpoint_type, n),
    cancer_type = rep_len(cancer_type, n),
    stringsAsFactors = FALSE
  )
}

test_that("(i) anti-PD-L1 and anti-PDL1 are the same treatment -> not heterogeneous", {
  het <- SigBenchR:::.pooled_heterogeneity(het_rows(c("anti-PD-L1", "anti-PDL1")))
  expect_false(het$flag)
})

test_that("(ii) anti-PD1 vs anti-PD-L1 -> heterogeneous with normalised description", {
  het <- SigBenchR:::.pooled_heterogeneity(het_rows(c("anti-PD1", "anti-PD-L1")))
  expect_true(het$flag)
  expect_true(grepl("anti-PD1", het$description, fixed = TRUE))
  expect_true(grepl("anti-PDL1", het$description, fixed = TRUE))
  expect_false(grepl("anti-PD-L1", het$description, fixed = TRUE))
})

test_that("(iii) anti-PD1 and anti-pd-1 are the same treatment -> not heterogeneous", {
  het <- SigBenchR:::.pooled_heterogeneity(het_rows(c("anti-PD1", "anti-pd-1")))
  expect_false(het$flag)
})

test_that("(iv) existing behaviours still hold", {
  het_ep <- SigBenchR:::.pooled_heterogeneity(
    het_rows("anti-PD1", endpoint_type = c("RECIST", "clinical_benefit"))
  )
  expect_true(het_ep$flag)
  expect_identical(het_ep$fields, "endpoint_type")

  het_na <- SigBenchR:::.pooled_heterogeneity(het_rows(c("anti-PD1", NA_character_)))
  expect_false(het_na$flag)

  het_one <- SigBenchR:::.pooled_heterogeneity(het_rows("anti-PD1")[1, ])
  expect_false(het_one$flag)
})
