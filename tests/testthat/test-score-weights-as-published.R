gep_fixture <- function(drop = character(0)) {
  gep <- get_builtin_signatures()[["T_Cell_Inflamed_GEP"]]
  set.seed(42L)
  g <- names(gep$weights)
  mat <- matrix(
    rnorm(length(g) * 10L, mean = 5, sd = 1),
    nrow = length(g),
    dimnames = list(g, paste0("S", 1:10))
  )
  list(gep = gep, mat = mat[!rownames(mat) %in% drop, , drop = FALSE])
}

test_that("(i) all 18 GEP genes present + mean -> weights_as_published TRUE", {
  fx <- gep_fixture()
  sc <- score_signature(fx$mat, genes = fx$gep$genes, weights = fx$gep$weights, method = "mean")
  expect_identical(sc$coverage$n_found, 18L)
  expect_true(sc$weights_as_published)
})

test_that("(ii) CCL5 missing + mean -> weights_as_published FALSE, scores unchanged", {
  fx <- gep_fixture(drop = "CCL5")
  sc <- score_signature(fx$mat, genes = fx$gep$genes, weights = fx$gep$weights, method = "mean")
  expect_identical(sc$coverage$n_found, 17L)
  expect_identical(sc$coverage$n_total, 18L)
  expect_false(sc$weights_as_published)
  expect_true(sc$weighted)
  # scores = plain weighted sum over the found genes (no renormalisation)
  w <- fx$gep$weights[rownames(fx$mat)]
  manual <- colSums(fx$mat * w)
  expect_equal(unname(sc$scores), unname(manual[names(sc$scores)]), tolerance = 1e-12)
})

test_that("(iii) all genes present + zscore -> weights_as_published FALSE", {
  fx <- gep_fixture()
  expect_warning(
    sc <- score_signature(fx$mat, genes = fx$gep$genes, weights = fx$gep$weights, method = "zscore"),
    "method = 'mean'"
  )
  expect_false(sc$weights_as_published)
})
