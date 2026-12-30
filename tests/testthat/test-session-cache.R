# The cohort cache must never change a result, and is off for plain R calls.

.cc_cohort <- function(seed = 1L) {
  lists <- .estimate_gene_lists()
  genes <- c(lists$stromal, lists$immune, setdiff(lists$common, c(lists$stromal, lists$immune))[1:300])
  withr::with_seed(seed, {
    mat <- matrix(
      stats::rnorm(length(genes) * 24L, mean = rep(stats::runif(length(genes), 2, 12), 24L)),
      length(genes), dimnames = list(genes, paste0("S", 1:24))
    )
    list(
      expr = mat,
      sample_meta = data.frame(sample_id = colnames(mat), response_label = rep(c("CR", "PD"), 12L)),
      info = list(scale = "log2", normalization = "TPM")
    )
  })
}

test_that("cached purity, preparation and manifest equal the uncached results", {
  ds <- list(A = .cc_cohort())
  res <- suppressWarnings(run_benchmark(
    list(S = list(genes = rownames(ds$A$expr)[1:5])), ds, methods = "mean",
    compute_pr = FALSE, compute_purity = TRUE
  ))
  all_of_it <- function() {
    m <- suppressWarnings(build_reproducibility_manifest(res, datasets = ds))
    list(
      purity = estimate_tumor_purity(ds$A$expr),
      prepared = .prepare_cohort(ds$A, name = "A"),
      fingerprint = m$cohorts_fingerprint, hash = m$reproducibility_hash
    )
  }
  plain <- all_of_it()
  cache <- new_session_cache()
  expect_identical(with_session_cache(cache, all_of_it()), plain)
  expect_identical(with_session_cache(cache, all_of_it()), plain)
  expect_identical(cache$misses[["purity"]], 1L)
  expect_identical(cache$hits[["purity"]], 1L)
  expect_identical(cache$misses[["expr_md5"]], 1L)
  expect_true(any(is.finite(plain$purity$scores$purity_score)))
})

test_that("different data, settings or names are computed again", {
  a <- .cc_cohort(1L)
  b <- .cc_cohort(2L)
  cache <- new_session_cache()
  with_session_cache(cache, {
    pa <- estimate_tumor_purity(a$expr)
    pb <- estimate_tumor_purity(b$expr)
    estimate_tumor_purity(a$expr, min_coverage = 0.5)
  })
  expect_identical(cache$misses[["purity"]], 3L)
  expect_null(cache$hits[["purity"]])
  expect_false(identical(pa$scores, pb$scores))
  expect_identical(pb, estimate_tumor_purity(b$expr))
  # One changed value is enough
  a$expr[1L, 1L] <- a$expr[1L, 1L] + 1e-9
  with_session_cache(cache, estimate_tumor_purity(a$expr))
  expect_identical(cache$misses[["purity"]], 4L)
})

test_that("the cache is inactive outside its scope, also after an error", {
  cache <- new_session_cache()
  expect_error(with_session_cache(cache, stop("x")), "x")
  expect_null(.session_cache_state$active)
  estimate_tumor_purity(.cc_cohort()$expr)
  expect_length(cache$entries, 0L)
})

test_that("warnings are repeated on reuse and errors are not stored", {
  cache <- new_session_cache()
  noisy <- function() with_session_cache(cache, .cohort_cached("k", list(1), {
    warning("careful")
    5
  }))
  expect_warning(expect_identical(noisy(), 5), "careful")
  expect_warning(expect_identical(noisy(), 5), "careful")
  expect_identical(cache$misses[["k"]], 1L)
  expect_error(with_session_cache(cache, .cohort_cached("e", list(1), stop("bad"))), "bad")
  expect_length(cache$entries, 1L)
})

test_that("the least recently used entries are dropped at the size limit", {
  testthat::local_mocked_bindings(.session_cache_max_bytes = 2500, .package = "SigBenchR")
  cache <- new_session_cache()
  get <- function(i) with_session_cache(cache, .cohort_cached("k", list(i), numeric(100) + i))
  get(1); get(2); get(1); get(3)
  expect_identical(cache$misses[["k"]], 3L)
  expect_identical(get(1)[1], 1)
  expect_identical(cache$misses[["k"]], 3L)
  expect_identical(get(2)[1], 2)
  expect_identical(cache$misses[["k"]], 4L)
})
