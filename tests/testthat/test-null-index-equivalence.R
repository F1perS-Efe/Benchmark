# The index-based null draws and the once-per-CV gene lookup are speed changes
# only. The reference file was written by the previous name-based code.

test_that("null permutation reproduces the name-based reference in every path", {
  ref <- readRDS(test_path("fixtures", "null_index_reference.rds"))$null
  now <- .nie_null_cases()
  expect_identical(names(now), names(ref))
  for (nm in names(ref)) {
    expect_equal(now[[nm]][.nie_keep], ref[[nm]], tolerance = 1e-10, info = nm)
  }
})

test_that("cross-validated beyond-infiltration reproduces the reference", {
  ref <- readRDS(test_path("fixtures", "null_index_reference.rds"))$beyond
  now <- .nie_beyond_cases()
  expect_identical(names(now), names(ref))
  for (nm in names(ref)) {
    expect_equal(now[[nm]], ref[[nm]], tolerance = 1e-8, info = nm)
  }
})

test_that("label-permutation null keeps its Type-I error for a co-expressed module", {
  # Correlated module, response independent of expression. Random gene sets are
  # less co-expressed, so the competitive null is anti-conservative here.
  n_sim <- 200L
  p <- withr::with_seed(301L, vapply(seq_len(n_sim), function(i) {
    mat <- matrix(stats::rnorm(80L * 40L), 80L, dimnames = list(paste0("G", 1:80), paste0("S", 1:40)))
    mat[1:8, ] <- 0.5 * mat[1:8, ] + rep(stats::rnorm(40L), each = 8L)
    r <- null_permutation_test(
      mat, sample(rep(0:1, 20L)), n_genes = 8L, exclude_genes = paste0("G", 1:8),
      signature_genes = paste0("G", 1:8), method = "mean", n_perm = 99L, seed = i
    )
    c(r$null_p, r$null_p_label, r$rho_bar_obs, r$rho_bar_null_mean)
  }, numeric(4)))
  label_rate <- mean(p[2, ] <= 0.05)
  expect_lte(label_rate, stats::qbinom(0.999, n_sim, 0.05) / n_sim)
  expect_gte(label_rate, stats::qbinom(0.001, n_sim, 0.05) / n_sim)
  expect_gt(mean(p[1, ] <= 0.05), label_rate)
  expect_gt(mean(p[3, ]), 0.5)
  expect_lt(abs(mean(p[4, ])), 0.05)
})

test_that("an injected signal is found in its own direction only", {
  d <- withr::with_seed(5L, {
    y <- rep(1:0, each = 30L)
    mat <- matrix(stats::rnorm(200L * 60L), 200L, dimnames = list(paste0("G", 1:200), paste0("S", 1:60)))
    mat[1:6, ] <- mat[1:6, ] - 1.2 * rep(y, each = 6L)
    list(mat = mat, y = y)
  })
  p_for <- function(direction) {
    null_permutation_test(
      d$mat, d$y, n_genes = 6L, exclude_genes = paste0("G", 1:6),
      signature_genes = paste0("G", 1:6), method = "zscore",
      direction = direction, n_perm = 199L, seed = 1L
    )
  }
  neg <- p_for(">")
  pos <- p_for("<")
  expect_lte(neg$null_p, 0.01)
  expect_lte(neg$null_p_label, 0.01)
  expect_gt(neg$obs_auc, 0.9)
  expect_gt(pos$null_p, 0.9)
})

test_that("the progress callback sees every block and never changes results", {
  data(datasets_demo, package = "SigBenchR")
  data(signatures_demo, package = "SigBenchR")
  run <- function(progress = NULL) {
    suppressWarnings(run_benchmark(
      signatures_demo[c("Cytokine-5", "IFNG6")], datasets_demo, methods = "mean",
      compute_pr = TRUE, n_boot = 20L, compute_null = TRUE, n_perm = 20L,
      seed = 42L, progress = progress
    ))
  }
  seen <- NULL
  plain <- run()
  with_cb <- run(function(done, total, dataset, signature) {
    stats::runif(3L)
    seen <<- rbind(seen, data.frame(done, total, dataset, signature))
  })
  expect_identical(plain, with_cb)
  expect_identical(seen$done, seq_len(nrow(seen)) - 1L)
  expect_true(all(seen$total == 2L * length(datasets_demo)))
})
