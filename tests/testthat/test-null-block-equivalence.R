# Block scoring of the permutation nulls is a speed change only.

.tied_block <- function(tied, seed, n_draw = 12L) {
  withr::with_seed(seed, {
    n <- sample(20:90, 1L)
    y <- sample(rep(0:1, length.out = n))
    s <- matrix(stats::rnorm(n_draw * n), n_draw)
    list(s = if (tied) round(s * 2) / 2 else s, y = y)
  })
}

test_that("block rank-sum AUC equals pROC and auc_mw on tied and untied data", {
  for (tied in c(FALSE, TRUE)) {
    for (seed in 1:8) {
      d <- .tied_block(tied, seed)
      expect_identical(tied, anyDuplicated(d$s[1L, ]) > 0L)
      for (direction in c("<", ">")) {
        s <- if (direction == ">") -d$s else d$s
        block <- .auc_mw_block(s, d$y)
        ref <- apply(d$s, 1L, function(x) {
          as.numeric(pROC::auc(pROC::roc(d$y, x, levels = c(0, 1), direction = direction, quiet = TRUE)))
        })
        expect_equal(block, ref, tolerance = 1e-12)
        expect_equal(block, apply(s, 1L, auc_mw, response = d$y), tolerance = 1e-12)
      }
    }
  }
})

test_that("block AUC handles missing scores, signed zeros, near ties and one class", {
  d <- .tied_block(TRUE, 3L)
  d$s[2L, 1:4] <- NA
  d$s[5L, ] <- NA
  d$s[7L, 2L] <- Inf
  expect_identical(.auc_mw_block(d$s, d$y), apply(d$s, 1L, auc_mw, response = d$y))
  # -0 ties with 0; values one rounding step apart do not tie
  s <- rbind(c(-0, 0, 1, 1 + .Machine$double.eps), c(1 + .Machine$double.eps, 1, 1, 0))
  expect_identical(.auc_mw_block(s, c(1, 0, 0, 1)), apply(s, 1L, auc_mw, response = c(1, 0, 0, 1)))
  expect_identical(.auc_mw_block(s, rep(1, 4)), c(NA_real_, NA_real_))
  expect_identical(.auc_mw_block(s[0L, , drop = FALSE], c(1, 0, 0, 1)), numeric(0))
})

test_that("sharing a cohort context between signatures and methods changes nothing", {
  d <- .nie_matrix()
  d$mat[2L, 5L] <- NA
  context <- new.env(parent = emptyenv())
  for (method in c("mean", "zscore", "median", "rank", "ss_rank")) {
    for (first in c(1L, 40L)) {
      genes <- paste0("G", first + 0:4)
      args <- list(
        mat = d$mat, response = d$y, n_genes = 5L, exclude_genes = genes,
        method = method, direction = "<", n_perm = 120L, seed = 3L, match_expression = FALSE,
        signature_genes = genes, observed_scores = NULL, min_genes = 3L,
        n_genes_down = 0L, signature_genes_down = NULL, weights = NULL
      )
      shared <- suppressWarnings(do.call(.null_permutation_run, c(args, list(context = context))))
      alone <- suppressWarnings(do.call(null_permutation_test, args))
      expect_identical(shared, alone)
    }
  }
})

test_that("block draws keep label-null calibration and find a negative signal", {
  # Correlated module without any association; gene-gene correlation about 0.8
  n_sim <- 200L
  p <- withr::with_seed(77L, vapply(seq_len(n_sim), function(i) {
    mat <- matrix(stats::rnorm(60L * 36L), 60L, dimnames = list(paste0("G", 1:60), paste0("S", 1:36)))
    mat[1:6, ] <- 0.5 * mat[1:6, ] + rep(stats::rnorm(36L), each = 6L)
    r <- null_permutation_test(
      mat, sample(rep(0:1, 18L)), n_genes = 6L, exclude_genes = paste0("G", 1:6),
      signature_genes = paste0("G", 1:6), method = "zscore", n_perm = 99L, seed = i
    )
    c(r$null_p_label, r$rho_bar_obs)
  }, numeric(2)))
  rate <- mean(p[1L, ] <= 0.05)
  expect_lte(rate, stats::qbinom(0.999, n_sim, 0.05) / n_sim)
  expect_gte(rate, stats::qbinom(0.001, n_sim, 0.05) / n_sim)
  expect_gt(mean(p[2L, ]), 0.6)

  d <- withr::with_seed(9L, {
    y <- rep(1:0, each = 25L)
    mat <- matrix(stats::rnorm(150L * 50L), 150L, dimnames = list(paste0("G", 1:150), paste0("S", 1:50)))
    mat[1:5, ] <- mat[1:5, ] - 1.3 * rep(y, each = 5L)
    list(mat = mat, y = y)
  })
  p_for <- function(direction) {
    r <- null_permutation_test(
      d$mat, d$y, n_genes = 5L, exclude_genes = paste0("G", 1:5), signature_genes = paste0("G", 1:5),
      method = "mean", direction = direction, n_perm = 199L, seed = 1L
    )
    c(r$null_p, r$null_p_label)
  }
  expect_true(all(p_for(">") <= 0.01))
  expect_true(all(p_for("<") > 0.9))
})
