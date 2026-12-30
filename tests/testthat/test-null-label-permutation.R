# Label-permutation null, inter-gene correlation diagnostics, n_repeats default

# Signature = genes 1..k, a co-expressed module (pairwise correlation sig_rho).
# Background genes share one common factor with pairwise correlation bg_rho.
# `delta` shifts the module factor in responders (in SD units).
sim_module <- function(bg_rho = 0, delta = 0, sig_rho = 0.7,
                       n = 40L, n_genes = 200L, k = 10L) {
  y <- sample(rep(c(1L, 0L), each = n / 2L))
  mat <- sqrt(1 - bg_rho) * matrix(stats::rnorm(n_genes * n), n_genes, n) +
    sqrt(bg_rho) * matrix(stats::rnorm(n), n_genes, n, byrow = TRUE)
  module <- stats::rnorm(n) + delta * y
  mat[seq_len(k), ] <- sqrt(sig_rho) * matrix(module, k, n, byrow = TRUE) +
    sqrt(1 - sig_rho) * matrix(stats::rnorm(k * n), k, n)
  dimnames(mat) <- list(paste0("G", seq_len(n_genes)), paste0("S", seq_len(n)))
  list(mat = mat, y = y, sig = paste0("G", seq_len(k)))
}

run_null <- function(d, seed = 1L, n_perm = 199L, ...) {
  null_permutation_test(
    mat = d$mat, response = d$y, n_genes = length(d$sig),
    exclude_genes = d$sig, signature_genes = d$sig,
    method = "zscore", n_perm = n_perm, seed = seed, ...
  )
}

sim_nulls <- function(n_sim, seed, ...) {
  withr::with_seed(seed, {
    as.data.frame(t(vapply(seq_len(n_sim), function(i) {
      r <- run_null(sim_module(...), seed = i)
      c(comp = r$null_p, label = r$null_p_label,
        rho_obs = r$rho_bar_obs, rho_null = r$rho_bar_null_mean)
    }, numeric(4))))
  })
}

test_that("label null is calibrated for a co-expressed noise module (independent background)", {
  s <- sim_nulls(200L, seed = 3101L, bg_rho = 0)
  rate <- mean(s$label <= 0.05)
  expect_gte(rate, 0.01)
  expect_lte(rate, 0.10)
  expect_gt(mean(s$label), 0.42)
  expect_lt(mean(s$label), 0.58)
  # The module is tight, the random gene sets are not
  expect_equal(mean(s$rho_obs), 0.7, tolerance = 0.05)
  expect_lt(abs(mean(s$rho_null)), 0.02)
})

test_that("label null stays calibrated where a co-expressed background inflates the competitive null", {
  s <- sim_nulls(200L, seed = 3102L, bg_rho = 0.3)
  rate <- mean(s$label <= 0.05)
  expect_gte(rate, 0.01)
  expect_lte(rate, 0.10)
  expect_gt(mean(s$label), 0.42)
  expect_lt(mean(s$label), 0.58)
  # Documents a known limitation of the competitive null; if draws become
  # matched on rho-bar this assertion is expected to need revisiting.
  expect_gt(mean(s$comp <= 0.05), 0.15)
  expect_equal(mean(s$rho_obs), 0.7, tolerance = 0.05)
  expect_equal(mean(s$rho_null), 0.3, tolerance = 0.1)
})

test_that("label null recovers an injected signal", {
  s <- sim_nulls(100L, seed = 3103L, delta = 1)
  expect_gt(mean(s$label <= 0.05), 0.75)
})

test_that("label null respects direction for negative and signed signatures", {
  d <- withr::with_seed(3104L, sim_module(delta = -2))
  neg <- run_null(d, direction = ">")
  expect_lte(neg$null_p_label, 0.01)
  expect_gt(neg$obs_auc, 0.5)
  expect_gt(run_null(d, direction = "<")$null_p_label, 0.95)

  # Up arm rises and down arm falls with response
  up <- withr::with_seed(3105L, sim_module(delta = 2))
  up$mat[6:10, ] <- -up$mat[6:10, ]
  signed <- null_permutation_test(
    up$mat, up$y, n_genes = 5L, n_genes_down = 5L, exclude_genes = up$sig,
    signature_genes = up$sig[1:5], signature_genes_down = up$sig[6:10],
    method = "zscore", n_perm = 199L, seed = 1L
  )
  expect_lte(signed$null_p_label, 0.01)
  # Arms are anti-correlated, so sign-aligned rho-bar is high while the plain mean is not
  expect_gt(signed$rho_bar_obs, 0.6)
  expect_lt(.mean_intergene_cor(up$mat[1:10, ]), 0.1)
})

test_that(".mean_intergene_cor matches cor() for complete, signed and missing data", {
  x <- withr::with_seed(3106L, sim_module(bg_rho = 0.2)$mat[1:14, ])
  brute <- function(x, s = rep(1, nrow(x))) {
    r <- stats::cor(t(x), use = "pairwise.complete.obs") * outer(s, s)
    mean(r[upper.tri(r)])
  }
  s <- rep(c(1, -1), c(9, 5))
  expect_equal(.mean_intergene_cor(x), brute(x), tolerance = 1e-10)
  expect_equal(.mean_intergene_cor(x, s), brute(x, s), tolerance = 1e-10)

  x_na <- x
  x_na[2, 3] <- NA
  x_na[7, 11:13] <- NA
  expect_equal(.mean_intergene_cor(x_na, s), brute(x_na, s), tolerance = 1e-10)

  # Constant genes carry no correlation; fewer than two usable genes give NA
  expect_equal(.mean_intergene_cor(rbind(x, 5)), brute(x), tolerance = 1e-10)
  expect_identical(.mean_intergene_cor(x[1, , drop = FALSE]), NA_real_)
  expect_identical(.mean_intergene_cor(x[0, , drop = FALSE]), NA_real_)
})

test_that("competitive null draws are unchanged by the added label null", {
  d <- withr::with_seed(77L, {
    m <- matrix(
      stats::rnorm(120L * 30L, mean = rep(seq(2, 8, length.out = 120L), 30L)), 120L, 30L,
      dimnames = list(paste0("G", 1:120), paste0("S", 1:30))
    )
    list(m = m, y = rep(c(1L, 0L), 15L))
  })
  sig <- paste0("G", c(5, 25, 45, 65, 85, 105))
  # c(null_p * 61, sum(null_aucs)). Rank sums use platform-stable integer
  # rank means so Mac and Linux keep the same ties.
  ref <- list(
    mean = list(c(16, 33.8577777778), c(7, 30.9466666667)),
    zscore = list(c(18, 33.7466666667), c(10, 30.9466666667)),
    median = list(c(11, 33.1600000000), c(6, 29.8711111111)),
    rank = list(c(23, 34.0622222222), c(12, 30.9422222222)),
    ss_rank = list(c(19, 31.2911111111), c(8, 27.3133333333))
  )
  for (method in names(ref)) {
    for (matched in c(FALSE, TRUE)) {
      r <- null_permutation_test(
        d$m, d$y, n_genes = 6L, exclude_genes = sig, signature_genes = sig,
        method = method, n_perm = 60L, seed = 9L, match_expression = matched
      )
      expect_equal(
        c(r$null_p * 61, sum(r$null_aucs)), ref[[method]][[matched + 1L]],
        tolerance = 1e-9, info = paste(method, matched)
      )
    }
  }
})

test_that("label null is reproducible and leaves the global RNG state alone", {
  d <- withr::with_seed(3107L, sim_module())
  set.seed(5L)
  before <- .Random.seed
  a <- run_null(d, seed = 11L)
  expect_identical(.Random.seed, before)
  expect_identical(a$null_aucs_label, run_null(d, seed = 11L)$null_aucs_label)
  expect_false(identical(a$null_aucs_label, run_null(d, seed = 12L)$null_aucs_label))
  expect_length(a$null_aucs_label, 199L)
})

test_that("null_concordance covers every class and refuses undecidable cases", {
  f <- .classify_null_concordance
  expect_identical(f(0.01, 0.05), "both_significant")
  expect_identical(f(0.20, 0.51), "neither_significant")
  expect_identical(f(0.01, 0.20), "competitive_only")
  expect_identical(f(0.20, 0.01), "label_only")
  expect_identical(f(NA_real_, 0.01), NA_character_)
  expect_identical(f(0.01, NA_real_), NA_character_)
  # With 10 permutations the smallest possible p is 1/11 > 0.05
  expect_identical(f(1 / 11, 1 / 11, n_perm = 10L), NA_character_)
})

test_that("an insufficient gene pool still yields the label null", {
  d <- withr::with_seed(3108L, sim_module(delta = 2, n_genes = 14L))
  expect_warning(r <- run_null(d), "Null pool size")
  expect_identical(r$null_p, NA_real_)
  expect_lte(r$null_p_label, 0.01)
  expect_identical(r$null_concordance, NA_character_)
  expect_gt(r$rho_bar_obs, 0.5)
  expect_identical(r$rho_bar_null_mean, NA_real_)
})

new_cols <- c(
  "null_p_label", "null_p_label_adj_bh", "null_p_label_adj_bh_global",
  "null_concordance", "rho_bar_obs", "rho_bar_null_mean"
)

as_dataset <- function(d) {
  list(
    expr = d$mat,
    sample_meta = data.frame(
      sample_id = colnames(d$mat),
      response_label = ifelse(d$y == 1L, "CR", "PD"),
      stringsAsFactors = FALSE
    ),
    info = list(normalization = "TPM", scale = "log2")
  )
}

test_that("run_benchmark reports label null, BH families and rho-bar columns", {
  ds <- withr::with_seed(3109L, list(
    signal = as_dataset(sim_module(delta = 2)),
    noise = as_dataset(sim_module())
  ))
  sigs <- list(module = list(genes = paste0("G", 1:10)), other = list(genes = paste0("G", 20:27)))
  run <- function(datasets, ...) {
    suppressWarnings(run_benchmark(
      sigs, datasets, methods = c("mean", "zscore"), compute_pr = FALSE, n_perm = 99L, ...
    ))
  }
  res <- run(ds, compute_null = TRUE)
  expect_true(all(new_cols %in% names(res)))
  expect_true(all(is.finite(res$null_p_label)))
  hit <- res$dataset == "signal" & res$signature == "module"
  expect_true(all(res$null_p_label[hit] <= 0.02))
  expect_true(all(res$rho_bar_obs[hit] > 0.5))
  expect_equal(res$null_p_label_adj_bh_global, stats::p.adjust(res$null_p_label, "BH"))
  z <- res$method == "zscore"
  expect_equal(res$null_p_label_adj_bh[z], stats::p.adjust(res$null_p_label[z], "BH"))
  expect_equal(res$null_p_adj_bh_global, stats::p.adjust(res$null_p, "BH"))

  off <- run(ds, compute_null = FALSE)
  expect_true(all(is.na(off[new_cols])))

  bad <- ds$noise
  bad$sample_meta <- NULL
  mixed <- run(c(ds["signal"], list(broken = bad)), compute_null = TRUE)
  expect_identical(names(mixed), names(res))
  expect_true(all(is.na(mixed[mixed$dataset == "broken", new_cols])))
})

test_that("disagreement raises a report alert without changing evidence tiers", {
  ds <- withr::with_seed(3110L, list(A = as_dataset(sim_module(delta = 1))))
  sigs <- list(module = list(genes = paste0("G", 1:10)))
  res <- suppressWarnings(run_benchmark(
    sigs, ds, methods = "zscore", compute_pr = FALSE, compute_null = TRUE, n_perm = 99L
  ))
  sm <- suppressWarnings(summarize_auc(res, method = "zscore", stratify_by = NULL))
  model <- function(r) {
    suppressWarnings(build_report_model(
      results = r, summary_tbl = sm,
      params_list = list(heatmap_method = "zscore", compute_null = TRUE)
    ))
  }
  agree <- res
  agree$null_concordance <- "both_significant"
  differ <- res
  differ$null_concordance <- "competitive_only"
  m_agree <- model(agree)
  m_differ <- model(differ)
  expect_false("NULL-DISAGREEMENT" %in% m_agree$tier1$alerts$rule_id)
  expect_true("NULL-DISAGREEMENT" %in% m_differ$tier1$alerts$rule_id)
  expect_identical(m_agree$tier1$signature_cards, m_differ$tier1$signature_cards)
})

test_that("n_repeats defaults to 20, gives finite intervals and is more seed-stable than 5", {
  expect_identical(formals(test_beyond_infiltration)$n_repeats, 20L)

  ds <- withr::with_seed(3111L, {
    n <- 36L
    y <- rep(c(1L, 0L), each = n / 2L)
    inf <- stats::rnorm(n) + 0.8 * y
    genes <- c("CD8A", "CD8B", "CD3D", "CD3E", paste0("SIG", 1:4))
    mat <- matrix(stats::rnorm(length(genes) * n), length(genes), n,
                  dimnames = list(genes, paste0("S", seq_len(n))))
    mat[1:4, ] <- mat[1:4, ] * 0.4 + matrix(inf, 4L, n, byrow = TRUE)
    list(sim = as_dataset(list(mat = mat, y = y)))
  })
  bi <- function(...) {
    suppressWarnings(test_beyond_infiltration(
      ds, list(genes = paste0("SIG", 1:4)), method = "mean", n_folds = 4L, ...
    ))$per_cohort
  }
  default <- bi()
  expect_true(is.finite(default$delta_auc_ci_low) && is.finite(default$delta_auc_ci_high))
  expect_true(is.na(bi(n_repeats = 5L)$delta_auc_ci_low))

  seed_sd <- function(n_repeats) {
    stats::sd(vapply(1:12, function(s) {
      bi(n_repeats = n_repeats, seed = s)$delta_auc_combined
    }, numeric(1)))
  }
  expect_lt(seed_sd(20L), seed_sd(5L))
})

test_that("match_failed counts draws that cannot be expression-matched", {
  # All 8 signature genes sit in the top expression bin, but the 12-gene pool
  # has fewer than 8 genes in that bin and its neighbour: every draw must fail.
  d <- withr::with_seed(3112L, {
    level <- c(rep(12, 8L), seq(1, 12, length.out = 12L))
    mat <- matrix(stats::rnorm(20L * 20L, mean = level, sd = 0.01), 20L, 20L,
                  dimnames = list(paste0("G", 1:20), paste0("S", 1:20)))
    list(mat = mat, y = rep(c(1L, 0L), 10L), sig = paste0("G", 1:8))
  })
  failed <- run_null(d, n_perm = 30L, match_expression = TRUE)
  expect_identical(failed$match_failed, 30L)
  expect_length(failed$null_aucs, 0L)
  expect_identical(failed$null_p, NA_real_)
  expect_false(exists("match_failed", envir = globalenv(), inherits = FALSE))

  # Same data without matching: every draw succeeds
  expect_identical(run_null(d, n_perm = 30L)$match_failed, 0L)
})
