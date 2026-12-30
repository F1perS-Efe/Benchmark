# test_beyond_purity(): known-ground-truth simulations.

sim_cohort <- function(n, scenario, direction = 1) {
  expr <- purity_background(n)
  p <- measured_purity_z(expr)
  g <- stats::rnorm(n)
  eta <- switch(scenario,
    confounder = 1.3 * p,
    independent = 0.6 * p + 1.4 * g,
    null = rep(0, n)
  )
  signal <- switch(scenario, confounder = p, independent = direction * g, null = g)
  y <- stats::rbinom(n, 1, stats::plogis(eta))
  purity_dataset(add_signature_genes(expr, signal), y)
}

test_that("pure confounder: delta-AUC near 0 and false positives stay nominal", {
  withr::local_seed(101)
  res <- lapply(1:120, function(i) {
    test_beyond_purity(
      list(C = sim_cohort(100, "confounder")), purity_sig(), n_repeats = 2L, seed = i
    )$per_cohort
  })
  res <- do.call(rbind, res)
  # The signature looks predictive on its own ...
  expect_gt(mean(res$p_unadjusted < 0.05), 0.9)
  # ... but adds nothing. One-sided nominal rate is 2.5%; 7.5% is ~3.5 SE above.
  expect_lt(abs(mean(res$delta_auc_purity)), 0.015)
  expect_lte(mean(res$adds_independent_value), 0.075)
  expect_lte(mean(res$lrt_p < 0.05), 0.12)
})

test_that("pure confounder is labelled as such, with a finite default interval", {
  withr::local_seed(102)
  # Weak extra noise in the signature keeps VIF below the failure limit
  expr <- purity_background(200)
  p <- measured_purity_z(expr)
  y <- stats::rbinom(200, 1, stats::plogis(1.3 * p))
  ds <- purity_dataset(add_signature_genes(expr, p + stats::rnorm(200, sd = 0.7)), y)
  bp <- test_beyond_purity(list(C = ds), purity_sig())
  pc <- bp$per_cohort
  expect_identical(pc$purity_confounding_status, "consistent_with_purity_confounding")
  expect_false(pc$adds_independent_value)
  expect_gt(pc$beta_attenuation, 0.5)
  expect_true(is.finite(pc$delta_auc_ci_low) && is.finite(pc$delta_auc_ci_high))
  expect_identical(bp$summary$n_purity_confounded, 1L)
  expect_match(format_beyond_purity_narrative(bp)$text, "consistent with purity confounding")
})

test_that("independent signal is recovered, in both signature directions", {
  withr::local_seed(103)
  for (dir in c(1, -1)) {
    sig <- purity_sig(if (dir == 1) "positive" else "negative")
    hits <- vapply(1:15, function(i) {
      pc <- test_beyond_purity(
        list(C = sim_cohort(120, "independent", dir)), sig, n_repeats = 2L, seed = i
      )$per_cohort
      c(pc$adds_independent_value, pc$delta_auc_purity, pc$beta_adjusted)
    }, numeric(3))
    expect_gte(mean(hits[1, ]), 0.9)
    expect_gt(mean(hits[2, ]), 0.05)
    expect_true(all(hits[3, ] > 0))
  }
  # The same signal with the wrong declared direction must not pass
  wrong <- test_beyond_purity(
    list(C = sim_cohort(150, "independent", -1)), purity_sig("positive"), n_repeats = 2L
  )$per_cohort
  expect_lt(wrong$beta_adjusted, 0)
  expect_false(wrong$adds_independent_value)
  expect_identical(wrong$purity_confounding_status, "no_unadjusted_signal")
})

test_that("known limitation: noisy purity leaves residual confounding", {
  # Response and signature follow latent purity; the covariate is a noisy
  # measurement. The adjusted test is then anti-conservative. This pins the
  # documented limitation; if it fails, revise the documentation.
  withr::local_seed(104)
  rate <- function(reliability) {
    mean(replicate(200, {
      latent <- stats::rnorm(100)
      measured <- sqrt(reliability) * latent + sqrt(1 - reliability) * stats::rnorm(100)
      y <- stats::rbinom(100, 1, stats::plogis(1.2 * latent))
      fit <- .fit_beyond_glm(data.frame(
        response = y,
        sig_score_z = as.numeric(scale(latent + stats::rnorm(100, sd = 0.7))),
        inf_score_z = as.numeric(scale(measured))
      ))
      fit$lrt_p < 0.05 && fit$beta_adj > 0
    }))
  }
  expect_lte(rate(1), 0.075)
  expect_gt(rate(0.54), 0.4)
})

test_that("no leakage: training scaling and predictors ignore the test fold", {
  withr::local_seed(105)
  ds <- sim_cohort(60, "independent")
  y <- as.integer(ds$sample_meta$response_label == "CR")
  tr <- 1:45
  te <- 46:60
  fold <- function(expr, resp) {
    .score_fold_pair(
      tr, te,
      df_glm = data.frame(
        response = resp, x_sig_raw = 0,
        x_inf_raw = estimate_tumor_purity(expr)$scores$purity_score
      ),
      expr_sub = expr, sig = purity_sig(), inf_genes = NULL, method = "zscore"
    )
  }
  ref <- fold(ds$expr, y)
  perturbed <- ds$expr
  perturbed[, te] <- perturbed[, te] * 3 + 5
  perturbed["SIGG1", te] <- 100
  expect_identical(fold(perturbed, y)$tr_df, ref$tr_df)
  # Test labels do not influence any predictor
  flipped <- y
  flipped[te] <- 1L - flipped[te]
  alt <- fold(ds$expr, flipped)
  expect_identical(alt$tr_df, ref$tr_df)
  expect_identical(alt$te_df$sig_score_z, ref$te_df$sig_score_z)
  expect_identical(alt$te_df$inf_score_z, ref$te_df$inf_score_z)
  # Fold scoring really uses the expression matrix, not the placeholder score
  expect_gt(stats::sd(ref$tr_df$sig_score_z), 0.9)
})

test_that("unrelated labels give no gain in out-of-fold AUC", {
  withr::local_seed(106)
  res <- do.call(rbind, lapply(1:60, function(i) {
    test_beyond_purity(
      list(C = sim_cohort(80, "null")), purity_sig(), n_repeats = 2L, seed = i
    )$per_cohort
  }))
  # Leakage would push the combined out-of-fold AUC above chance
  expect_lt(abs(mean(res$auc_combined) - 0.5), 0.04)
  expect_lte(mean(res$adds_independent_value), 0.10)
})

test_that("confounding status covers all four outcomes", {
  pc <- data.frame(
    analysis_status = c("ok", "ok", "ok", "ok", "failed_collinearity", "exploratory_low_epv_or_collinear"),
    low_epv = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE),
    p_unadjusted = c(0.001, 0.001, 0.4, 0.001, 0.001, 0.001),
    beta_unadjusted = 1,
    p_purity = c(0.5, 0.001, 0.001, 0.001, 0.001, 0.001),
    lrt_p = c(0.001, 0.6, 0.6, 0.2, 0.6, 0.6),
    beta_attenuation = c(0, 0.9, 0.9, 0.2, 0.9, 0.9),
    adds_independent_value = c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE)
  )
  expect_identical(.purity_confounding_status(pc), c(
    "independent_of_estimated_purity", "consistent_with_purity_confounding",
    "no_unadjusted_signal", "inconclusive", "inconclusive", "inconclusive"
  ))
})

test_that("partial ESTIMATE coverage caps a positive result at exploratory", {
  withr::local_seed(107)
  ds <- sim_cohort(150, "independent")
  drop <- .estimate_gene_lists()$stromal[71:141]
  ds$expr <- ds$expr[!rownames(ds$expr) %in% drop, ]
  pc <- test_beyond_purity(list(C = ds), purity_sig(), n_repeats = 2L)$per_cohort
  expect_identical(pc$purity_status, "low_power")
  expect_false(pc$adds_independent_value)
  expect_true(pc$exploratory_independent)
})

test_that("unsuitable cohorts are skipped with a reason, not an error", {
  data("datasets_ici", package = "SigBenchR", envir = environment())
  bp <- test_beyond_purity(datasets_ici, get_builtin_signatures()[["IFNG6"]])
  expect_identical(nrow(bp$per_cohort), 0L)
  expect_identical(bp$summary$n_cohorts, 0L)
  expect_setequal(bp$skipped_cohorts$cohort, names(datasets_ici))
  expect_true(all(grepl("^purity_unavailable: insufficient ESTIMATE", bp$skipped_cohorts$reason)))
  expect_match(format_beyond_purity_narrative(bp)$text, "No cohort allowed")
  expect_error(plot_beyond_purity(bp), "No finite")

  withr::local_seed(108)
  ds <- sim_cohort(40, "null")
  absent <- test_beyond_purity(list(C = ds), list(genes = c("NOPE1", "NOPE2", "NOPE3")))
  expect_identical(absent$skipped_cohorts$reason, "signature_score_unavailable")
  ok <- test_beyond_purity(list(C = ds), purity_sig(), n_repeats = 2L)
  expect_s3_class(plot_beyond_purity(ok), "ggplot")
})

test_that("a coefficient that grows after adjustment is disclosed", {
  # Response depends on signal + purity, the signature on signal - purity, so
  # adjusting for purity uncovers a larger signature effect.
  withr::local_seed(109)
  expr <- purity_background(200)
  p <- measured_purity_z(expr)
  g <- stats::rnorm(200)
  y <- stats::rbinom(200, 1, stats::plogis(1.6 * g + 1.0 * p))
  ds <- purity_dataset(add_signature_genes(expr, g - p), y)
  bp <- test_beyond_purity(list(C = ds), purity_sig(), n_repeats = 2L)
  expect_true(bp$per_cohort$adds_independent_value)
  expect_lt(bp$per_cohort$beta_attenuation, -0.5)
  expect_match(format_beyond_purity_narrative(bp)$text, "immune-versus-stromal contrast")
})
