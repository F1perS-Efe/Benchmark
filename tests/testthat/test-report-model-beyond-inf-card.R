# Beyond-infiltration verdict card: a significant LRT alone is not enough; the
# adjusted effect and the CV delta-AUC must both be positive in the same cohort.

bi_card <- function(bi) {
  results <- data.frame(
    dataset = "C1", signature = "SIG", method = "zscore",
    n = 200L, n_pos = 100L, n_neg = 100L,
    auc = 0.70, auc_ci_low = 0.62, auc_ci_high = 0.78, auc_var = 0.0016,
    coverage_pct = 100, coverage_status = "ok", low_coverage = FALSE,
    independent = TRUE, skipped = FALSE, stringsAsFactors = FALSE
  )
  cards <- suppressWarnings(
    build_report_model(results, beyond_inf = list(SIG = bi))
  )$tier1$signature_cards
  cards[cards$signature == "SIG", ]
}

sim_bi <- function(effect, declared) {
  withr::local_seed(301)
  n <- 200L
  inf <- stats::rnorm(n)
  g <- stats::rnorm(n)
  genes <- function(x, nm) {
    t(vapply(nm, function(i) 6 + x + stats::rnorm(n, sd = 0.5), numeric(n)))
  }
  expr <- rbind(
    genes(inf, c("CD3D", "CD3E", "CD8A", "CD8B")), genes(g, paste0("G", 1:5))
  )
  colnames(expr) <- paste0("S", seq_len(n))
  y <- stats::rbinom(n, 1, stats::plogis(effect * g))
  ds <- list(
    expr = expr,
    sample_meta = data.frame(
      sample_id = colnames(expr), response_label = ifelse(y == 1L, "CR", "PD")
    ),
    info = list(scale = "log2", normalization = "synthetic")
  )
  test_beyond_infiltration(
    list(C1 = ds), list(genes = paste0("G", 1:5), direction = declared), n_repeats = 2L
  )
}

test_that("a significant effect in the wrong direction is not shown as added value", {
  bi <- sim_bi(effect = -1.5, declared = "positive")
  # Precondition: strongly significant, but opposite to the declared direction
  expect_lt(bi$summary$min_lrt_p_adj_bh, 0.05)
  expect_lt(bi$per_cohort$beta_adjusted, 0)
  expect_identical(bi$per_cohort$analysis_status, "ok")
  card <- bi_card(bi)
  expect_identical(card$beyond_inf_status, "No clear added value")
  expect_match(card$beyond_inf_detail, "positive adjusted effect")
})

test_that("true added value still passes, in both declared directions", {
  expect_identical(bi_card(sim_bi(1.5, "positive"))$beyond_inf_status, "Adds value beyond infiltration")
  expect_identical(bi_card(sim_bi(-1.5, "negative"))$beyond_inf_status, "Adds value beyond infiltration")
})

test_that("a non-positive CV delta-AUC blocks the pass label", {
  bi <- sim_bi(1.5, "positive")
  pc <- bi$per_cohort
  pc$delta_auc_combined <- -0.01
  syn <- .synthesize_beyond_cohorts(pc, delta_col = "delta_auc_combined")
  bi$per_cohort <- syn$per_cohort
  bi$summary$n_independent <- sum(syn$per_cohort$adds_independent_value)
  expect_lt(bi$summary$min_lrt_p_adj_bh, 0.05)
  expect_identical(bi_card(bi)$beyond_inf_status, "No clear added value")
})

# Cards built from per-cohort rows with chosen gates (p, beta and delta-AUC
# decide whether a signal exists; low_epv / high_collinearity qualify it).
gate_bi <- function(p, beta = 1, delta = 0.05, low_epv = FALSE, high_vif = FALSE) {
  n <- length(p)
  pc <- data.frame(
    cohort = paste0("C", seq_len(n)), n = 100L, converged = TRUE, separation_flag = FALSE,
    analysis_status = "ok", lrt_p = p, lrt_p_adj_bh = NA_real_, beta_adjusted = beta,
    delta_auc_combined = delta, low_epv = low_epv, high_collinearity = high_vif,
    epv = ifelse(low_epv, 3, 20), vif = ifelse(high_vif, 6, 1.2)
  )
  syn <- .synthesize_beyond_cohorts(pc, delta_col = "delta_auc_combined")
  list(
    per_cohort = syn$per_cohort,
    summary = data.frame(
      signature = "SIG", n_independent = sum(syn$per_cohort$adds_independent_value),
      min_lrt_p_adj_bh = syn$min_lrt_p_adj_bh
    )
  )
}

test_that("low EPV or high VIF without a signal is not called an exploratory signal", {
  for (bi in list(gate_bi(0.6, low_epv = TRUE), gate_bi(0.6, high_vif = TRUE))) {
    expect_false(any(bi$per_cohort$exploratory_independent))
    expect_identical(bi_card(bi)$beyond_inf_status, "No clear added value")
  }
  # Significant but in the wrong direction is not a signal either
  expect_identical(
    bi_card(gate_bi(1e-4, beta = -1, low_epv = TRUE))$beyond_inf_status, "No clear added value"
  )
})

test_that("a signal qualified by low EPV or high VIF is exploratory", {
  for (bi in list(gate_bi(1e-4, low_epv = TRUE), gate_bi(1e-4, high_vif = TRUE))) {
    expect_true(bi$per_cohort$exploratory_independent)
    expect_identical(bi_card(bi)$beyond_inf_status, "Exploratory beyond-infiltration signal")
  }
})

test_that("low EPV in another cohort does not downgrade a cohort passing every gate", {
  bi <- gate_bi(c(1e-4, 0.6), low_epv = c(FALSE, TRUE))
  expect_identical(bi$summary$n_independent, 1L)
  expect_identical(bi_card(bi)$beyond_inf_status, "Adds value beyond infiltration")
})
