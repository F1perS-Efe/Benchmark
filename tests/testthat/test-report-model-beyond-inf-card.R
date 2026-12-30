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
