# Cross-cohort cutoff transfer: simulations with known truth, then contracts.

# Signature genes G1..Gk share a per-sample factor (a co-expressed module).
# `effect` is the responder shift of that factor; the default gives AUC 0.80:
# qnorm(0.8) * sqrt(2) * sqrt(1 + 0.5^2 / 6). `shift` and `scale` change the
# expression scale of the whole cohort without touching the ranking of samples.
sim_cohort <- function(n = 200, effect = 1.215, prev = 0.4, shift = 0, scale = 1,
                       k = 6L, sd_neg = 1, normalization = "synthetic") {
  y <- rep(1:0, c(round(n * prev), n - round(n * prev)))
  f <- stats::rnorm(n, sd = ifelse(y == 1L, 1, sd_neg)) + effect * y
  noise <- matrix(stats::rnorm(k * n, sd = 0.5), k)
  expr <- 8 + shift + scale * (rep(f, each = k) + noise)
  dimnames(expr) <- list(paste0("G", seq_len(k)), sprintf("S%03d", seq_len(n)))
  list(
    expr = expr,
    sample_meta = data.frame(
      sample_id = colnames(expr), response_label = ifelse(y == 1L, "CR", "PD"),
      stringsAsFactors = FALSE
    ),
    info = list(scale = "log2", normalization = normalization)
  )
}
sig <- list(SIG = list(genes = paste0("G", 1:6), direction = "<", derived_from = character(0)))
transfer <- function(a, b, signatures = sig, ..., n_boot = 200L, cv_repeats = 5L) {
  cross_cohort_transfer(
    list(A = a, B = b), signatures, ..., n_boot = n_boot, cv_repeats = cv_repeats
  )
}
a_to_b <- function(tt) tt$pairs[tt$pairs$train_cohort == "A", ]
simulate_pairs <- function(reps, seed, make_a, make_b, ...) {
  withr::with_seed(seed, do.call(rbind, lapply(seq_len(reps), function(i) {
    a_to_b(transfer(make_a(), make_b(), ..., seed = i))
  })))
}

test_that("same distribution: AUC and cutoff both transfer, and false flags are rare", {
  p <- simulate_pairs(60, 11, sim_cohort, sim_cohort)
  expect_equal(mean(p$test_auc), 0.80, tolerance = 0.03)
  # Best possible balanced accuracy at AUC 0.80 is pnorm(qnorm(0.8) / sqrt(2)) = 0.724
  expect_equal(mean(p$ba_raw), 0.72, tolerance = 0.03)
  expect_lt(abs(mean(p$transfer_drop_cv_raw)), 0.02)
  expect_lt(abs(mean(p$transfer_drop_cv_z)), 0.02)
  expect_lte(mean(p$threshold_shift_flag), 0.05)
  expect_lte(mean(p$threshold_shift_flag_z), 0.05)
})

test_that("small identical cohorts rarely raise a flag although the apparent drop is often large", {
  small <- function() sim_cohort(n = 40)
  p <- simulate_pairs(100, 12, small, small)
  expect_gt(mean(p$transfer_drop_raw >= 0.10), 0.10)
  expect_lte(mean(p$threshold_shift_flag), 0.05)
  # The oracle on the test cohort is optimistic; the cross-validated one is not
  expect_gt(mean(p$oracle_ba), 0.74)
  expect_lt(abs(mean(p$oracle_cv_ba) - 0.71), 0.03)
})

test_that("shift and scale drift: AUC survives, raw cutoff collapses, z-score restores it", {
  drift <- list(
    up = function() sim_cohort(shift = 6),
    down = function() sim_cohort(shift = -6),
    scaled = function() sim_cohort(shift = 6, scale = 3)
  )
  for (nm in names(drift)) {
    p <- simulate_pairs(8, 13, sim_cohort, drift[[nm]])
    expect_true(all(p$test_auc > 0.70), info = nm)
    expect_true(all(abs(p$ba_raw - 0.5) < 0.06), info = nm)
    expect_true(all(p$collapsed_raw), info = nm)
    expect_true(all(p$threshold_shift_flag), info = nm)
    expect_false(any(p$collapsed_z), info = nm)
    expect_equal(mean(p$ba_z), 0.72, tolerance = 0.05, info = nm)
    expect_gte(mean(p$transfer_status == "scale_shift"), 0.75)
    if (nm == "up") expect_true(all(p$sens_raw > 0.95 & p$spec_raw < 0.10))
    if (nm == "down") expect_true(all(p$sens_raw < 0.10 & p$spec_raw > 0.95))
  }
})

test_that("a real change of distribution is not repaired by standardization", {
  # Test non-responders are far more variable and mostly low, which moves the
  # cohort mean and SD in a way that is unrelated to scale
  odd <- function() {
    d <- sim_cohort(n = 300, effect = 0, prev = 0.5)
    y <- d$sample_meta$response_label == "CR"
    low <- which(!y)[1:60]
    d$expr[, low] <- d$expr[, low] - 60
    d$expr[, which(!y)[-(1:60)]] <- d$expr[, which(!y)[-(1:60)]] - 2.5
    d$expr <- d$expr + 6
    d
  }
  p <- simulate_pairs(6, 14, sim_cohort, odd)
  expect_true(all(p$test_auc > 0.8))
  expect_true(all(p$threshold_shift_flag & p$threshold_shift_flag_z))
  expect_true(all(p$transfer_status == "distribution_shift"))
})

test_that("standardization costs accuracy when responder fractions differ", {
  p <- simulate_pairs(
    40, 15,
    function() sim_cohort(prev = 0.15), function() sim_cohort(prev = 0.70)
  )
  expect_lt(abs(mean(p$transfer_drop_cv_raw)), 0.03)
  expect_gt(mean(p$ba_raw - p$ba_z), 0.02)
})

test_that("a co-expressed module without signal is not reported as a transfer failure", {
  p <- simulate_pairs(
    100, 16,
    function() sim_cohort(n = 60, effect = 0),
    function() sim_cohort(n = 60, effect = 0, shift = 6)
  )
  expect_equal(mean(p$test_auc), 0.5, tolerance = 0.05)
  # The raw cutoff collapses, but there is no ranking signal to lose
  expect_true(all(p$collapsed_raw))
  expect_lte(mean(p$threshold_shift_flag), 0.05)
  expect_gt(mean(p$transfer_status == "not_informative"), 0.85)
  expect_gt(mean(p$oracle_ba), 0.55)
  expect_lt(abs(mean(p$oracle_cv_ba) - 0.5), 0.03)
})

test_that("nothing learned on the training cohort depends on the test cohort", {
  withr::local_seed(17)
  a <- sim_cohort()
  b <- sim_cohort(shift = 2)
  relabelled <- b
  relabelled$sample_meta$response_label <- sample(b$sample_meta$response_label)
  rescaled <- b
  rescaled$expr <- b$expr * 2 - 3
  train_cols <- c("train_threshold", "train_threshold_z", "train_auc")
  for (strategy in c("youden", "fixed_specificity")) {
    ref <- a_to_b(transfer(a, b, threshold_strategy = strategy))
    lab <- a_to_b(transfer(a, relabelled, threshold_strategy = strategy))
    sca <- a_to_b(transfer(a, rescaled, threshold_strategy = strategy))
    expect_identical(lab[train_cols], ref[train_cols])
    expect_identical(sca[train_cols], ref[train_cols])
    expect_false(identical(lab$test_auc, ref$test_auc))
    # Standardized transfer is unaffected by a linear change of the test scale
    expect_equal(sca$ba_z, ref$ba_z)
    # Test labels only change the evaluation, not the calls: overall positive
    # rate at the transferred cutoffs stays the same
    rate <- function(p, s) {
      f <- p$test_responder_fraction
      f * p[[paste0("sens_", s)]] + (1 - f) * (1 - p[[paste0("spec_", s)]])
    }
    expect_equal(rate(lab, "raw"), rate(ref, "raw"))
    expect_equal(rate(lab, "z"), rate(ref, "z"))
  }
})

test_that("a negative-direction signature gives the mirrored result", {
  withr::local_seed(18)
  a <- sim_cohort()
  b <- sim_cohort(shift = 3)
  flip <- function(d) {
    d$expr <- 16 - d$expr
    d
  }
  neg <- list(SIG = utils::modifyList(sig$SIG, list(direction = ">")))
  p <- a_to_b(transfer(a, b))
  q <- a_to_b(transfer(flip(a), flip(b), neg))
  same <- c(
    "train_auc", "test_auc", "sens_raw", "spec_raw", "ba_raw", "sens_z", "spec_z",
    "ba_z", "oracle_ba", "oracle_cv_ba", "transfer_status"
  )
  expect_equal(q[same], p[same])
  # A wrong direction is reported below 0.5, never flipped
  wrong <- a_to_b(transfer(a, b, neg))
  expect_lt(wrong$test_auc, 0.35)
  expect_identical(wrong$transfer_status, "not_informative")
})

test_that("cutoffs match a brute-force search and handle ties", {
  withr::local_seed(19)
  for (i in 1:20) {
    s <- round(stats::rnorm(40), 1)
    y <- rep(1:0, 20)
    ba <- function(t) mean(c(mean(s[y == 1] >= t), mean(s[y == 0] < t)))
    u <- sort(unique(s))
    best <- max(vapply((u[-1] + u[-length(u)]) / 2, ba, numeric(1)))
    expect_equal(ba(.learn_cutoff(s, y)), best)
    cut <- .learn_cutoff(s, y, "fixed_specificity", 0.80)
    expect_gte(mean(s[y == 0] < cut), 0.80)
    ok <- Filter(function(t) mean(s[y == 0] < t) >= 0.80, (u[-1] + u[-length(u)]) / 2)
    expect_equal(mean(s[y == 1] >= cut), max(vapply(ok, function(t) mean(s[y == 1] >= t), 1)))
  }
  expect_identical(.learn_cutoff(rep(1, 6), rep(1:0, 3)), NA_real_)
  expect_identical(.learn_cutoff(c(1, 2), c(0, 1)), 1.5)
  # The top-scoring sample is a non-responder, so specificity 0.9 is unreachable
  expect_identical(.learn_cutoff(1:4, c(0, 1, 1, 0), "fixed_specificity", 0.9), NA_real_)
})

test_that("transfer_status covers every combination", {
  st <- function(big, sure, informative = TRUE) .transfer_status(informative, big, sure)
  expect_identical(st(c(TRUE, TRUE), c(TRUE, TRUE), FALSE), "not_informative")
  expect_identical(st(c(FALSE, FALSE), c(FALSE, FALSE)), "no_shift_detected")
  expect_identical(st(c(TRUE, FALSE), c(TRUE, FALSE)), "scale_shift")
  expect_identical(st(c(TRUE, TRUE), c(TRUE, TRUE)), "distribution_shift")
  expect_identical(st(c(FALSE, TRUE), c(FALSE, TRUE)), "standardization_harms")
  expect_identical(st(c(TRUE, FALSE), c(FALSE, FALSE)), "inconclusive")
  expect_identical(st(c(TRUE, TRUE), c(TRUE, FALSE)), "inconclusive")
  expect_identical(st(c(TRUE, FALSE), c(NA, FALSE)), "inconclusive")
})

test_that("results are reproducible and leave the global RNG alone", {
  withr::local_seed(20)
  a <- sim_cohort(n = 40)
  b <- sim_cohort(n = 40)
  set.seed(5L)
  before <- .Random.seed
  r1 <- transfer(a, b, seed = 1L)
  expect_identical(.Random.seed, before)
  expect_identical(transfer(a, b, seed = 1L), r1)
  expect_false(identical(transfer(a, b, seed = 2L)$pairs$ba_raw_ci_low, r1$pairs$ba_raw_ci_low))
  expect_true(all(is.finite(r1$pairs$ba_raw_ci_low) & is.finite(r1$pairs$ba_z_ci_high)))
  # Without intervals no pair can be flagged
  r0 <- transfer(a, b = sim_cohort(shift = 6), n_boot = 0L)$pairs
  expect_true(all(is.na(r0$ba_raw_ci_low)))
  expect_false(any(r0$threshold_shift_flag %in% TRUE))
  expect_false(any(r0$transfer_status == "scale_shift"))
})

test_that("normalization, scale type, gene sets and independence are reported", {
  withr::local_seed(21)
  a <- sim_cohort(normalization = "TPM")
  b <- sim_cohort(normalization = "FPKM", shift = 2)
  b$expr <- b$expr[1:5, ]
  sg <- list(SIG = utils::modifyList(sig$SIG, list(derived_from = "a")))
  expect_warning(tt <- transfer(a, b, sg), "heterogeneous normalizations: TPM, FPKM")
  p <- a_to_b(tt)
  expect_false(p$normalization_match)
  expect_identical(p$score_scale, "absolute")
  expect_identical(p$n_genes_shared, 5L)
  expect_false(p$gene_set_match)
  expect_false(p$independent)
  expect_identical(tt$summary$n_informative, c(0L, 0L))
  expect_identical(tt$summary$n_non_independent, c(2L, 2L))
  expect_no_warning(z <- transfer(a, b, sg, method = "zscore"))
  expect_true(all(z$pairs$score_scale == "cohort_relative"))
  a$info$normalization <- "unknown"
  expect_true(is.na(a_to_b(transfer(a, b))$normalization_match))
})

test_that("unusable input is skipped with a reason or rejected", {
  withr::local_seed(22)
  a <- sim_cohort(n = 40)
  flat <- a
  flat$expr[] <- 5
  one_class <- a
  one_class$sample_meta$response_label <- "CR"
  tt <- cross_cohort_transfer(
    list(A = a, B = sim_cohort(n = 40), FLAT = flat, ONE = one_class),
    c(sig, list(MISSING = paste0("X", 1:5))), n_boot = 20L, cv_repeats = 1L
  )
  expect_identical(nrow(tt$pairs), 2L)
  why <- function(s, co) tt$skipped$reason[tt$skipped$signature == s & tt$skipped$cohort == co]
  expect_match(why("SIG", "FLAT"), "Constant score")
  expect_match(why("SIG", "ONE"), "Single response class|both|class", ignore.case = TRUE)
  expect_match(why("MISSING", "A"), "below min_genes")

  none <- transfer(flat, flat)
  expect_identical(nrow(none$pairs), 0L)
  expect_error(plot_threshold_transfer(none), "No cohort pairs")
  expect_error(cross_cohort_transfer(list(A = a), sig), "at least 2")
  expect_error(cross_cohort_transfer(list(A = a, A = a), sig), "unique names")
  expect_error(transfer(a, a, target_specificity = 1), "between 0 and 1")
  expect_error(transfer(a, a, n_boot = -1L), "non-negative")
})

test_that("summary leaves out each cohort in turn and ignores controls", {
  withr::local_seed(23)
  ds <- list(A = sim_cohort(), B = sim_cohort(), C = sim_cohort(shift = 6))
  sg <- c(sig, list(NegCtrl_X = sig$SIG))
  sm <- cross_cohort_transfer(ds, sg, n_boot = 100L, cv_repeats = 3L)$summary
  overall <- sm[sm$scope == "overall", ]
  expect_identical(overall$n_pairs, 6L)
  expect_identical(overall$n_flagged, 4L)
  loo <- sm[sm$scope == "leave_one_cohort_out", ]
  expect_setequal(loo$excluded_cohort, c("A", "B", "C"))
  expect_identical(loo$n_flagged[loo$excluded_cohort == "C"], 0L)
  expect_identical(loo$n_flagged[loo$excluded_cohort == "A"], 2L)
})

test_that("plots build for both types", {
  withr::local_seed(24)
  tt <- transfer(sim_cohort(), sim_cohort(shift = 6))
  for (ty in c("scatter", "heatmap")) {
    p <- plot_threshold_transfer(tt, ty)
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
  }
  expect_error(plot_threshold_transfer(tt, signature = "nope"), "not found")
})

# Report model, HTML report, bundle, generated code and Shiny panel -----------

test_that("report model stores the result without changing anything else", {
  withr::local_seed(25)
  ds <- list(A = sim_cohort(), B = sim_cohort(shift = 6))
  res <- run_benchmark(sig, ds, methods = "zscore", compute_pr = FALSE)
  tt <- transfer(ds$A, ds$B)
  base <- build_report_model(res)
  model <- build_report_model(res, threshold_transfer = tt)
  expect_identical(model$tier2$threshold_transfer, tt)
  expect_null(base$tier2$threshold_transfer)
  expect_identical(model$tier1, base$tier1)
  expect_identical(
    build_reproducibility_manifest(res, report_model = model)$reproducibility_hash,
    build_reproducibility_manifest(res, report_model = base)$reproducibility_hash
  )
})

test_that("bundle and HTML report contain the analysis and always use mean scores", {
  withr::local_seed(26)
  ds <- list(
    A = sim_cohort(normalization = "TPM"),
    B = sim_cohort(shift = 6, normalization = "FPKM"),
    C = sim_cohort(normalization = "TPM")
  )
  res <- suppressWarnings(run_benchmark(sig, ds, methods = "zscore", compute_pr = FALSE))
  pl <- list(datasets = ds, signatures = sig, heatmap_method = "zscore")
  out <- withr::local_tempdir()
  suppressWarnings(export_publication_bundle(
    res, out, params_list = pl, method = "zscore", zip = FALSE
  ))
  expect_true(all(c(
    "table_threshold_transfer.csv", "table_threshold_transfer_summary.csv",
    "fig_threshold_transfer.png", "fig_threshold_transfer.pdf"
  ) %in% list.files(out)))
  tab <- utils::read.csv(file.path(out, "table_threshold_transfer.csv"))
  expect_identical(nrow(tab), 6L)
  expect_true(all(tab$method == "mean"))
  expect_true(all(tab$threshold_shift_flag[tab$test_cohort == "B"]))

  # One cohort: the tables exist but are empty, and the legend says why
  solo <- withr::local_tempdir()
  suppressWarnings(export_publication_bundle(
    res[res$dataset == "A", ], solo, zip = FALSE,
    params_list = list(datasets = ds["A"], signatures = sig, heatmap_method = "zscore")
  ))
  expect_true(file.exists(file.path(solo, "table_threshold_transfer.csv")))
  expect_false(file.exists(file.path(solo, "fig_threshold_transfer.png")))
  expect_match(
    paste(readLines(file.path(solo, "figure_legends.txt")), collapse = "\n"),
    "fig_threshold_transfer: SKIPPED", fixed = TRUE
  )

  skip_if_not_installed("rmarkdown")
  skip_if_not(rmarkdown::pandoc_available())
  html <- file.path(out, "report.html")
  suppressWarnings(export_report(
    res, summarize_auc(res), data.frame(), params_list = pl, output_file = html
  ))
  txt <- paste(readLines(html, warn = FALSE), collapse = " ")
  expect_match(txt, "Cutoff Transfer Between Cohorts", fixed = TRUE)
  expect_match(txt, "Different normalizations:</strong> 4 of 6", fixed = TRUE)
  expect_match(txt, "scale shift", fixed = TRUE)
  expect_match(txt, "Leaving Out Each Cohort", fixed = TRUE)
})

test_that("generated R code includes the transfer step", {
  code <- generate_r_code(
    signature_name = "IFNG6", dataset_names = c("riaz_2017", "gide_2019"), methods = "zscore"
  )
  expect_match(code, "cross_cohort_transfer(", fixed = TRUE)
  expect_match(code, "threshold_transfer = threshold_transfer", fixed = TRUE)
  expect_no_error(parse(text = code))
})

test_that("Shiny panel follows the run snapshot", {
  skip_if_not_installed("shiny")
  withr::local_envvar(c(SIGBENCHR_CACHE_DIR = withr::local_tempdir()))
  env <- new.env(parent = globalenv())
  source(system.file("shiny", "app.R", package = "SigBenchR"), local = env)
  expect_match(as.character(env$ui), "threshold_transfer_plot", fixed = TRUE)
  suppressWarnings(shiny::testServer(env$server, {
    session$setInputs(
      sig_choice = "IFNG6", custom_genes = "", datasets = c("gide_2019", "hugo_2016"),
      methods = "zscore", direction = "<", sd_handling = "exclude",
      coverage_threshold = 0.70, sensitivity_threshold = 0.10,
      compute_pr = FALSE, compute_null = FALSE, n_boot = 0L, n_perm = 10L,
      match_expression = FALSE, seed = 42L, heatmap_method = "zscore",
      forest_sig = "IFNG6", beyond_inf_sig = "IFNG6", beyond_inf_axis = "CD8_T_Cell"
    )
    session$setInputs(run = 1L)
    tt <- report_model()$tier2$threshold_transfer
    expect_identical(nrow(tt$pairs), 2L)
    expect_true(all(tt$pairs$method == "mean"))
    html <- paste(as.character(output$threshold_transfer_summary$html), collapse = " ")
    expect_match(html, "of 2 cohort pairs are informative", fixed = TRUE)
    expect_match(output$threshold_transfer_table, "gide_2019", fixed = TRUE)

    session$setInputs(datasets = "gide_2019", run = 2L)
    expect_error(output$threshold_transfer_table, "at least two cohorts")
  }))
})
