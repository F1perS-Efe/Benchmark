# Purity in reference axes, run_benchmark(), report model, bundle and code export.

purity_fixture <- function() {
  withr::local_seed(201)
  make <- function(n, confounded) {
    expr <- purity_background(n)
    p <- measured_purity_z(expr)
    g <- stats::rnorm(n)
    signal <- if (confounded) p + stats::rnorm(n, sd = 0.6) else g
    y <- stats::rbinom(n, 1, stats::plogis(if (confounded) 1.4 * p else 1.6 * g))
    # Immune-like genes for the built-in axes and an anti-purity signature
    imm <- t(vapply(1:9, function(i) 6 - p + stats::rnorm(n, sd = 0.6), numeric(n)))
    rownames(imm) <- c("IDO1", "CXCL9", "CXCL10", "HLA-DRA", "STAT1", "IFNG", "GZMA", "GZMB", "PRF1")
    expr <- expr[!rownames(expr) %in% rownames(imm), ]
    purity_dataset(rbind(add_signature_genes(expr, signal), imm), y)
  }
  list(
    ds = list(conf = make(200, TRUE), indep = make(200, FALSE)),
    sigs = list(
      SIG = list(genes = paste0("SIGG", 1:6), direction = "<", derived_from = character(0)),
      IMM = list(genes = c("CXCL9", "CXCL10", "STAT1", "IFNG"), direction = "<", derived_from = character(0))
    )
  )
}
fx <- purity_fixture()

test_that("the purity axis is added without changing existing axis rows", {
  base <- correlate_reference_axes(fx$ds, fx$sigs)
  full <- correlate_reference_axes(fx$ds, fx$sigs, include_purity = TRUE)
  expect_false("Tumor_Purity" %in% base$reference_axis)
  kept <- full[full$reference_axis != "Tumor_Purity", names(base)]
  rownames(kept) <- NULL
  expect_identical(kept, base)

  pur <- full[full$reference_axis == "Tumor_Purity", ]
  expect_identical(nrow(pur), 4L)
  expect_true(all(pur$cor[pur$signature == "IMM"] < -0.5))
  expect_gt(pur$purity_auc[pur$cohort == "conf"][1], 0.65)
  expect_false(any(pur$overlap_flag))
  expect_true(all(is.na(full$purity_auc[full$reference_axis != "Tumor_Purity"])))

  p <- plot_reference_axes(full)
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$caption, "Tumor_Purity")
  expect_false(grepl("Tumor_Purity", plot_reference_axes(base)$labels$caption))
})

test_that("run_benchmark reports purity columns only on request", {
  off <- run_benchmark(fx$sigs, fx$ds, methods = "zscore", compute_pr = FALSE)
  on <- run_benchmark(fx$sigs, fx$ds, methods = "zscore", compute_pr = FALSE, compute_purity = TRUE)
  cols <- grep("^purity_", names(on), value = TRUE)
  expect_setequal(cols, c(
    "purity_auc", "purity_auc_ci_low", "purity_auc_ci_high", "purity_cor",
    "purity_stromal_coverage_pct", "purity_immune_coverage_pct", "purity_status"
  ))
  expect_identical(names(off), names(on))
  expect_true(all(is.na(off[, cols])))
  expect_identical(off[, setdiff(names(off), cols)], on[, setdiff(names(on), cols)])
  expect_true(all(on$purity_status == "ok"))
  axes <- correlate_reference_axes(fx$ds, fx$sigs, include_purity = TRUE)
  axes <- axes[axes$reference_axis == "Tumor_Purity", ]
  expect_equal(on$purity_cor, axes$cor)
  expect_equal(on$purity_auc, axes$purity_auc)
})

test_that("missing purity is reported as a warning, not as a number", {
  data("datasets_ici", package = "SigBenchR", envir = environment())
  sig <- get_builtin_signatures()["IFNG6"]
  expect_warning(
    res <- suppressMessages(run_benchmark(
      sig, datasets_ici["riaz_2017"], methods = "zscore",
      compute_pr = FALSE, compute_purity = TRUE
    )),
    "Tumor purity unavailable.*riaz_2017.*coverage"
  )
  expect_identical(res$purity_status, "invalid")
  expect_true(is.na(res$purity_auc))
  expect_lt(res$purity_stromal_coverage_pct, 20)
  expect_warning(
    correlate_reference_axes(datasets_ici["riaz_2017"], sig, include_purity = TRUE),
    "Tumor_Purity axis unavailable"
  )
})

test_that("cards and alerts expose purity confounding and leave other fields alone", {
  res <- run_benchmark(fx$sigs, fx$ds, methods = "zscore", compute_pr = FALSE)
  bp <- lapply(fx$sigs, function(s) test_beyond_purity(fx$ds["conf"], s, n_repeats = 2L))
  base <- build_report_model(res)
  model <- build_report_model(res, beyond_purity = bp)
  c0 <- base$tier1$signature_cards
  c1 <- model$tier1$signature_cards
  same <- setdiff(names(c0), c("beyond_purity_status", "beyond_purity_detail"))
  expect_identical(c0[same], c1[same])
  expect_true(all(c0$beyond_purity_status == "Beyond purity unevaluable"))
  expect_identical(
    c1$beyond_purity_status[c1$signature == "SIG"], "Consistent with purity confounding"
  )
  al <- model$tier1$alerts
  hit <- al[al$rule_id == "BP-PURITY-CONFOUNDED", ]
  expect_identical(nrow(hit), 1L)
  expect_match(hit$message, "SIG / conf", fixed = TRUE)
  expect_false("BP-PURITY-CONFOUNDED" %in% base$tier1$alerts$rule_id)

  ind <- list(SIG = test_beyond_purity(fx$ds["indep"], fx$sigs$SIG, n_repeats = 2L))
  c2 <- build_report_model(res, beyond_purity = ind)$tier1$signature_cards
  expect_identical(c2$beyond_purity_status[c2$signature == "SIG"], "Adds value beyond estimated purity")
  expect_match(c2$beyond_purity_detail[c2$signature == "SIG"], "residual confounding")
  both <- list(SIG = test_beyond_purity(fx$ds, fx$sigs$SIG, n_repeats = 2L))
  c3 <- build_report_model(res, beyond_purity = both)$tier1$signature_cards
  expect_identical(c3$beyond_purity_status[c3$signature == "SIG"], "Mixed across cohorts")
})

test_that("insufficient ESTIMATE coverage raises the coverage alert", {
  data("datasets_ici", package = "SigBenchR", envir = environment())
  sig <- get_builtin_signatures()["IFNG6"]
  res <- suppressMessages(run_benchmark(
    sig, datasets_ici["riaz_2017"], methods = "zscore", compute_pr = FALSE
  ))
  m <- build_report_model(res, beyond_purity = list(
    IFNG6 = test_beyond_purity(datasets_ici["riaz_2017"], sig[[1]])
  ))
  expect_true("BP-LOW-PURITY-COVERAGE" %in% m$tier1$alerts$rule_id)
  expect_identical(m$tier1$signature_cards$beyond_purity_status, "Beyond purity unevaluable")
})

test_that("bundle contains the beyond-purity tables and figure", {
  res <- run_benchmark(fx$sigs, fx$ds, methods = "zscore", compute_pr = FALSE, compute_purity = TRUE)
  bp <- lapply(fx$sigs, function(s) test_beyond_purity(fx$ds, s, n_repeats = 2L))
  out <- withr::local_tempdir()
  suppressWarnings(export_publication_bundle(
    res, out, method = "zscore", zip = FALSE, beyond_purity = bp
  ))
  files <- list.files(out)
  expect_true(all(c(
    "table_beyond_purity_per_cohort.csv", "table_beyond_purity_summary.csv",
    "fig_beyond_purity.png", "fig_beyond_purity.pdf"
  ) %in% files))
  pc <- utils::read.csv(file.path(out, "table_beyond_purity_per_cohort.csv"))
  expect_true(all(c(
    "signature", "delta_auc_purity", "purity_auc", "purity_confounding_status"
  ) %in% names(pc)))
  coh <- utils::read.csv(file.path(out, "table_cohort_metrics.csv"))
  expect_true(all(c("purity_auc", "purity_cor", "purity_status") %in% names(coh)))
})

test_that("generated R code reproduces the purity steps", {
  code <- generate_r_code(
    signature_name = "IFNG6", dataset_names = "riaz_2017", methods = "zscore"
  )
  expect_match(code, "compute_purity = TRUE", fixed = TRUE)
  expect_match(code, "test_beyond_purity(", fixed = TRUE)
  expect_no_error(parse(text = code))
})

test_that("Shiny reports beyond-purity results or why they are unavailable", {
  skip_if_not_installed("shiny")
  withr::local_envvar(c(SIGBENCHR_CACHE_DIR = withr::local_tempdir()))
  app_path <- system.file("shiny", "app.R", package = "SigBenchR")
  env <- new.env(parent = globalenv())
  source(app_path, local = env)
  ui_html <- as.character(env$ui)
  expect_match(ui_html, "beyond_purity_summary", fixed = TRUE)

  suppressWarnings(shiny::testServer(env$server, {
    session$setInputs(
      sig_choice = "IFNG6", custom_genes = "", datasets = "gide_2019",
      methods = "zscore", direction = "<", sd_handling = "exclude",
      coverage_threshold = 0.70, sensitivity_threshold = 0.10,
      compute_pr = FALSE, compute_null = FALSE, n_boot = 0L, n_perm = 10L,
      match_expression = FALSE, seed = 42L, heatmap_method = "zscore",
      forest_sig = "IFNG6", beyond_inf_sig = "IFNG6", beyond_inf_axis = "CD8_T_Cell"
    )
    session$setInputs(run = 1L)
    expect_identical(results()$res$purity_status, "invalid")
    html <- paste(as.character(output$beyond_purity_summary$html), collapse = " ")
    expect_match(html, "No cohort allowed a beyond-purity test", fixed = TRUE)
    expect_match(html, "gide_2019: purity_unavailable", fixed = TRUE)
  }))
})
