# P1/P2 — plain-language run narrative + cohort/signature UI labels

test_that("format_cohort_choice_labels expose clinical context", {
  ch <- format_cohort_choice_labels()
  expect_true(length(ch) >= 7L)
  expect_true(all(c(
    "van_allen_2015", "hugo_2016", "riaz_2017", "gide_2019",
    "imvigor210_2018", "braun_2020", "liu_2019"
  ) %in% unname(ch)))
  lab <- names(ch)[match("van_allen_2015", unname(ch))]
  expect_true(grepl("anti-CTLA4", lab, fixed = TRUE))
  expect_true(grepl("clinical benefit", lab, fixed = TRUE))
  expect_true(grepl("n=42", lab, fixed = TRUE))
  imv <- names(ch)[match("imvigor210_2018", unname(ch))]
  expect_true(grepl("urothelial", imv, fixed = TRUE))
  braun <- names(ch)[match("braun_2020", unname(ch))]
  expect_true(grepl("rcc", braun, fixed = TRUE))
})

test_that("format_signature_choice_labels keep IDs as values", {
  ch <- format_signature_choice_labels(include_controls = TRUE)
  expect_true("IFNG6" %in% unname(ch))
  expect_true("NegCtrl_Housekeeping" %in% unname(ch))
  expect_true("T_Cell_Inflamed_GEP" %in% unname(ch))
  gep_lab <- names(ch)[match("T_Cell_Inflamed_GEP", unname(ch))]
  expect_true(grepl("weighted", gep_lab, fixed = TRUE))
  neg_lab <- names(ch)[match("NegCtrl_Housekeeping", unname(ch))]
  expect_true(grepl("negative control", neg_lab, fixed = TRUE))
})

test_that("format_signature_context_lines include GEP NanoString caveat", {
  lines <- format_signature_context_lines(c("T_Cell_Inflamed_GEP", "IFNG6"))
  expect_true(length(lines) >= 2L)
  blob <- paste(lines, collapse = " ")
  expect_true(grepl("NanoString", blob, fixed = TRUE))
  expect_true(grepl("IFNG6", blob, fixed = TRUE))
})

test_that("format_run_narrative and build_report_model expose calm English summary", {
  set.seed(1203)
  n <- 20
  genes <- c("IFNG", "CXCL9", "CXCL10", "STAT1", "IDO1", "HLA-DRA", paste0("BG", 1:20))
  mk_ds <- function(name, treatment, endpoint) {
    mat <- matrix(rnorm(length(genes) * n), nrow = length(genes), ncol = n)
    rownames(mat) <- genes
    colnames(mat) <- paste0(name, "_S", seq_len(n))
    y <- rep(c("CR", "PD"), each = n / 2)
    list(
      expr = mat,
      sample_meta = data.frame(
        sample_id = colnames(mat),
        response_label = y,
        stringsAsFactors = FALSE
      ),
      info = list(
        normalization = "TPM",
        scale = "log2",
        treatment = treatment,
        endpoint_type = endpoint
      )
    )
  }
  ds <- list(
    c_ctla = mk_ds("c_ctla", "anti-CTLA4", "clinical_benefit"),
    c_pd1 = mk_ds("c_pd1", "anti-PD1", "RECIST")
  )
  sigs <- list(
    IFNG6 = list(
      genes = c("IFNG", "CXCL9", "CXCL10", "STAT1", "IDO1", "HLA-DRA"),
      direction = "positive"
    )
  )
  res <- run_benchmark(
    signatures = sigs,
    datasets = ds,
    methods = c("zscore", "mean"),
    compute_pr = FALSE,
    compute_null = FALSE,
    seed = 42L
  )
  narr <- format_run_narrative(
    results = res,
    params_list = list(
      methods = c("zscore", "mean"),
      heatmap_method = "zscore",
      compute_null = FALSE,
      compute_pr = FALSE
    )
  )
  expect_true(length(narr$paragraphs) >= 1L)
  expect_true(grepl("IFNG6", narr$text, fixed = TRUE))
  expect_true(grepl("Null permutation was OFF", narr$text, fixed = TRUE))
  expect_true(grepl("anti-CTLA4", narr$text, fixed = TRUE) || grepl("anti-PD1", narr$text, fixed = TRUE))
  expect_true(grepl("mixed", narr$text, ignore.case = TRUE))

  model <- build_report_model(
    results = res,
    params_list = list(
      methods = c("zscore", "mean"),
      heatmap_method = "zscore",
      compute_null = FALSE,
      compute_pr = FALSE
    )
  )
  expect_true(is.list(model$tier1$run_narrative))
  expect_true(nzchar(model$tier1$run_narrative$text))
  expect_true(grepl("Verdict:", model$tier1$run_narrative$text, fixed = TRUE) ||
                grepl("priority band", model$tier1$run_narrative$text, ignore.case = TRUE) ||
                grepl("No independent signature", model$tier1$run_narrative$text, fixed = TRUE))
})

test_that("Shiny UI embeds narrative hooks and clinical context copy", {
  skip_if_not_installed("shiny")
  app_path <- file.path("inst", "shiny", "app.R")
  if (!file.exists(app_path)) {
    app_path <- system.file("shiny", "app.R", package = "SigBenchR")
  }
  skip_if_not(nzchar(app_path) && file.exists(app_path))
  ui_html <- paste(readLines(app_path, warn = FALSE), collapse = "\n")
  expect_true(grepl("sb-run-narrative", ui_html, fixed = TRUE))
  expect_true(grepl("Priority band", ui_html, fixed = TRUE))
  expect_true(grepl("format_cohort_choice_labels", ui_html, fixed = TRUE))
  expect_true(grepl("format_signature_choice_labels", ui_html, fixed = TRUE))
  expect_true(grepl("NanoString nCounter", ui_html, fixed = TRUE))
  expect_true(grepl("NegCtrl_", ui_html, fixed = TRUE))
  expect_true(grepl("sig_context_panel", ui_html, fixed = TRUE))
})
