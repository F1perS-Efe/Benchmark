# UI / report redesign: presentation helpers must read results, never change them.

.ui_app_env <- function() {
  app_path <- system.file("shiny", "app.R", package = "SigBenchR")
  if (!nzchar(app_path)) {
    app_path <- file.path("inst", "shiny", "app.R")
  }
  testthat::skip_if_not(file.exists(app_path), "Shiny app source not available")
  env <- new.env(parent = globalenv())
  source(app_path, local = env)
  env
}

.ui_fake_model <- function(conc = character(0),
                           purity = "Beyond purity unevaluable",
                           inf = "No clear added value",
                           verdict = "Weak",
                           negctrl = "No NegCtrl in run",
                           tt = NULL) {
  n <- max(length(conc), 1L)
  res <- data.frame(
    dataset = paste0("cohort_", seq_len(n)), signature = "S", method = "zscore",
    n = 40L, skipped = FALSE, auc = 0.6,
    stringsAsFactors = FALSE
  )
  if (length(conc) > 0L) {
    res$null_concordance <- conc
    res$rho_bar_obs <- 0.7
    res$rho_bar_null_mean <- 0.05
  }
  cards <- data.frame(
    signature = "S", method = "zscore", k = 3L, auc_re = 0.61,
    auc_re_ci_low = 0.5, auc_re_ci_high = 0.7, priority_tier = verdict,
    verdict_label = verdict, negctrl_status = negctrl,
    posctrl_status = "No PosCtrl in run", beyond_inf_status = inf,
    beyond_purity_status = purity, stringsAsFactors = FALSE
  )
  list(
    tier1 = list(active_method = "zscore", signature_cards = cards, best_signature = cards),
    tier2 = list(threshold_transfer = tt),
    tier3 = list(cohort_metrics = res, gene_background = NULL)
  )
}

.ui_fake_tt <- function(n_informative, n_collapsed_raw, n_flagged = 0L) {
  list(summary = data.frame(
    scope = "overall", signature = "(all non-control)", n_pairs = 12L,
    n_informative = n_informative, median_test_auc = 0.67,
    n_collapsed_raw = n_collapsed_raw, n_collapsed_z = 0L,
    n_flagged = n_flagged, stringsAsFactors = FALSE
  ))
}

test_that("status_tone is green only for explicit pass labels", {
  never_green <- c(
    "Consistent with purity confounding", "Inconclusive after purity adjustment",
    "Null not run", "Null unavailable", "Beyond purity unevaluable",
    "Beyond infiltration unevaluable", "SD sensitivity not computed",
    "No NegCtrl in run", "No PosCtrl in run", "Mixed across cohorts",
    "Failed null control", "Similar to negative controls",
    "Circularity with reference axis", "No clear added value",
    "No unadjusted signal", "some label added later", "", NA
  )
  expect_false(any(status_tone(never_green) == "good"))
  expect_identical(status_tone("Consistent with purity confounding"), "bad")
  expect_identical(status_tone("Failed null control"), "bad")
  expect_identical(status_tone("Inconclusive after purity adjustment"), "warn")
  expect_identical(status_tone("Null not run"), "neutral")
  expect_identical(
    status_tone(c(
      "Passed null control", "Above negative controls",
      "Adds value beyond infiltration", "Adds value beyond estimated purity",
      "Stable across SD policies"
    )),
    rep("good", 5L)
  )
})

test_that("every status label in the rules file has a deliberate tone", {
  rules_path <- system.file("extdata", "interpretation_rules.yml", package = "SigBenchR")
  skip_if_not(nzchar(rules_path), "rules file not available")
  txt <- readLines(rules_path, warn = FALSE)
  lab_lines <- grep("^\\s+[a-z_]+_label:\\s*\"", txt, value = TRUE)
  key <- sub("^\\s+([a-z_]+)_label:.*$", "\\1", lab_lines)
  lab <- sub("^[^\"]*\"([^\"]*)\".*$", "\\1", lab_lines)
  expect_gt(length(lab), 15L)
  tone <- status_tone(lab)
  # Only pass / above labels and the "Strong" verdict may be green.
  expect_true(all(key[tone == "good"] %in% c("pass", "above", "verdict")))
  expect_identical(unique(lab[tone == "good" & key == "verdict"]), "Strong")
  expect_true(all(tone[key %in% c(
    "fail", "confounded", "missing", "not_run", "unavailable", "unevaluable",
    "inconclusive", "mixed", "no_signal", "circularity", "below", "exploratory"
  )] != "good"))
})

test_that("question summary reports the counts it is given (known ground truth)", {
  # Label permutation disagrees in 2 of 5 tests: amber, counts verbatim
  m <- .ui_fake_model(conc = c(
    "both_significant", "competitive_only", "competitive_only",
    "neither_significant", "both_significant"
  ))
  q <- build_question_summary(m)
  expect_identical(q$id, c("cohorts", "signal", "null", "confounding", "cutoff"))
  expect_identical(q$tone[q$id == "null"], "warn")
  expect_match(q$badge[q$id == "null"], "2 of 5 not confirmed", fixed = TRUE)
  expect_match(q$answer[q$id == "null"], "2 pass both nulls, 2 beat random gene sets only", fixed = TRUE)
  expect_match(q$answer[q$id == "null"], "0.70 inside the signatures and 0.05 in the random sets", fixed = TRUE)

  # Green needs every test to pass both nulls; a partial count stays neutral
  q_all <- build_question_summary(.ui_fake_model(conc = rep("both_significant", 4L)))
  expect_identical(q_all$tone[q_all$id == "null"], "good")
  q_part <- build_question_summary(.ui_fake_model(conc = c("both_significant", "neither_significant")))
  expect_identical(q_part$tone[q_part$id == "null"], "neutral")
  expect_match(q_part$badge[q_part$id == "null"], "1 of 2 tests pass both nulls", fixed = TRUE)

  # Null not run: neutral "Not run", never a pass
  q_none <- build_question_summary(.ui_fake_model())
  expect_identical(q_none$badge[q_none$id == "null"], "Not run")
  expect_identical(q_none$tone[q_none$id == "null"], "neutral")
})

test_that("question summary flags purity confounding and cutoff collapse", {
  q <- build_question_summary(.ui_fake_model(
    purity = "Consistent with purity confounding",
    inf = "Adds value beyond infiltration",
    tt = .ui_fake_tt(n_informative = 6L, n_collapsed_raw = 3L)
  ))
  expect_identical(q$tone[q$id == "confounding"], "bad")
  expect_identical(q$badge[q$id == "confounding"], "Consistent with purity confounding")
  expect_identical(q$tone[q$id == "cutoff"], "bad")
  expect_match(q$badge[q$id == "cutoff"], "3 of 6", fixed = TRUE)
  expect_match(q$answer[q$id == "cutoff"], "6 of 12 cohort pairs are informative (median test AUC 0.67)", fixed = TRUE)

  q_ok <- build_question_summary(.ui_fake_model(
    purity = "Adds value beyond estimated purity",
    tt = .ui_fake_tt(n_informative = 6L, n_collapsed_raw = 0L)
  ))
  expect_identical(q_ok$badge[q_ok$id == "confounding"], "Independent of estimated purity")
  expect_identical(q_ok$tone[q_ok$id == "cutoff"], "good")

  # Nothing informative or evaluable is never shown as a pass
  q_un <- build_question_summary(.ui_fake_model(
    purity = "Beyond purity unevaluable", inf = "Beyond infiltration unevaluable",
    tt = .ui_fake_tt(n_informative = 0L, n_collapsed_raw = 0L)
  ))
  expect_identical(q_un$tone[q_un$id == "confounding"], "neutral")
  expect_identical(q_un$tone[q_un$id == "cutoff"], "neutral")
  expect_identical(q_un$badge[q_un$id == "cutoff"], "Not informative")

  # A strong verdict that does not beat negative controls is not "supported"
  q_neg <- build_question_summary(.ui_fake_model(
    verdict = "Strong", negctrl = "Similar to negative controls"
  ))
  expect_identical(q_neg$tone[q_neg$id == "signal"], "bad")
  q_pos <- build_question_summary(.ui_fake_model(
    verdict = "Strong", negctrl = "Above negative controls"
  ))
  expect_identical(q_pos$tone[q_pos$id == "signal"], "good")
})

test_that("question summary leaves results and the RNG stream untouched", {
  skip_if_not_installed("pROC")
  data(datasets_demo, package = "SigBenchR")
  data(signatures_demo, package = "SigBenchR")
  res <- run_benchmark(
    signatures = signatures_demo["Cytokine-5"], datasets = datasets_demo,
    methods = c("mean", "zscore"), compute_pr = FALSE, compute_null = TRUE,
    n_perm = 20L, seed = 42L
  )
  model <- suppressWarnings(build_report_model(res, params_list = list(heatmap_method = "mean")))
  res_before <- res
  model_before <- model
  set.seed(1L)
  seed_before <- .Random.seed
  q <- build_question_summary(model)
  invisible(status_tone(q$badge))
  expect_identical(.Random.seed, seed_before)
  expect_identical(res, res_before)
  expect_identical(model, model_before)
  expect_identical(nrow(q), 5L)
  expect_true(all(q$tone %in% c("good", "warn", "bad", "neutral")))
  expect_true(all(nzchar(q$answer)))
})

test_that("signature picker groups all built-in signatures exactly once", {
  skip_if_not_installed("shiny")
  withr::local_envvar(c(SIGBENCHR_CACHE_DIR = withr::local_tempdir()))
  env <- .ui_app_env()
  all_ids <- names(get_builtin_signatures(include_controls = TRUE, catalog = "extended"))
  tbl <- env$.sb_signature_table()
  expect_setequal(tbl$id, all_ids)
  expect_false(anyDuplicated(tbl$id) > 0L)
  expect_true(all(tbl$group %in% env$.sb_signature_order))
  expect_setequal(unique(tbl$group), env$.sb_signature_order)

  sigs <- get_builtin_signatures(include_controls = TRUE, catalog = "extended")
  for (nm in all_ids) {
    g <- tbl$group[tbl$id == nm]
    catg <- sigs[[nm]]$category
    if (identical(catg, "negative_control")) expect_identical(g, "Negative Controls")
    if (identical(catg, "positive_control")) expect_identical(g, "Positive Controls")
    if (!grepl("control", catg) && identical(sigs[[nm]]$direction, "negative")) {
      expect_identical(g, "Resistance / Negative Predictors")
    }
  }

  pre <- env$.sb_signature_presets()
  expect_setequal(pre$core, names(get_builtin_signatures(include_controls = FALSE, catalog = "core")))
  expect_length(pre$core, 9L)
  expect_setequal(pre$full, all_ids)
  expect_length(pre$full, 29L)
  expect_setequal(pre$controls, all_ids[grepl("^(NegCtrl|PosCtrl)_", all_ids)])

  # Same input id, same values, same defaults as before the redesign
  expect_identical(
    env$.sb_default_signatures,
    c("Cytokine-5", "IFNG6", "T_Cell_Inflamed_GEP", "Cytolytic_Activity", "Myeloid_Suppression")
  )
  html <- as.character(env$.sb_signature_picker(env$.sb_default_signatures))
  expect_match(html, "id=\"sig_choice\"", fixed = TRUE)
  expect_match(html, "shiny-input-checkboxgroup", fixed = TRUE)
  for (nm in all_ids) {
    expect_match(html, sprintf("name=\"sig_choice\" value=\"%s\"", nm), fixed = TRUE)
  }
  expect_identical(lengths(regmatches(html, gregexpr("checked=\"checked\"", html, fixed = TRUE))), 5L)
  ui_html <- as.character(env$ui)
  expect_match(ui_html, "Run Benchmark", fixed = TRUE)
  expect_match(ui_html, "input.run &gt; 0", fixed = TRUE)
})

test_that("cohort picker follows the registry and never offers an unavailable cohort", {
  skip_if_not_installed("shiny")
  withr::local_envvar(c(SIGBENCHR_CACHE_DIR = withr::local_tempdir()))
  env <- .ui_app_env()
  data(datasets_ici, package = "SigBenchR")
  reg <- list_cohort_registry()
  tbl <- env$.sb_cohort_table(datasets_ici)
  expect_setequal(tbl$id, reg$cohort_id)
  expect_identical(
    tbl$group[match(reg$cohort_id, tbl$id)],
    env$.sb_cancer_label(reg$cancer_type)
  )
  expect_identical(tbl$group[tbl$id == "imvigor210_2018"], "Urothelial / Bladder")
  expect_identical(tbl$group[tbl$id == "braun_2020"], "Renal / ccRCC")
  expect_true(all(tbl$group[tbl$id %in% env$.melanoma_cohort_ids] == "Melanoma"))
  expect_setequal(tbl$id[tbl$available], names(datasets_ici))
  expect_false(any(tbl$full[tbl$available]))
  expect_identical(env$.sb_treatment_label(c("anti-PD1", "anti-CTLA4", "anti-PD-L1")),
                   c("anti-PD-1", "anti-CTLA-4", "anti-PD-L1"))

  # One-click selections only ever return cohorts in the active pool
  expect_setequal(env$.sb_cohort_filter_ids(tbl, "all"), names(datasets_ici))
  expect_setequal(env$.sb_cohort_filter_ids(tbl, "melanoma"), names(datasets_ici))
  expect_length(env$.sb_cohort_filter_ids(tbl, "urothelial"), 0L)
  expect_length(env$.sb_cohort_filter_ids(tbl, "renal"), 0L)
  expect_setequal(
    env$.sb_cohort_filter_ids(tbl, "pan_ici"),
    intersect(names(datasets_ici), reg$cohort_id[reg$treatment %in% c("anti-PD1", "anti-PD-L1")])
  )

  html <- as.character(env$.sb_cohort_picker(tbl, env$.bundled_melanoma_ids))
  for (id in names(datasets_ici)) {
    expect_match(html, sprintf("name=\"datasets\" value=\"%s\"", id), fixed = TRUE)
  }
  for (id in setdiff(reg$cohort_id, names(datasets_ici))) {
    expect_false(grepl(sprintf("value=\"%s\"", id), html, fixed = TRUE))
  }
  expect_match(html, "Demo 2.8k genes", fixed = TRUE)
  expect_match(html, "Not downloaded", fixed = TRUE)
})

test_that("server draws the cohort picker with the pre-redesign default selection", {
  skip_if_not_installed("shiny")
  withr::local_envvar(c(SIGBENCHR_CACHE_DIR = withr::local_tempdir()))
  env <- .ui_app_env()
  suppressWarnings(shiny::testServer(env$server, {
    html <- paste(as.character(output$cohort_picker$html), collapse = " ")
    for (id in env$.bundled_melanoma_ids) {
      expect_match(
        html,
        sprintf("name=\"datasets\" value=\"%s\" checked=\"checked\"", id),
        fixed = TRUE
      )
    }
    expect_false(grepl("value=\"imvigor210_2018\"", html, fixed = TRUE))
  }))
})

test_that("HTML report opens with the five answered questions", {
  skip_if_not_installed("rmarkdown")
  skip_if_not_installed("knitr")
  skip_if_not_installed("pROC")
  skip_if_not(rmarkdown::pandoc_available(), "pandoc not available")
  data(datasets_demo, package = "SigBenchR")
  data(signatures_demo, package = "SigBenchR")
  res <- run_benchmark(
    signatures = signatures_demo["Cytokine-5"], datasets = datasets_demo,
    methods = c("mean", "zscore"), compute_pr = FALSE, compute_null = FALSE, seed = 42L
  )
  sm <- suppressWarnings(summarize_auc(res, method = "mean"))
  out <- file.path(withr::local_tempdir(), "ui_redesign_report.html")
  suppressWarnings(export_report(
    results = res, summary_tbl = sm,
    sensitivity_tbl = check_sensitivity(res, threshold = 0.10),
    params_list = list(methods = c("mean", "zscore"), heatmap_method = "mean", seed = 42L),
    output_file = out
  ))
  # pandoc wraps long lines, so compare on single-spaced text
  html <- gsub("\\s+", " ", paste(readLines(out, warn = FALSE), collapse = " "))
  expect_match(html, "Tier 1: Executive Summary", fixed = TRUE)
  expect_match(html, "Why This Analysis, and What It Found", fixed = TRUE)
  model <- suppressWarnings(build_report_model(
    res, summary_tbl = sm, params_list = list(heatmap_method = "mean")
  ))
  for (qn in build_question_summary(model)$question) {
    expect_match(html, qn, fixed = TRUE)
  }
  # Null was not run: the report must say so rather than show a pass
  expect_match(html, "sb-tone-neutral[\"']>Not run")
  expect_match(html, "clinical decision support", fixed = TRUE)
  expect_true(
    regexpr("Why This Analysis", html, fixed = TRUE) <
      regexpr("Signature Verdict Cards", html, fixed = TRUE)
  )
})
