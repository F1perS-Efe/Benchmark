# Deep analyses run on request, once per input set, and exports are always complete.

.lazy_env <- function() {
  app_path <- system.file("shiny", "app.R", package = "SigBenchR")
  testthat::skip_if_not(nzchar(app_path), "Shiny app source not available")
  env <- new.env(parent = globalenv())
  source(app_path, local = env)
  env
}

.lazy_inputs <- function(...) {
  utils::modifyList(list(
    sig_choice = c("IFNG6", "Cytokine-5"), custom_genes = "",
    datasets = c("gide_2019", "riaz_2017"), methods = c("zscore", "mean"),
    direction = "<", sd_handling = "exclude", coverage_threshold = 0.70,
    sensitivity_threshold = 0.10, compute_pr = FALSE, compute_null = TRUE,
    compute_sd_sensitivity = FALSE, n_boot = 0L, n_perm = 20L,
    match_expression = FALSE, seed = 42L, heatmap_method = "zscore",
    forest_sig = "IFNG6", beyond_inf_sig = "IFNG6", beyond_inf_axis = "CD8_T_Cell"
  ), list(...))
}

.html <- function(x) gsub("\\s+", " ", paste(as.character(x$html), collapse = " "))

test_that("Run Benchmark does not start the deep analyses; the button runs them once", {
  skip_if_not_installed("shiny")
  withr::local_envvar(c(SIGBENCHR_CACHE_DIR = withr::local_tempdir()))
  env <- .lazy_env()
  suppressWarnings(shiny::testServer(env$server, {
    session$setInputs(run_deep = 0L)
    # The demo subset has no CD8 genes, so use an axis it can evaluate
    do.call(session$setInputs, .lazy_inputs(beyond_inf_axis = "IFN_Gamma"))
    session$setInputs(run = 1L)

    # Core results are there, deep analyses are not, and the page says so
    expect_identical(deep_log$computed, 0L)
    expect_identical(output$deep_state, "pending")
    expect_match(.html(output$kpi_strip), "Pooled REML AUC", fixed = TRUE)
    expect_match(.html(output$kpi_strip), "DEEP-PENDING", fixed = TRUE)
    cards <- view_model()$tier1$signature_cards
    expect_true(all(cards$beyond_purity_status == "Not run yet"))
    expect_true(all(cards$beyond_inf_status %in% c("Not run yet", "Circularity with reference axis")))
    expect_false(any(status_tone(cards$beyond_purity_status) == "good"))
    q <- question_tbl()
    expect_identical(q$badge[q$id == "cutoff"], "Not run")
    expect_match(q$answer[q$id == "cutoff"], "Not run yet", fixed = TRUE)
    expect_error(output$beyond_inf_plot, "Not run yet")
    invisible(output$methods_paragraph_text)
    expect_identical(deep_log$computed, 0L)
    core <- view_model()

    session$setInputs(run_deep = 1L)
    expect_identical(deep_log$computed, 1L)
    expect_identical(output$deep_state, "ready")
    full <- view_model()
    expect_true(is.data.frame(full$tier2$threshold_transfer$pairs))
    expect_gt(NROW(full$tier2$beyond_infiltration$per_cohort), 0L)

    # Deep results only fill their own card columns: tiers and verdicts are fixed
    same <- setdiff(names(cards), grep("^beyond_", names(cards), value = TRUE))
    expect_identical(core$tier1$signature_cards[same], full$tier1$signature_cards[same])
    expect_identical(
      .manifest_for(core)$reproducibility_hash,
      reproducibility_manifest()$reproducibility_hash
    )

    # Changing only the shown signature neither recomputes nor marks inputs stale
    session$setInputs(beyond_inf_sig = "Cytokine-5")
    expect_identical(beyond_inf_res(), deep_res()$beyond_inf[["Cytokine-5"]])
    expect_false(stale_inputs())

    # Same inputs with another null B: reused. Other cohorts: not reused.
    session$setInputs(n_perm = 30L, run = 2L)
    expect_identical(output$deep_state, "ready")
    expect_identical(deep_log$computed, 1L)
    session$setInputs(datasets = c("gide_2019", "hugo_2016"), run = 3L)
    expect_identical(output$deep_state, "pending")
    expect_identical(deep_log$computed, 1L)

    # An export completes the analysis instead of leaving it out
    man <- jsonlite::read_json(output$download_manifest, simplifyVector = TRUE)
    expect_identical(deep_log$computed, 2L)
    expect_true(isTRUE(man$diagnostics_summary$has_beyond_infiltration))
    session$flushReact()
    expect_identical(output$deep_state, "ready")
  }))
})

test_that("a replaced upload with the same name does not reuse deep results", {
  skip_if_not_installed("shiny")
  withr::local_envvar(c(SIGBENCHR_CACHE_DIR = withr::local_tempdir()))
  env <- .lazy_env()
  data(datasets_ici, package = "SigBenchR")
  suppressWarnings(shiny::testServer(env$server, {
    user_datasets(list(mine = datasets_ici$gide_2019))
    session$setInputs(run_deep = 0L)
    do.call(session$setInputs, .lazy_inputs(datasets = "mine", compute_null = FALSE))
    session$setInputs(run = 1L)
    session$setInputs(run_deep = 1L)
    expect_identical(output$deep_state, "ready")
    user_datasets(list(mine = datasets_ici$riaz_2017))
    session$setInputs(run = 2L)
    expect_identical(output$deep_state, "pending")
  }))
})

test_that("fast preview changes only n_perm and is labelled", {
  skip_if_not_installed("shiny")
  withr::local_envvar(c(SIGBENCHR_CACHE_DIR = withr::local_tempdir()))
  env <- .lazy_env()
  expect_identical(env$.sb_n_perm_presets, c(publication = 1000L, fast = 200L))
  ui <- gsub("\\s+", " ", as.character(env$ui))
  expect_match(ui, "value=\"publication\" checked=\"checked\"", fixed = TRUE)
  expect_match(ui, "id=\"n_perm\"[^>]*value=\"1000\"")
  suppressWarnings(shiny::testServer(env$server, {
    expect_true(.is_preview(list(params = list(compute_null = TRUE, n_perm = 200L))))
    expect_false(.is_preview(list(params = list(compute_null = TRUE, n_perm = 1000L))))
    expect_false(.is_preview(list(params = list(compute_null = FALSE, n_perm = 200L))))
    session$setInputs(run_deep = 0L)
    do.call(session$setInputs, .lazy_inputs(sig_choice = "IFNG6", datasets = "gide_2019", n_perm = 200L))
    session$setInputs(run = 1L)
    expect_identical(results()$params$n_perm, 200L)
    expect_match(.html(output$kpi_strip), "Preview: null B = 200", fixed = TRUE)
  }))
})

test_that("both tabs use focused pills and short, readable default tables", {
  skip_if_not_installed("shiny")
  withr::local_envvar(c(SIGBENCHR_CACHE_DIR = withr::local_tempdir()))
  env <- .lazy_env()
  ui <- as.character(env$ui)
  for (pill in c(
    "Across Cohorts &amp; Cancer Types", "Scoring Method Sensitivity",
    "Immune &amp; Purity Axes", "Beyond Infiltration", "Beyond Tumor Purity",
    "Cross-Cohort Threshold Transfer"
  )) {
    expect_match(ui, sprintf("data-value=\"%s\"", pill), fixed = TRUE)
  }
  # Input and output ids stay unique after the move
  ids <- regmatches(ui, gregexpr("(?<= id=\")[^\"]+", ui, perl = TRUE))[[1]]
  expect_identical(ids[duplicated(ids)], character(0))

  suppressWarnings(shiny::testServer(env$server, {
    session$setInputs(run_deep = 0L)
    do.call(session$setInputs, .lazy_inputs(compute_null = FALSE))
    session$setInputs(run = 1L)
    header <- function(tab) {
      h <- regmatches(tab, gregexpr("<th[^>]*>[^<]*</th>", tab))[[1]]
      trimws(gsub("<[^>]+>", "", h))
    }
    expect_identical(
      header(output$cohort_key_table),
      c("Cohort", "Cancer type", "Patients", "AUC", "95% CI", "Gene background")
    )
    expect_identical(
      header(output$method_key_table),
      c("Signature", "Cohort", "Lowest AUC", "Highest AUC", "Difference", "Stable?")
    )

    # Known values: the takeaway counts what the results table contains
    df <- results()$res
    df <- df[df$signature == "IFNG6" & df$method == "zscore", ]
    txt <- .html(output$cohort_takeaway)
    expect_match(txt, sprintf("in %d of %d cohorts (AUC", sum(df$auc > 0.5), nrow(df)), fixed = TRUE)
    expect_match(txt, "Only Melanoma was tested", fixed = TRUE)
    # Cohorts a signature was derived from are not independent evidence
    session$setInputs(forest_sig = "Cytokine-5")
    expect_match(.html(output$cohort_takeaway), "derived from 2 of these cohorts", fixed = TRUE)
    s <- sens()
    mt <- .html(output$method_takeaway)
    expect_match(mt, sprintf("in %d of %d signature-cohort results", sum(s$fragile), nrow(s)), fixed = TRUE)

    # Demo cohorts: an explanation, not a table of NA
    session$setInputs(run_deep = 1L)
    pv <- .html(output$beyond_purity_verdict)
    expect_match(pv, "Not evaluable with these cohorts", fixed = TRUE)
    expect_match(pv, "fetch_all_cohorts()", fixed = TRUE)
    expect_match(pv, "sb-tone-neutral", fixed = TRUE)
    expect_null(output$beyond_purity_body)
    sm <- threshold_transfer_sel()$summary
    tv <- .html(output$transfer_verdict)
    if (isTRUE(sm$n_informative > 0L)) {
      expect_match(tv, sprintf("in %d of %d informative", sm$n_collapsed_raw, sm$n_informative), fixed = TRUE)
    } else {
      expect_match(tv, "Not informative", fixed = TRUE)
    }

    # Missing axes are named in words, and a partial pass is never green
    ax <- .html(output$axes_verdict)
    expect_match(ax, "lack the genes to measure T-cell infiltration and tumor purity", fixed = TRUE)
    expect_identical(.partial_tone("Adds value beyond estimated purity", 1L, 5L), "warn")
    expect_identical(.partial_tone("Adds value beyond estimated purity", 5L, 5L), "good")
    expect_identical(.partial_tone("No clear added value", 0L, 5L), "neutral")

    # One method: stability is unknown, never a pass
    session$setInputs(methods = "zscore", run = 2L)
    one <- .html(output$method_takeaway)
    expect_match(one, "Not tested", fixed = TRUE)
    expect_false(grepl("sb-tone-good", one, fixed = TRUE))
  }))
})

test_that("a signature that predicts in the wrong direction is never shown as a pass", {
  skip_if_not_installed("shiny")
  withr::local_envvar(c(SIGBENCHR_CACHE_DIR = withr::local_tempdir()))
  env <- .lazy_env()
  ds <- withr::with_seed(3L, {
    genes <- get_builtin_signatures()[["IFNG6"]]$genes
    y <- rep(1:0, each = 25L)
    mat <- matrix(
      stats::rnorm(60L * 50L, 6), 60L,
      dimnames = list(c(genes, paste0("BG", seq_len(60L - length(genes)))), paste0("S", 1:50))
    )
    mat[genes, ] <- mat[genes, ] - 1.5 * rep(y, each = length(genes))
    list(
      expr = mat,
      sample_meta = data.frame(sample_id = colnames(mat), response_label = ifelse(y == 1, "CR", "PD")),
      info = list(scale = "log2", normalization = "TPM")
    )
  })
  suppressWarnings(shiny::testServer(env$server, {
    user_datasets(list(inverse = ds))
    session$setInputs(run_deep = 0L)
    do.call(session$setInputs, .lazy_inputs(sig_choice = "IFNG6", datasets = "inverse", compute_null = FALSE))
    session$setInputs(run = 1L)
    txt <- .html(output$cohort_takeaway)
    expect_match(txt, "Opposite direction in some cohorts", fixed = TRUE)
    expect_match(txt, "sb-tone-bad", fixed = TRUE)
  }))
})

test_that("question summary separates 'not run' from 'not evaluable'", {
  model <- function(status) {
    cards <- data.frame(
      signature = "S", verdict_label = "Weak",
      beyond_inf_status = status[1], beyond_purity_status = status[2]
    )
    list(tier1 = list(active_method = "zscore", signature_cards = cards))
  }
  badge <- function(...) {
    q <- build_question_summary(model(c(...)))
    q[q$id == "confounding", c("badge", "tone")]
  }
  expect_identical(unlist(badge("Not run yet", "Not run yet"), use.names = FALSE), c("Not run", "neutral"))
  expect_identical(
    badge("Beyond infiltration unevaluable", "Beyond purity unevaluable")$badge, "Not evaluable"
  )
  expect_identical(badge("Circularity with reference axis", "Not run yet")$tone, "bad")
})
