# Stress tests are optional in the app. Starting one later must give exactly
# what a single run with the test selected gives.

.st_env <- function() {
  app_path <- system.file("shiny", "app.R", package = "SigBenchR")
  testthat::skip_if_not(nzchar(app_path), "Shiny app source not available")
  env <- new.env(parent = globalenv())
  source(app_path, local = env)
  env
}

# Two cohorts with the ESTIMATE genes, so purity is really computed
.st_cohorts <- function() {
  lists <- .estimate_gene_lists()
  sig <- unlist(lapply(get_builtin_signatures()[c("IFNG6", "Cytokine-5")], `[[`, "genes"))
  genes <- unique(c(sig, get_reference_axis_genes_for_test(), lists$stromal, lists$immune, lists$common[1:200]))
  one <- function(seed, n) {
    withr::with_seed(seed, {
      y <- rep(1:0, length.out = n)
      mat <- matrix(
        stats::rnorm(length(genes) * n, mean = rep(stats::runif(length(genes), 3, 11), n)),
        length(genes), dimnames = list(genes, paste0("S", seq_len(n)))
      )
      hit <- unique(sig)
      mat[hit, ] <- mat[hit, ] + rep(stats::rnorm(n, sd = 0.7) + 0.9 * y, each = length(hit))
      list(
        expr = mat,
        sample_meta = data.frame(sample_id = colnames(mat), response_label = ifelse(y == 1, "CR", "PD")),
        info = list(scale = "log2", normalization = "TPM")
      )
    })
  }
  list(coh_a = one(1L, 40L), coh_b = one(2L, 36L))
}
get_reference_axis_genes_for_test <- function() c("CD8A", "CD8B", "CD3D", "CD3E", "GZMB", "PRF1")

# What the browser sends for untouched controls, read from the UI itself
.st_defaults <- function(env, ...) {
  ui <- gsub("\\s+", " ", as.character(env$ui))
  checked <- function(id) {
    tag <- regmatches(ui, regexpr(sprintf("<input id=\"%s\"[^>]*>", id), ui))
    expect_length(tag, 1L)
    grepl("checked", tag, fixed = TRUE)
  }
  ids <- c(
    "compute_null", "stress_purity", "stress_transfer", "compute_pr",
    "compute_pr_ci", "compute_sd_sensitivity", "match_expression"
  )
  utils::modifyList(c(
    stats::setNames(lapply(ids, checked), ids),
    list(
      run = 0L, run_publication = 0L, run_deep = 0L, precision = "publication",
      sig_choice = c("IFNG6", "Cytokine-5"), custom_genes = "",
      datasets = c("coh_a", "coh_b"), methods = c("zscore", "mean"),
      direction = "<", sd_handling = "exclude", coverage_threshold = 0.70,
      sensitivity_threshold = 0.10, n_boot = 20L, n_perm = 40L, seed = 42L,
      heatmap_method = "zscore", forest_sig = "IFNG6", beyond_inf_sig = "IFNG6",
      beyond_inf_axis = "CD8_T_Cell"
    )
  ), list(...))
}

.st_session <- function(env, code) {
  withr::local_envvar(c(SIGBENCHR_CACHE_DIR = withr::local_tempdir()))
  suppressWarnings(shiny::testServer(env$server, {{ code }}))
}

test_that("a default run computes the core only and says what was not run", {
  skip_if_not_installed("shiny")
  env <- .st_env()
  defaults <- .st_defaults(env)
  expect_identical(
    unlist(defaults[c("compute_null", "stress_purity", "stress_transfer", "compute_pr", "compute_pr_ci")]),
    c(compute_null = FALSE, stress_purity = FALSE, stress_transfer = FALSE, compute_pr = TRUE, compute_pr_ci = FALSE)
  )
  .st_session(env, {
    user_datasets(.st_cohorts())
    do.call(session$setInputs, defaults)
    session$setInputs(run = 1L)
    res <- results()$res
    expect_true(all(is.finite(res$auc)) && all(is.finite(res$pr_auc)))
    expect_true(all(is.na(res$pr_ci_low)) && all(is.na(res$ci_unreliable)))
    expect_true(all(is.na(res$null_p)) && all(is.na(res$purity_status)))
    expect_null(cohort_cache$misses[["purity"]])
    expect_identical(deep_log$computed, 0L)
    for (st in c("null_state", "purity_state", "transfer_state", "deep_state")) {
      expect_identical(output[[st]], "pending")
    }
    q <- question_tbl()
    open <- q[q$id %in% c("null", "confounding", "cutoff"), ]
    # Shared genes with the reference axis are known without running a test, so
    # the confounding question may show that warning, but never a pass
    expect_identical(open$badge[open$id != "confounding"], rep("Not run", 2L))
    expect_false(any(open$tone == "good"))
    cards <- view_model()$tier1$signature_cards
    expect_true(all(cards$beyond_purity_status == "Not run yet"))
    expect_true(all(cards$beyond_inf_status %in% c("Not run yet", "Circularity with reference axis")))
    kpi <- paste(output$kpi_strip$html, collapse = " ")
    expect_match(kpi, "NULL-PENDING", fixed = TRUE)
    expect_match(kpi, "DEEP-PENDING", fixed = TRUE)
    expect_match(kpi, "no bootstrap CI", fixed = TRUE)
    axes <- paste(output$axes_verdict$html, collapse = " ")
    expect_match(axes, "Tumor purity was not estimated in this run", fixed = TRUE)
  })
})

test_that("tests started later equal one run with everything selected", {
  skip_if_not_installed("shiny")
  env <- .st_env()
  one_shot <- later <- NULL
  collect <- function(results, view_model, manifest) {
    m <- view_model()
    list(
      res = results()$res, hash = manifest()$reproducibility_hash,
      cards = m$tier1$signature_cards, transfer = m$tier2$threshold_transfer,
      purity = m$tier2$beyond_purity, infiltration = m$tier2$beyond_infiltration, axes = m$tier2$ref_axes
    )
  }
  .st_session(env, {
    user_datasets(.st_cohorts())
    do.call(session$setInputs, .st_defaults(env, compute_null = TRUE, stress_purity = TRUE, stress_transfer = TRUE))
    session$setInputs(run = 1L)
    expect_identical(output$deep_state, "ready")
    expect_identical(output$null_state, "ready")
    one_shot <<- collect(results, view_model, reproducibility_manifest)
  })
  .st_session(env, {
    user_datasets(.st_cohorts())
    do.call(session$setInputs, .st_defaults(env))
    session$setInputs(run = 1L)
    core_auc <- results()$res$auc

    session$setInputs(stress_run = "transfer")
    expect_identical(output$transfer_state, "ready")
    expect_identical(output$purity_state, "pending")
    expect_true(all(view_model()$tier1$signature_cards$beyond_purity_status == "Not run yet"))
    expect_true(is.data.frame(threshold_transfer_sel()$pairs))
    expect_null(cohort_cache$misses[["purity"]])

    session$setInputs(stress_run = "purity")
    session$setInputs(stress_run = "null")
    expect_identical(output$deep_state, "ready")
    expect_identical(output$null_state, "ready")
    expect_identical(results()$res$auc, core_auc)
    # The core benchmark was not started again and nothing is marked stale
    expect_identical(run_seen$count, 1L)
    expect_false(stale_inputs())
    expect_identical(c(deep_log$purity, deep_log$transfer), c(1L, 1L))
    later <<- collect(results, view_model, reproducibility_manifest)
  })
  expect_true(all(is.finite(one_shot$res$null_p_adj_bh)) && all(is.finite(one_shot$res$purity_auc)))
  expect_gt(nrow(one_shot$purity$per_cohort), 0L)
  for (nm in names(one_shot)) expect_identical(later[[nm]], one_shot[[nm]], info = nm)
})

test_that("Publication Mode equals the package run with all tests at full depth", {
  skip_if_not_installed("shiny")
  env <- .st_env()
  ds <- .st_cohorts()
  .st_session(env, {
    user_datasets(ds)
    # Fast preview was chosen before: Publication Mode must not keep B = 200
    do.call(session$setInputs, .st_defaults(env, n_boot = 200L, n_perm = 200L, precision = "fast"))
    session$setInputs(run_publication = 1L)
    p <- results()$params
    expect_identical(
      list(p$compute_null, p$n_perm, p$compute_pr, p$n_boot, p$compute_sd_sensitivity),
      list(TRUE, 1000L, TRUE, 200L, TRUE)
    )
    for (st in c("null_state", "purity_state", "transfer_state")) expect_identical(output[[st]], "ready")
    direct <- run_benchmark(
      results()$sigs, results()$datasets, methods = c("zscore", "mean"), coverage_threshold = 0.70,
      n_boot = 200L, compute_null = TRUE, n_perm = 1000L, seed = 42L, compute_purity = TRUE
    )
    expect_identical(results()$res, direct)
    # The next plain click is a core run again
    session$setInputs(run = 1L)
    expect_false(results()$params$compute_null && identical(results()$params$n_perm, 1000L))
    expect_identical(results()$params$n_boot, 0L)
  })
})

test_that("changing signatures reuses purity, replacing a cohort does not", {
  skip_if_not_installed("shiny")
  env <- .st_env()
  ds <- .st_cohorts()
  .st_session(env, {
    user_datasets(ds)
    do.call(session$setInputs, .st_defaults(env, stress_purity = TRUE, sig_choice = "IFNG6"))
    session$setInputs(run = 1L)
    n <- cohort_cache$misses[["purity"]]
    expect_identical(n, 2L)
    session$setInputs(sig_choice = "Cytokine-5")
    session$setInputs(run = 2L)
    expect_identical(unique(results()$res$signature), "Cytokine-5")
    expect_identical(cohort_cache$misses[["purity"]], n)
    before <- results()$res$purity_auc[results()$res$dataset == "coh_a"]
    ds$coh_a$sample_meta$response_label <- rev(ds$coh_a$sample_meta$response_label)
    ds$coh_a$expr[] <- ds$coh_a$expr[, ncol(ds$coh_a$expr):1] + 0.1 * ds$coh_a$expr
    user_datasets(ds)
    session$setInputs(run = 3L)
    expect_identical(cohort_cache$misses[["purity"]], n + 1L)
    expect_false(identical(results()$res$purity_auc[results()$res$dataset == "coh_a"], before))
  })
})
