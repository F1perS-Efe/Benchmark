capture_run <- function(datasets, signatures) {
  msgs <- character(0)
  wrns <- character(0)
  res <- withCallingHandlers(
    run_benchmark(signatures, datasets, methods = "mean", compute_pr = FALSE, seed = 42L),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      wrns <<- c(wrns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(res = res, messages = msgs, warnings = wrns)
}

subset_sigs <- function() get_builtin_signatures()[c("IFNG6", "Cytolytic_Activity")]

test_that("(i) bundled subset cohort emits exactly one message mentioning demo gene subset", {
  data(datasets_ici, package = "SigBenchR")
  ds <- datasets_ici["hugo_2016"]
  out <- capture_run(ds, subset_sigs())
  expect_length(out$messages, 1L)
  expect_true(grepl("demo gene subset", out$messages, fixed = TRUE))
  expect_true(grepl("fetch_all_cohorts", out$messages, fixed = TRUE))
  expect_true(grepl("hugo_2016", out$messages, fixed = TRUE))
  expect_false(any(grepl("demo gene subset", out$warnings, fixed = TRUE)))
})

test_that("(ii) cohort with info$is_subset FALSE emits no such message", {
  data(datasets_ici, package = "SigBenchR")
  ds <- datasets_ici["hugo_2016"]
  ds[[1]]$info$is_subset <- FALSE
  out <- capture_run(ds, subset_sigs())
  expect_false(any(grepl("demo gene subset", out$messages, fixed = TRUE)))
})

test_that("(iii) one message per run_benchmark() call, listing every subset cohort", {
  data(datasets_ici, package = "SigBenchR")
  ds <- datasets_ici[c("hugo_2016", "riaz_2017", "gide_2019")]
  out <- capture_run(ds, subset_sigs())
  expect_length(out$messages, 1L)
  expect_true(all(vapply(names(ds), function(id) grepl(id, out$messages, fixed = TRUE), logical(1))))
})

test_that("(iv) message is suppressible with suppressMessages()", {
  data(datasets_ici, package = "SigBenchR")
  ds <- datasets_ici["hugo_2016"]
  expect_no_message(
    suppressWarnings(suppressMessages(
      run_benchmark(subset_sigs(), ds, methods = "mean", compute_pr = FALSE, seed = 42L)
    ))
  )
})
