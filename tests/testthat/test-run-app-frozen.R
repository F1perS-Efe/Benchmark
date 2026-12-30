# A running app must keep the page that belongs to the loaded R code.

test_that("run_app launches a loaded app object, not a directory that is re-read", {
  skip_if_not_installed("shiny")
  got <- NULL
  testthat::local_mocked_bindings(
    runApp = function(appDir, ...) got <<- appDir, .package = "shiny"
  )
  run_app()
  expect_s3_class(got, "shiny.appobj")

  dir <- withr::local_tempdir()
  file <- file.path(dir, "app.R")
  writeLines("shiny::shinyApp(shiny::tags$p('first'), function(input, output) NULL)", file)
  app <- .load_app(dir)
  page <- function() {
    paste(rawToChar(as.raw(utf8ToInt(app$httpHandler(list(PATH_INFO = "/", REQUEST_METHOD = "GET"))$content))), collapse = "")
  }
  expect_match(page(), "first", fixed = TRUE)
  writeLines("stop('changed under a running app')", file)
  Sys.setFileTime(file, Sys.time() + 10)
  expect_match(page(), "first", fixed = TRUE)
})

test_that("every SigBenchR:: function used by the app is exported", {
  app_path <- system.file("shiny", "app.R", package = "SigBenchR")
  skip_if_not(nzchar(app_path), "Shiny app source not available")
  src <- paste(readLines(app_path, warn = FALSE), collapse = "\n")
  used <- unique(sub("SigBenchR::", "", regmatches(src, gregexpr("SigBenchR::[A-Za-z0-9_.]+", src))[[1]]))
  expect_identical(setdiff(used, getNamespaceExports("SigBenchR")), character(0))
})

test_that("a lost connection is explained on the page", {
  app_path <- system.file("shiny", "app.R", package = "SigBenchR")
  skip_if_not(nzchar(app_path), "Shiny app source not available")
  src <- paste(readLines(app_path, warn = FALSE), collapse = "\n")
  expect_match(src, "#shiny-disconnected-overlay::after", fixed = TRUE)
})
