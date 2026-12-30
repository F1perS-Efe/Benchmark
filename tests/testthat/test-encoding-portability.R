# Encoding portability: shipped files must be pure ASCII and must parse
# identically under a non-UTF-8 locale (C/POSIX containers, cron, CI runners).
#
# Regression guard for three distinct failure modes caused by non-ASCII bytes
# in files read by yaml::read_yaml() under LC_CTYPE=C:
#   1. hard scanner error  (non-ASCII inside a double-quoted scalar)
#   2. silent empty parse  (non-ASCII in a leading comment line)
#   3. silent truncation   (non-ASCII in a plain multi-line scalar)
# Modes 2 and 3 raise no condition, so only content assertions catch them.

.enc_pkg_root <- function() {
  for (cand in c(".", "..", "../..")) {
    if (dir.exists(file.path(cand, "R")) &&
        dir.exists(file.path(cand, "inst")) &&
        file.exists(file.path(cand, "NAMESPACE"))) {
      return(normalizePath(cand, mustWork = TRUE))
    }
  }
  NULL
}

.enc_shipped_files <- function(root) {
  if (is.null(root) || !nzchar(root)) {
    return(character(0))
  }
  dirs <- file.path(root, c("R", "inst", "man"))
  files <- unlist(lapply(dirs[dir.exists(dirs)], list.files,
                         recursive = TRUE, full.names = TRUE),
                  use.names = FALSE)
  if (is.null(files)) {
    files <- character(0)
  }
  nm <- file.path(root, "NAMESPACE")
  if (file.exists(nm)) {
    files <- c(files, nm)
  }
  if (length(files) == 0L) {
    return(character(0))
  }
  files[file.info(files)$isdir %in% FALSE]
}

test_that("shipped R/, inst/, man/ and NAMESPACE contain no non-ASCII bytes", {
  root <- .enc_pkg_root()
  files <- .enc_shipped_files(root)
  if (is.null(root) || is.null(files) || length(files) == 0L) {
    testthat::skip("Source tree not available")
  }

  offenders <- character(0)
  for (f in files) {
    raw <- readBin(f, "raw", file.size(f))
    if (any(raw > as.raw(127))) offenders <- c(offenders, f)
  }
  # DESCRIPTION is intentionally exempt: it declares Encoding: UTF-8 and
  # carries the author's name. It is not parsed by yaml::read_yaml().
  expect_identical(
    offenders, character(0),
    info = paste0("Non-ASCII bytes break YAML parsing under LC_CTYPE=C. ",
                  "Replace with ASCII (-- for dashes, -> for arrows) or \\u escapes. ",
                  "Offending files: ", paste(basename(offenders), collapse = ", "))
  )
})

test_that("shipped YAML parses with full content under the C locale", {
  root <- .enc_pkg_root()
  if (is.null(root)) {
    testthat::skip("Source tree not available")
  }
  rules_p <- file.path(root, "inst", "extdata", "interpretation_rules.yml")
  reg_p   <- file.path(root, "inst", "extdata", "cohort_registry.yml")
  tmpl_p  <- file.path(root, "inst", "extdata", "cohort_registry_template_nsclc.yml")
  skip_if_not(all(file.exists(c(rules_p, reg_p, tmpl_p))), "extdata not found")

  withr::with_locale(c(LC_CTYPE = "C"), {
    # mode 1: must not error
    rules <- expect_no_error(yaml::read_yaml(rules_p))
    expect_true(is.list(rules))
    expect_true(length(names(rules)) > 0L)

    # mode 2: must not parse to an empty document
    tmpl <- yaml::read_yaml(tmpl_p)
    expect_true(is.list(tmpl$cohorts))
    expect_true("example_nsclc_pd1" %in% names(tmpl$cohorts))

    # mode 3: must not silently truncate a scalar
    reg <- yaml::read_yaml(reg_p)
    expect_length(reg$cohorts, 7L)
    note <- reg$cohorts$liu_2019$note
    expect_true(is.character(note) && nzchar(note))
    expect_match(note, "does not prove zero biological overlap", fixed = TRUE)
  })
})

test_that("interpretation rules load through the package API under the C locale", {
  withr::with_locale(c(LC_CTYPE = "C"), {
    rules <- expect_no_error(load_interpretation_rules())
    expect_true(is.list(rules))
  })
})
