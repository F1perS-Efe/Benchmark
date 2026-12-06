# Faz 1: built-in ICI cohorts carry real OS(/PFS) in months with 0/1 events

source_helpers <- function() {
  helper <- file.path("data-raw", "survival_join_helpers.R")
  if (!file.exists(helper)) {
    helper <- file.path("..", "..", "data-raw", "survival_join_helpers.R")
  }
  skip_if_not(file.exists(helper), "survival_join_helpers.R not available")
  env <- new.env(parent = baseenv())
  sys.source(helper, envir = env)
  env
}

test_that("days_to_months and map_event_01 schemes are correct", {
  h <- source_helpers()
  expect_equal(h$days_to_months(30.4375), 1, tolerance = 1e-9)
  expect_true(is.na(h$days_to_months(NA)))
  expect_identical(h$map_event_01(c("Dead", "Alive", "Dead, melanoma"), "dead_alive"), c(1L, 0L, 1L))
  expect_identical(h$map_event_01(c("1:DECEASED", "0:LIVING"), "cbioportal_os"), c(1L, 0L))
  # Riaz SOR: 0 = event, 1 = censored
  expect_identical(h$map_event_01(c(0, 1, 0), "riaz_sor"), c(1L, 0L, 1L))
  expect_identical(h$map_event_01(c("Yes", "No"), "yes_no"), c(1L, 0L))
})

test_that("assert_survival_join catches order shift and bad events", {
  h <- source_helpers()
  meta <- data.frame(
    sample_id = c("A", "B"),
    os_time = c(1.2, 3.4),
    os_event = c(1L, 0L),
    stringsAsFactors = FALSE
  )
  expect_true(h$assert_survival_join(meta, c("A", "B"), "toy"))
  expect_error(h$assert_survival_join(meta, c("B", "A"), "toy"), "identical")
  meta$os_event[1] <- 2L
  expect_error(h$assert_survival_join(meta, c("A", "B"), "toy"), "0/1")
})

test_that("datasets_ici sample_meta has months OS (and PFS where available) with 1=event", {
  skip_if_not_installed("SigBenchR")
  data(datasets_ici, package = "SigBenchR")

  expect_identical(
    names(datasets_ici),
    c("van_allen_2015", "hugo_2016", "riaz_2017", "gide_2019")
  )

  cov <- list()
  for (nm in names(datasets_ici)) {
    ds <- datasets_ici[[nm]]
    expect_identical(colnames(ds$expr), ds$sample_meta$sample_id)
    expect_identical(ds$info$survival_time_unit, "months")
    expect_true(all(c("os_time", "os_event") %in% names(ds$sample_meta)))

    os_ok <- is.finite(ds$sample_meta$os_time) & !is.na(ds$sample_meta$os_event)
    expect_gt(sum(os_ok), 0L)
    expect_true(all(ds$sample_meta$os_time[os_ok] >= 0))
    expect_true(all(ds$sample_meta$os_event[os_ok] %in% c(0, 1)))

    # No silent day-scale leftovers for these small melanoma OS ranges
    # (Hugo/Riaz/Gide raw days would be >> 100 for typical follow-up)
    expect_true(median(ds$sample_meta$os_time[os_ok], na.rm = TRUE) < 100)

    if (nm %in% c("riaz_2017", "gide_2019")) {
      expect_true(all(c("pfs_time", "pfs_event") %in% names(ds$sample_meta)))
      pfs_ok <- is.finite(ds$sample_meta$pfs_time) & !is.na(ds$sample_meta$pfs_event)
      expect_gt(sum(pfs_ok), 0L)
      expect_true(all(ds$sample_meta$pfs_event[pfs_ok] %in% c(0, 1)))
    } else {
      expect_false("pfs_time" %in% names(ds$sample_meta))
    }

    cov[[nm]] <- data.frame(
      cohort = nm,
      n = nrow(ds$sample_meta),
      n_os = sum(os_ok),
      n_os_events = sum(os_ok & ds$sample_meta$os_event == 1),
      stringsAsFactors = FALSE
    )
  }

  # Riaz/Gide complete; Van Allen missing Pat20/Pat91 in cBioPortal clinical;
  # Hugo Pt8 has GEO soft OS days = NA (not imputed).
  expect_equal(cov$riaz_2017$n_os, cov$riaz_2017$n)
  expect_equal(cov$gide_2019$n_os, cov$gide_2019$n)
  expect_gte(cov$van_allen_2015$n_os, cov$van_allen_2015$n - 2L)
  expect_gte(cov$hugo_2016$n_os, cov$hugo_2016$n - 1L)
})

test_that("validate_dataset accepts packaged cohorts with survival columns", {
  data(datasets_ici, package = "SigBenchR")
  for (nm in names(datasets_ici)) {
    expect_silent(SigBenchR::validate_dataset(datasets_ici[[nm]], name = nm))
  }
})
