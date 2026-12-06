# Offline full-transcriptome cache / fetch / load_cohort tests (no network)

.make_toy_cohort <- function(n_genes = 20L, n_samples = 8L, is_subset = FALSE) {
  set.seed(77)
  genes <- paste0("G", seq_len(n_genes))
  samples <- paste0("S", seq_len(n_samples))
  mat <- matrix(
    abs(rnorm(n_genes * n_samples)) + 0.1,
    nrow = n_genes,
    ncol = n_samples,
    dimnames = list(genes, samples)
  )
  meta <- data.frame(
    sample_id = samples,
    response_label = rep(c("CR", "PD"), length.out = n_samples),
    stringsAsFactors = FALSE
  )
  list(
    expr = mat,
    sample_meta = meta,
    info = list(
      normalization = "TPM",
      scale = "log2",
      is_subset = is_subset,
      n_genes = as.integer(n_genes),
      gene_universe = if (isTRUE(is_subset)) "builtin_demo_subset" else "HGNC_protein_coding",
      species = "human"
    )
  )
}

.write_test_registry <- function(path, cohort_id, url, md5, sha256, n_genes_subset = 2800L) {
  reg <- list(
    cohorts = list()
  )
  reg$cohorts[[cohort_id]] <- list(
    source_type = "builtin",
    species = "human",
    cancer_type = "melanoma",
    treatment = "anti-PD1",
    endpoint_type = "RECIST",
    normalization = "TPM",
    scale = "log2",
    n_samples = 8L,
    n_genes = as.integer(n_genes_subset),
    file_path = "",
    meta_path = "",
    md5 = "",
    tier = "builtin_subset",
    gene_universe = "builtin_demo_subset",
    annotation_version = "",
    is_subset = TRUE,
    url = "",
    doi = "",
    sha256 = "",
    full_transcriptome = list(
      tier = "full_transcriptome",
      n_genes = 20L,
      gene_universe = "HGNC_protein_coding",
      annotation_version = "",
      url = url,
      doi = "",
      md5 = md5,
      sha256 = sha256
    )
  )
  # Also include real builtin entries so load_registered_cohort can fall back
  builtin <- yaml::read_yaml(
    system.file("extdata", "cohort_registry.yml", package = "SigBenchR")
  )
  for (nm in names(builtin$cohorts)) {
    if (!identical(nm, cohort_id)) {
      reg$cohorts[[nm]] <- builtin$cohorts[[nm]]
    }
  }
  # Keep builtin hugo for fallback tests when cohort_id is a synthetic id
  if (!cohort_id %in% names(builtin$cohorts)) {
    # no-op: builtin already copied
  } else {
    # Override full_transcriptome on the real cohort id while keeping builtin source
    reg$cohorts[[cohort_id]]$source_type <- "builtin"
  }
  yaml::write_yaml(reg, path)
  invisible(path)
}

test_that("sigbenchr_cache_dir respects SIGBENCHR_CACHE_DIR", {
  withr::with_tempdir({
    cache <- file.path(getwd(), "mycache")
    withr::with_envvar(c(SIGBENCHR_CACHE_DIR = cache), {
      got <- sigbenchr_cache_dir()
      expect_true(dir.exists(got))
      expect_identical(normalizePath(got), normalizePath(cache))
    })
  })
})

test_that("fetch_cohort atomic download + checksum + reload from cache (file://)", {
  skip_if_not_installed("digest")
  withr::with_tempdir({
    src_dir <- file.path(getwd(), "src")
    cache_dir <- file.path(getwd(), "cache")
    dir.create(src_dir)
    dir.create(cache_dir)

    ds <- .make_toy_cohort(n_genes = 25L, is_subset = FALSE)
    src_rds <- file.path(src_dir, "toy_full.rds")
    saveRDS(ds, src_rds)
    md5 <- unname(tools::md5sum(src_rds))
    sha <- digest::digest(file = src_rds, algo = "sha256")
    url <- paste0("file://", normalizePath(src_rds, winslash = "/"))

    reg_path <- file.path(getwd(), "reg.yml")
    .write_test_registry(reg_path, "hugo_2016", url, md5, sha)

    withr::with_envvar(c(SIGBENCHR_CACHE_DIR = cache_dir), {
      path1 <- fetch_cohort("hugo_2016", registry_path = reg_path, quiet = TRUE)
      expect_true(file.exists(path1))
      expect_false(file.exists(paste0(path1, ".tmp")))
      st <- cohort_cache_status(registry_path = reg_path)
      expect_true(isTRUE(st$cached[st$cohort_id == "hugo_2016"]))

      # Second call should reuse cache
      path2 <- fetch_cohort("hugo_2016", registry_path = reg_path, quiet = TRUE)
      expect_identical(path1, path2)

      loaded <- load_cohort(
        "hugo_2016",
        prefer_full = TRUE,
        allow_subset_fallback = FALSE,
        registry_path = reg_path
      )
      expect_identical(nrow(loaded$expr), 25L)
      expect_false(isTRUE(loaded$info$is_subset))
    })
  })
})

test_that("bad checksum leaves cache clean and removes .tmp", {
  skip_if_not_installed("digest")
  withr::with_tempdir({
    src_dir <- file.path(getwd(), "src")
    cache_dir <- file.path(getwd(), "cache")
    dir.create(src_dir)
    dir.create(cache_dir)

    ds <- .make_toy_cohort()
    src_rds <- file.path(src_dir, "bad.rds")
    saveRDS(ds, src_rds)
    url <- paste0("file://", normalizePath(src_rds, winslash = "/"))
    reg_path <- file.path(getwd(), "reg.yml")
    .write_test_registry(
      reg_path, "hugo_2016", url,
      md5 = "00000000000000000000000000000000",
      sha256 = paste(rep("0", 64), collapse = "")
    )

    withr::with_envvar(c(SIGBENCHR_CACHE_DIR = cache_dir), {
      expect_error(
        fetch_cohort("hugo_2016", registry_path = reg_path, quiet = TRUE),
        "MD5 mismatch"
      )
      dest <- file.path(cache_dir, "hugo_2016_full_transcriptome.rds")
      expect_false(file.exists(dest))
      expect_false(file.exists(paste0(dest, ".tmp")))
    })
  })
})

test_that("corrupt RDS fails validate and does not pollute cache", {
  skip_if_not_installed("digest")
  withr::with_tempdir({
    src_dir <- file.path(getwd(), "src")
    cache_dir <- file.path(getwd(), "cache")
    dir.create(src_dir)
    dir.create(cache_dir)

    # Valid checksum of an invalid dataset object
    bad <- list(expr = matrix(1, 2, 2), sample_meta = data.frame(a = 1), info = list())
    src_rds <- file.path(src_dir, "corrupt.rds")
    saveRDS(bad, src_rds)
    md5 <- unname(tools::md5sum(src_rds))
    sha <- digest::digest(file = src_rds, algo = "sha256")
    url <- paste0("file://", normalizePath(src_rds, winslash = "/"))
    reg_path <- file.path(getwd(), "reg.yml")
    .write_test_registry(reg_path, "hugo_2016", url, md5, sha)

    withr::with_envvar(c(SIGBENCHR_CACHE_DIR = cache_dir), {
      expect_error(
        fetch_cohort("hugo_2016", registry_path = reg_path, quiet = TRUE)
      )
      dest <- file.path(cache_dir, "hugo_2016_full_transcriptome.rds")
      expect_false(file.exists(dest))
      expect_false(file.exists(paste0(dest, ".tmp")))
    })
  })
})

test_that("load_cohort falls back to subset with message; stop without fallback", {
  withr::with_tempdir({
    cache_dir <- file.path(getwd(), "cache")
    dir.create(cache_dir)
    withr::with_envvar(c(SIGBENCHR_CACHE_DIR = cache_dir), {
      expect_message(
        ds <- load_cohort("hugo_2016", prefer_full = TRUE, allow_subset_fallback = TRUE),
        "bundled demo subset"
      )
      expect_true(isTRUE(ds$info$is_subset) || nrow(ds$expr) < 10000L)
      expect_error(
        load_cohort("hugo_2016", prefer_full = TRUE, allow_subset_fallback = FALSE),
        "fetch_cohort"
      )
    })
  })
})

test_that("clear_cohort_cache removes files", {
  withr::with_tempdir({
    cache_dir <- file.path(getwd(), "cache")
    dir.create(cache_dir)
    withr::with_envvar(c(SIGBENCHR_CACHE_DIR = cache_dir), {
      f <- file.path(cache_dir, "hugo_2016_full_transcriptome.rds")
      writeLines("x", f)
      n <- clear_cohort_cache("hugo_2016")
      expect_gte(n, 1L)
      expect_false(file.exists(f))
    })
  })
})

test_that("fetch_cohort refuses empty URL without network", {
  withr::with_tempdir({
    reg_path <- file.path(getwd(), "reg_empty_url.yml")
    .write_test_registry(reg_path, "hugo_2016", url = "", md5 = "abc", sha256 = "def")
    expect_error(
      fetch_cohort("hugo_2016", quiet = TRUE, registry_path = reg_path),
      "not configured"
    )
  })
})

test_that("fetch_all_cohorts reports partial success and fails only when all fail", {
  withr::with_tempdir({
    cache_dir <- file.path(getwd(), "cache_partial")
    dir.create(cache_dir)
    withr::with_envvar(c(SIGBENCHR_CACHE_DIR = cache_dir), {
      toy <- .make_toy_cohort(n_genes = 20L, n_samples = 8L, is_subset = FALSE)
      rds_ok <- file.path(getwd(), "ok_full.rds")
      saveRDS(toy, rds_ok)
      md5_ok <- unname(tools::md5sum(rds_ok))
      sha_ok <- digest::digest(file = rds_ok, algo = "sha256")
      url_ok <- paste0("file://", normalizePath(rds_ok, winslash = "/"))
      reg_path <- file.path(getwd(), "reg_partial.yml")
      .write_test_registry(
        reg_path, "hugo_2016",
        url = url_ok, md5 = md5_ok, sha256 = sha_ok
      )
      # Second cohort has empty URL -> fetch fails for that id only
      reg <- yaml::read_yaml(reg_path)
      reg$cohorts[["van_allen_2015"]]$full_transcriptome$url <- ""
      yaml::write_yaml(reg, reg_path)

      expect_warning(
        paths <- fetch_all_cohorts(
          cohort_ids = c("hugo_2016", "van_allen_2015"),
          quiet = FALSE,
          registry_path = reg_path
        ),
        "skipped"
      )
      expect_true("hugo_2016" %in% names(paths))
      expect_false("van_allen_2015" %in% names(paths))
      expect_true(file.exists(paths[["hugo_2016"]]))

      expect_error(
        fetch_all_cohorts(
          cohort_ids = "van_allen_2015",
          quiet = TRUE,
          registry_path = reg_path
        ),
        "failed for all"
      )
    })
  })
})

test_that("list_cohort_registry exposes new tier columns and builtins remain source_type builtin", {
  tbl <- list_cohort_registry()
  expect_true(all(c("tier", "gene_universe", "sha256", "url", "doi") %in% names(tbl)))
  expect_true(all(c(
    "van_allen_2015", "hugo_2016", "riaz_2017", "gide_2019",
    "imvigor210_2018", "braun_2020", "liu_2019"
  ) %in% tbl$cohort_id))
  builtin <- tbl[tbl$cohort_id %in% c("van_allen_2015", "hugo_2016", "riaz_2017", "gide_2019"), , drop = FALSE]
  remote <- tbl[tbl$cohort_id %in% c("imvigor210_2018", "braun_2020", "liu_2019"), , drop = FALSE]
  expect_true(all(builtin$source_type == "builtin"))
  expect_true(all(builtin$tier == "builtin_subset"))
  expect_true(all(remote$source_type == "remote"))
  expect_true(all(remote$tier == "full_transcriptome"))
  expect_true(all(c("melanoma", "urothelial", "rcc") %in% unique(tbl$cancer_type)))
})

test_that("datasets_ici info carries subset metadata", {
  data(datasets_ici, package = "SigBenchR")
  for (nm in names(datasets_ici)) {
    info <- datasets_ici[[nm]]$info
    expect_true(isTRUE(info$is_subset))
    expect_identical(as.integer(info$n_genes), as.integer(nrow(datasets_ici[[nm]]$expr)))
    expect_identical(info$gene_universe, "builtin_demo_subset")
  }
})
