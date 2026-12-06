#' Resolve the SigBenchR cohort cache directory
#'
#' Returns `SIGBENCHR_CACHE_DIR` when set to a non-empty path; otherwise
#' `tools::R_user_dir("SigBenchR", which = "cache")`. The directory is created
#' if it does not yet exist.
#'
#' @return Absolute path to the cache directory (character scalar).
#' @export
sigbenchr_cache_dir <- function() {
  env_dir <- Sys.getenv("SIGBENCHR_CACHE_DIR", unset = "")
  if (nzchar(env_dir)) {
    path <- normalizePath(env_dir, mustWork = FALSE)
  } else {
    path <- tools::R_user_dir("SigBenchR", which = "cache")
  }
  if (!dir.exists(path)) {
    ok <- dir.create(path, recursive = TRUE, showWarnings = FALSE)
    if (!isTRUE(ok) && !dir.exists(path)) {
      stop("Cannot create SigBenchR cache directory: ", path, call. = FALSE)
    }
  }
  normalizePath(path, mustWork = TRUE)
}

#' Summarize local full-transcriptome cache status
#'
#' @param registry_path Optional path to a custom YAML registry. `NULL` uses
#'   the bundled registry.
#'
#' @return A `data.frame` with one row per builtin cohort and columns
#'   `cohort_id`, `cached`, `cache_path`, `n_genes_subset`, `n_genes_full`,
#'   `url`, `md5`, `sha256`.
#' @export
cohort_cache_status <- function(registry_path = NULL) {
  reg <- .read_registry_yaml(registry_path)
  cohorts <- reg$cohorts
  if (is.null(cohorts) || length(cohorts) == 0L) {
    return(data.frame(
      cohort_id = character(),
      cached = logical(),
      cache_path = character(),
      n_genes_subset = integer(),
      n_genes_full = integer(),
      url = character(),
      md5 = character(),
      sha256 = character(),
      stringsAsFactors = FALSE
    ))
  }
  cache_dir <- tryCatch(sigbenchr_cache_dir(), error = function(e) NA_character_)
  rows <- lapply(names(cohorts), function(cid) {
    x <- cohorts[[cid]]
    ft <- .cohort_full_meta(x)
    cache_path <- if (is.na(cache_dir)) {
      ""
    } else {
      .cohort_cache_path(cid, cache_dir)
    }
    cached <- nzchar(cache_path) && file.exists(cache_path)
    data.frame(
      cohort_id = cid,
      cached = cached,
      cache_path = cache_path,
      n_genes_subset = .pick_int_safe(x$n_genes),
      n_genes_full = .pick_int_safe(ft$n_genes),
      url = .pick_chr_safe(ft$url),
      md5 = .pick_chr_safe(ft$md5),
      sha256 = .pick_chr_safe(ft$sha256),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Download and cache a full-transcriptome cohort
#'
#' Performs an atomic download into the SigBenchR cache: write to a temporary
#' `.tmp` file, verify MD5 (and SHA256 when configured), run
#' [validate_dataset()], then rename into the cache. On any failure the
#' temporary file is removed and an existing valid cache file is left untouched.
#'
#' @param cohort_id Cohort identifier present in the registry.
#' @param force If `TRUE`, re-download even when a valid cache file exists.
#' @param quiet If `TRUE`, suppress progress messages.
#' @param registry_path Optional custom registry path.
#' @param timeout Download timeout in seconds (passed via `options(timeout)`).
#'
#' @return Absolute path to the cached `.rds` file (invisibly).
#' @export
fetch_cohort <- function(cohort_id,
                         force = FALSE,
                         quiet = FALSE,
                         registry_path = NULL,
                         timeout = 600) {
  cohort_id <- as.character(cohort_id)[1]
  entry <- .get_registry_cohort_entry(cohort_id, registry_path = registry_path)
  ft <- .cohort_full_meta(entry)
  url <- .pick_chr_safe(ft$url)
  if (!nzchar(url)) {
    stop(
      "Full-transcriptome URL for cohort '", cohort_id,
      "' is not configured in the registry. Build artifacts with ",
      "data-raw/build_full_cohorts.R and publish to Zenodo (or set url/md5/sha256).",
      call. = FALSE
    )
  }
  expected_md5 <- tolower(.pick_chr_safe(ft$md5))
  expected_sha <- tolower(.pick_chr_safe(ft$sha256))
  if (!nzchar(expected_md5)) {
    stop(
      "Full-transcriptome MD5 for cohort '", cohort_id,
      "' is missing from the registry; refusing to download without checksum.",
      call. = FALSE
    )
  }

  cache_dir <- sigbenchr_cache_dir()
  dest <- .cohort_cache_path(cohort_id, cache_dir)
  if (!isTRUE(force) && file.exists(dest)) {
    ok <- tryCatch(
      {
        .verify_cohort_file(
          dest,
          expected_md5 = expected_md5,
          expected_sha = expected_sha,
          cohort_id = cohort_id
        )
        TRUE
      },
      error = function(e) FALSE
    )
    if (isTRUE(ok)) {
      if (!isTRUE(quiet)) {
        message("Cohort '", cohort_id, "' already cached at ", dest)
      }
      return(invisible(dest))
    }
    if (!isTRUE(quiet)) {
      message(
        "Cached file for '", cohort_id,
        "' failed verification; re-downloading."
      )
    }
  }

  tmp <- paste0(dest, ".tmp")
  if (file.exists(tmp)) {
    unlink(tmp)
  }
  on.exit({
    if (file.exists(tmp)) unlink(tmp)
  }, add = TRUE)

  if (!isTRUE(quiet)) {
    message("Downloading full transcriptome for '", cohort_id, "' ...")
  }
  dl_ok <- tryCatch(
    withr::with_options(
      list(timeout = as.numeric(timeout)[1]),
      {
        status <- utils::download.file(
          url = url,
          destfile = tmp,
          mode = "wb",
          quiet = isTRUE(quiet)
        )
        identical(as.integer(status), 0L)
      }
    ),
    error = function(e) {
      stop(
        "Failed to download cohort '", cohort_id, "' from ", url, ": ",
        conditionMessage(e),
        call. = FALSE
      )
    }
  )
  if (!isTRUE(dl_ok) || !file.exists(tmp) || file.info(tmp)$size < 1) {
    stop(
      "Download produced an empty or missing file for cohort '", cohort_id, "'.",
      call. = FALSE
    )
  }

  .verify_cohort_file(
    tmp,
    expected_md5 = expected_md5,
    expected_sha = expected_sha,
    cohort_id = cohort_id
  )
  ds <- tryCatch(
    readRDS(tmp),
    error = function(e) {
      stop(
        "Downloaded file for cohort '", cohort_id,
        "' is not a readable RDS object: ", conditionMessage(e),
        call. = FALSE
      )
    }
  )
  validate_dataset(ds, name = cohort_id)

  renamed <- file.rename(tmp, dest)
  if (!isTRUE(renamed)) {
    # Cross-device rename fallback
    ok_copy <- file.copy(tmp, dest, overwrite = TRUE)
    unlink(tmp)
    if (!isTRUE(ok_copy) || !file.exists(dest)) {
      stop(
        "Cannot move verified cohort '", cohort_id,
        "' into cache directory: ", cache_dir,
        call. = FALSE
      )
    }
  }
  if (!isTRUE(quiet)) {
    message("Cached '", cohort_id, "' at ", dest)
  }
  invisible(dest)
}

#' Download all configured full-transcriptome cohorts
#'
#' @param cohort_ids Optional character vector of cohort IDs. `NULL` fetches
#'   every registry cohort that has a non-empty full-transcriptome URL.
#' @param force,quiet,registry_path,timeout Passed to [fetch_cohort()].
#'
#' @return Named character vector of cache paths (invisibly).
#' @export
fetch_all_cohorts <- function(cohort_ids = NULL,
                              force = FALSE,
                              quiet = FALSE,
                              registry_path = NULL,
                              timeout = 600) {
  status <- cohort_cache_status(registry_path)
  if (is.null(cohort_ids)) {
    cohort_ids <- status$cohort_id[nzchar(status$url)]
  } else {
    cohort_ids <- as.character(cohort_ids)
  }
  if (length(cohort_ids) == 0L) {
    stop(
      "No full-transcriptome URLs are configured. Publish release artifacts ",
      "and update cohort_registry.yml before calling fetch_all_cohorts().",
      call. = FALSE
    )
  }
  paths <- character(length(cohort_ids))
  names(paths) <- cohort_ids
  failed <- character(0)
  for (cid in cohort_ids) {
    paths[[cid]] <- tryCatch(
      fetch_cohort(
        cid,
        force = force,
        quiet = quiet,
        registry_path = registry_path,
        timeout = timeout
      ),
      error = function(e) {
        failed <<- c(failed, paste0(cid, ": ", conditionMessage(e)))
        if (!isTRUE(quiet)) {
          warning(
            "fetch_all_cohorts: skipped '", cid, "': ", conditionMessage(e),
            call. = FALSE
          )
        }
        NA_character_
      }
    )
  }
  ok <- paths[!is.na(paths) & nzchar(paths)]
  if (length(failed) > 0L && length(ok) == 0L) {
    stop(
      "fetch_all_cohorts failed for all cohorts:\n- ",
      paste(failed, collapse = "\n- "),
      call. = FALSE
    )
  }
  if (length(failed) > 0L && !isTRUE(quiet)) {
    message(
      "fetch_all_cohorts: ", length(ok), "/", length(cohort_ids),
      " cohort(s) cached; ", length(failed), " failed."
    )
  }
  invisible(ok)
}

#' Load a cohort, preferring a cached full transcriptome when available
#'
#' @param cohort_id Cohort identifier.
#' @param prefer_full If `TRUE` (default), use the cached full transcriptome
#'   when present and valid.
#' @param allow_subset_fallback If `TRUE` (default), fall back to the bundled
#'   `datasets_ici` subset with an informative `message()` when the full
#'   transcriptome is unavailable. If `FALSE`, stop with fetch instructions.
#' @param registry_path Optional custom registry path.
#'
#' @return A validated SigBenchR dataset list.
#' @export
load_cohort <- function(cohort_id,
                        prefer_full = TRUE,
                        allow_subset_fallback = TRUE,
                        registry_path = NULL) {
  cohort_id <- as.character(cohort_id)[1]
  entry <- .get_registry_cohort_entry(cohort_id, registry_path = registry_path)
  ft <- .cohort_full_meta(entry)

  if (isTRUE(prefer_full)) {
    cached <- .try_load_cached_full(
      cohort_id = cohort_id,
      entry = entry,
      ft = ft,
      registry_path = registry_path
    )
    if (!is.null(cached)) {
      return(cached)
    }
  }

  if (!isTRUE(allow_subset_fallback)) {
    stop(
      "Full transcriptome for cohort '", cohort_id,
      "' is not cached. Run fetch_cohort(\"", cohort_id,
      "\") or fetch_all_cohorts() after publishing release artifacts ",
      "(or set allow_subset_fallback = TRUE to use the bundled demo subset).",
      call. = FALSE
    )
  }

  src <- .pick_chr_safe(entry$source_type)
  if (!identical(src, "builtin")) {
    stop(
      "Cohort '", cohort_id, "' is registry-only (source_type=",
      if (nzchar(src)) src else "remote",
      ") with no bundled demo subset. Run fetch_cohort(\"", cohort_id,
      "\") to download the full-transcriptome artifact, or set prefer_full = TRUE ",
      "once the full transcriptome is cached.",
      call. = FALSE
    )
  }
  message(
    "Full transcriptome for '", cohort_id,
    "' is not cached; loading bundled demo subset (~",
    .pick_int_safe(entry$n_genes),
    " genes). For full-transcriptome scoring run fetch_cohort(\"",
    cohort_id, "\") to download the full-transcriptome artifact."
  )
  load_registered_cohort(cohort_id, registry_path = registry_path, verify_md5 = TRUE)
}

#' Clear cached full-transcriptome files
#'
#' @param cohort_id Optional cohort ID. `NULL` clears all `*_full_transcriptome.rds`
#'   files in the cache directory.
#'
#' @return Number of files removed (invisibly).
#' @export
clear_cohort_cache <- function(cohort_id = NULL) {
  cache_dir <- sigbenchr_cache_dir()
  if (is.null(cohort_id)) {
    files <- list.files(
      cache_dir,
      pattern = "_full_transcriptome\\.rds(\\.tmp)?$",
      full.names = TRUE
    )
  } else {
    cid <- as.character(cohort_id)[1]
    files <- c(
      .cohort_cache_path(cid, cache_dir),
      paste0(.cohort_cache_path(cid, cache_dir), ".tmp")
    )
    files <- files[file.exists(files)]
  }
  n <- length(files)
  if (n > 0L) {
    unlink(files)
  }
  invisible(as.integer(n))
}

#' @noRd
.cohort_cache_path <- function(cohort_id, cache_dir = NULL) {
  if (is.null(cache_dir)) {
    cache_dir <- sigbenchr_cache_dir()
  }
  file.path(cache_dir, paste0(as.character(cohort_id)[1], "_full_transcriptome.rds"))
}

#' @noRd
.pick_chr_safe <- function(v) {
  if (is.null(v) || length(v) == 0L || is.na(v)) {
    return("")
  }
  as.character(v)[1]
}

#' @noRd
.pick_int_safe <- function(v) {
  if (is.null(v) || length(v) == 0L || is.na(v)) {
    return(NA_integer_)
  }
  as.integer(v)[1]
}

#' @noRd
.cohort_full_meta <- function(entry) {
  ft <- entry$full_transcriptome
  if (is.null(ft) || !is.list(ft)) {
    return(list(
      tier = "full_transcriptome",
      n_genes = NA_integer_,
      gene_universe = "HGNC_protein_coding",
      annotation_version = "",
      url = "",
      doi = "",
      md5 = "",
      sha256 = "",
      citation = "",
      license_note = ""
    ))
  }
  ft
}

#' @noRd
.get_registry_cohort_entry <- function(cohort_id, registry_path = NULL) {
  reg <- .read_registry_yaml(registry_path)
  if (is.null(reg$cohorts) || !cohort_id %in% names(reg$cohorts)) {
    stop("Cohort '", cohort_id, "' not found in registry.", call. = FALSE)
  }
  reg$cohorts[[cohort_id]]
}

#' @noRd
.sha256_file <- function(path) {
  if (!requireNamespace("digest", quietly = TRUE)) {
    stop(
      "Package 'digest' is required for SHA256 verification. ",
      "Install with install.packages(\"digest\").",
      call. = FALSE
    )
  }
  tolower(digest::digest(file = path, algo = "sha256"))
}

#' @noRd
.verify_cohort_file <- function(path, expected_md5, expected_sha, cohort_id) {
  got_md5 <- tolower(unname(tools::md5sum(path)))
  if (!identical(got_md5, tolower(expected_md5))) {
    stop(
      "MD5 mismatch for cohort '", cohort_id,
      "': expected=", expected_md5, ", got=", got_md5, ".",
      call. = FALSE
    )
  }
  if (nzchar(expected_sha)) {
    got_sha <- .sha256_file(path)
    if (!identical(got_sha, tolower(expected_sha))) {
      stop(
        "SHA256 mismatch for cohort '", cohort_id,
        "': expected=", expected_sha, ", got=", got_sha, ".",
        call. = FALSE
      )
    }
  }
  invisible(TRUE)
}

#' @noRd
.try_load_cached_full <- function(cohort_id, entry, ft, registry_path = NULL) {
  cache_dir <- tryCatch(sigbenchr_cache_dir(), error = function(e) NULL)
  if (is.null(cache_dir)) {
    return(NULL)
  }
  path <- .cohort_cache_path(cohort_id, cache_dir)
  if (!file.exists(path)) {
    return(NULL)
  }
  expected_md5 <- tolower(.pick_chr_safe(ft$md5))
  expected_sha <- tolower(.pick_chr_safe(ft$sha256))
  # Allow loading a locally verified cache even before public URLs are filled,
  # but only when checksums are present in the registry.
  if (!nzchar(expected_md5)) {
    return(NULL)
  }
  ok <- tryCatch(
    {
      .verify_cohort_file(
        path,
        expected_md5 = expected_md5,
        expected_sha = expected_sha,
        cohort_id = cohort_id
      )
      TRUE
    },
    error = function(e) FALSE
  )
  if (!isTRUE(ok)) {
    return(NULL)
  }
  ds <- tryCatch(readRDS(path), error = function(e) NULL)
  if (is.null(ds)) {
    return(NULL)
  }
  ds <- tryCatch(validate_dataset(ds, name = cohort_id), error = function(e) NULL)
  if (is.null(ds)) {
    return(NULL)
  }
  if (is.null(ds$info$species) || !nzchar(as.character(ds$info$species)[1])) {
    ds$info$species <- .pick_chr_safe(entry$species)
    if (!nzchar(ds$info$species)) ds$info$species <- "human"
  }
  if (is.null(ds$info$is_subset)) {
    ds$info$is_subset <- FALSE
  }
  if (is.null(ds$info$gene_universe) || !nzchar(as.character(ds$info$gene_universe)[1])) {
    ds$info$gene_universe <- .pick_chr_safe(ft$gene_universe)
  }
  if (is.null(ds$info$n_genes)) {
    ds$info$n_genes <- as.integer(nrow(ds$expr))
  }
  ds
}

#' Format gene-count badge for UI / labels
#'
#' @param n_genes Integer gene count.
#' @param is_subset Logical; `TRUE` marks demo subset.
#' @return Character scalar badge text.
#' @keywords internal
#' @noRd
.format_gene_background_badge <- function(n_genes, is_subset = NULL) {
  n <- suppressWarnings(as.integer(n_genes)[1])
  if (is.na(n) || n < 1L) {
    return("Gene background unknown")
  }
  n_label <- if (n >= 1000L) {
    sprintf("%.1fk", n / 1000)
  } else {
    as.character(n)
  }
  subset_flag <- if (is.null(is_subset)) {
    .is_narrow_gene_background(n, is_subset = FALSE)
  } else {
    isTRUE(is_subset)
  }
  bg_cls <- .classify_gene_background(n, is_subset = subset_flag)
  if (identical(bg_cls, "full_transcriptome")) {
    paste0("Full transcriptome - ", n_label, " genes")
  } else if (identical(bg_cls, "intermediate_gene_background")) {
    paste0("Intermediate gene background - ", n_label, " genes")
  } else {
    paste0("Demo subset - ", n_label, " genes")
  }
}
