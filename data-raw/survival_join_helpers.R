## Shared OS/PFS join helpers for prepare_ici_datasets.R / build_full_cohorts.R
## Time unit contract: months. Event coding: 1 = event (death/progression), 0 = censored.

DAYS_PER_MONTH <- 30.4375

days_to_months <- function(days) {
  x <- suppressWarnings(as.numeric(days))
  ifelse(is.finite(x), x / DAYS_PER_MONTH, NA_real_)
}

#' Map heterogeneous vital/status labels to 0/1/NA (1 = event).
map_event_01 <- function(x, scheme = c("dead_alive", "cbioportal_os", "riaz_sor", "yes_no")) {
  scheme <- match.arg(scheme)
  if (scheme == "riaz_sor") {
    # BMS038 clinical: OS_SOR/PFS_SOR uses 0 = event, 1 = censored (verified vs IBOR death)
    v <- suppressWarnings(as.integer(as.character(x)))
    out <- rep(NA_integer_, length(v))
    out[v %in% 0L] <- 1L
    out[v %in% 1L] <- 0L
    return(out)
  }
  s <- toupper(trimws(as.character(x)))
  s[s %in% c("", "NA", "NAN")] <- NA_character_
  out <- rep(NA_integer_, length(s))
  if (scheme == "dead_alive") {
    out[grepl("^DEAD", s)] <- 1L
    out[grepl("^ALIVE", s)] <- 0L
  } else if (scheme == "cbioportal_os") {
    # "1:DECEASED" / "0:LIVING"
    out[grepl("DECEASED|DEAD", s)] <- 1L
    out[grepl("LIVING|ALIVE", s)] <- 0L
  } else if (scheme == "yes_no") {
    out[s %in% c("YES", "Y", "TRUE", "1")] <- 1L
    out[s %in% c("NO", "N", "FALSE", "0")] <- 0L
  }
  out
}

#' If time is NA, force matching event to NA (incomplete pairs are not events).
harmonize_survival_na <- function(sample_meta) {
  if (all(c("os_time", "os_event") %in% names(sample_meta))) {
    bad <- !is.finite(sample_meta$os_time) | is.na(sample_meta$os_event)
    sample_meta$os_event[bad] <- NA_integer_
    sample_meta$os_time[!is.finite(sample_meta$os_time)] <- NA_real_
  }
  if (all(c("pfs_time", "pfs_event") %in% names(sample_meta))) {
    bad <- !is.finite(sample_meta$pfs_time) | is.na(sample_meta$pfs_event)
    sample_meta$pfs_event[bad] <- NA_integer_
    sample_meta$pfs_time[!is.finite(sample_meta$pfs_time)] <- NA_real_
  }
  sample_meta
}

assert_survival_join <- function(sample_meta,
                                 expr_sample_ids,
                                 cohort_id,
                                 require_os = TRUE,
                                 min_os_complete = NULL) {
  stopifnot(identical(as.character(sample_meta$sample_id), as.character(expr_sample_ids)))
  n <- nrow(sample_meta)
  if (isTRUE(require_os)) {
    if (!all(c("os_time", "os_event") %in% names(sample_meta))) {
      stop(cohort_id, ": os_time/os_event missing after survival join.", call. = FALSE)
    }
  }
  for (tc in intersect(c("os_time", "pfs_time"), names(sample_meta))) {
    x <- sample_meta[[tc]]
    if (!is.numeric(x)) {
      stop(cohort_id, ": ", tc, " must be numeric.", call. = FALSE)
    }
    if (any(is.finite(x) & x < 0)) {
      stop(cohort_id, ": ", tc, " has negative values.", call. = FALSE)
    }
  }
  for (ec in intersect(c("os_event", "pfs_event"), names(sample_meta))) {
    x <- sample_meta[[ec]]
    x_num <- suppressWarnings(as.numeric(as.character(x)))
    ok <- is.na(x) | x_num %in% c(0, 1)
    if (!all(ok)) {
      stop(cohort_id, ": ", ec, " must be 0/1/NA.", call. = FALSE)
    }
  }
  if (!is.null(min_os_complete) && "os_time" %in% names(sample_meta)) {
    n_ok <- sum(is.finite(sample_meta$os_time) & !is.na(sample_meta$os_event))
    if (n_ok < as.integer(min_os_complete)) {
      stop(
        cohort_id, ": only ", n_ok, "/", n,
        " samples have complete OS (need >= ", min_os_complete, ").",
        call. = FALSE
      )
    }
  }
  invisible(TRUE)
}

survival_coverage_summary <- function(sample_meta, cohort_id) {
  n <- nrow(sample_meta)
  os_ok <- if (all(c("os_time", "os_event") %in% names(sample_meta))) {
    is.finite(sample_meta$os_time) & !is.na(sample_meta$os_event)
  } else {
    rep(FALSE, n)
  }
  pfs_ok <- if (all(c("pfs_time", "pfs_event") %in% names(sample_meta))) {
    is.finite(sample_meta$pfs_time) & !is.na(sample_meta$pfs_event)
  } else {
    rep(FALSE, n)
  }
  data.frame(
    cohort = cohort_id,
    n = as.integer(n),
    n_os = as.integer(sum(os_ok)),
    n_os_events = as.integer(sum(os_ok & sample_meta$os_event == 1, na.rm = TRUE)),
    n_pfs = as.integer(sum(pfs_ok)),
    n_pfs_events = as.integer(if (any(pfs_ok)) sum(pfs_ok & sample_meta$pfs_event == 1, na.rm = TRUE) else 0L),
    has_os = as.logical(any(os_ok)),
    has_pfs = as.logical(any(pfs_ok)),
    stringsAsFactors = FALSE
  )
}

fetch_cbioportal_patient_clinical <- function(study_id, dest_csv, attribute_ids = c("OS_MONTHS", "OS_STATUS")) {
  if (file.exists(dest_csv) && file.info(dest_csv)$size > 0) {
    message("Cache: ", basename(dest_csv))
    return(invisible(dest_csv))
  }
  url <- paste0(
    "https://www.cbioportal.org/api/studies/", study_id,
    "/clinical-data?clinicalDataType=PATIENT&projection=DETAILED"
  )
  message("Downloading cBioPortal clinical: ", study_id)
  raw <- tempfile(fileext = ".json")
  utils::download.file(url, destfile = raw, mode = "wb", quiet = TRUE)
  txt <- paste(readLines(raw, warn = FALSE), collapse = "\n")
  # Minimal JSON parse without extra deps: prefer jsonlite if present
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop(
      "Package 'jsonlite' required once to cache cBioPortal clinical for ",
      study_id, ". Install jsonlite then re-run.",
      call. = FALSE
    )
  }
  data <- jsonlite::fromJSON(txt, simplifyDataFrame = TRUE)
  if (!is.data.frame(data) || nrow(data) == 0L) {
    stop("Empty cBioPortal clinical response for ", study_id, call. = FALSE)
  }
  keep <- data$clinicalAttributeId %in% attribute_ids
  data <- data[keep, , drop = FALSE]
  wide <- stats::reshape(
    data[, c("patientId", "clinicalAttributeId", "value")],
    idvar = "patientId",
    timevar = "clinicalAttributeId",
    direction = "wide"
  )
  names(wide) <- sub("^value\\.", "", names(wide))
  names(wide)[names(wide) == "patientId"] <- "patient_id"
  utils::write.csv(wide, dest_csv, row.names = FALSE)
  invisible(dest_csv)
}

extract_gide_liulab_clinic_csv <- function(gide_rda, dest_csv) {
  if (file.exists(dest_csv) && file.info(dest_csv)$size > 0) {
    message("Cache: ", basename(dest_csv))
    return(invisible(dest_csv))
  }
  if (!file.exists(gide_rda)) {
    stop(
      "Missing Gide survival source: ", gide_rda, "\n",
      "Download Liulab/PD1highCD8Tscore data/Gide.rda into data-raw/cache/ ",
      "(public redistribution of Cancer Cell 2019 clinical fields), then re-run.\n",
      "Alternatively place a Table S1-derived CSV at data-raw/cache/gide_2019_table_s1.xlsx ",
      "with ERR or patient keys and OS/PFS columns.",
      call. = FALSE
    )
  }
  env <- new.env(parent = emptyenv())
  load(gide_rda, envir = env)
  if (!exists("Gide", envir = env, inherits = FALSE)) {
    stop("Expected object 'Gide' in ", gide_rda, call. = FALSE)
  }
  cli <- env$Gide$clinic
  cli$err_accession <- rownames(cli)
  utils::write.csv(cli, dest_csv, row.names = FALSE)
  invisible(dest_csv)
}

attach_survival_van_allen <- function(sample_meta, clin_csv) {
  clin <- utils::read.csv(clin_csv, stringsAsFactors = FALSE, check.names = FALSE)
  stopifnot("patient_id" %in% names(clin))
  idx <- match(sample_meta$patient_id, clin$patient_id)
  sample_meta$os_time <- suppressWarnings(as.numeric(clin$OS_MONTHS[idx]))
  sample_meta$os_event <- map_event_01(clin$OS_STATUS[idx], scheme = "cbioportal_os")
  harmonize_survival_na(sample_meta)
}

attach_survival_hugo_soft <- function(sample_meta, soft_df) {
  # soft_df from extended parse_geo_soft_samples: patient_id, os_days, vital_status
  key <- toupper(trimws(as.character(soft_df$patient_id)))
  os_map <- setNames(soft_df$os_days, key)
  vit_map <- setNames(soft_df$vital_status, key)
  pid <- toupper(trimws(as.character(sample_meta$patient_id)))
  sample_meta$os_time <- days_to_months(unname(os_map[pid]))
  sample_meta$os_event <- map_event_01(unname(vit_map[pid]), scheme = "dead_alive")
  harmonize_survival_na(sample_meta)
}

attach_survival_riaz_bms038 <- function(sample_meta, clin_csv) {
  clin <- utils::read.csv(clin_csv, stringsAsFactors = FALSE, check.names = FALSE)
  stopifnot(all(c("PatientID", "OS", "OS_SOR") %in% names(clin)))
  idx <- match(sample_meta$patient_id, clin$PatientID)
  sample_meta$os_time <- days_to_months(clin$OS[idx])
  sample_meta$os_event <- map_event_01(clin$OS_SOR[idx], scheme = "riaz_sor")
  if (all(c("PFS", "PFS_SOR") %in% names(clin))) {
    sample_meta$pfs_time <- days_to_months(clin$PFS[idx])
    sample_meta$pfs_event <- map_event_01(clin$PFS_SOR[idx], scheme = "riaz_sor")
  }
  harmonize_survival_na(sample_meta)
}

attach_survival_gide_liulab <- function(sample_meta, clinic_csv, err_accessions) {
  clin <- utils::read.csv(clinic_csv, stringsAsFactors = FALSE, check.names = FALSE)
  stopifnot("err_accession" %in% names(clin))
  # Prefer PRE anti-PD-1 monotherapy rows when duplicates exist
  if ("Alias" %in% names(clin)) {
    clin <- clin[toupper(as.character(clin$Alias)) == "PRE", , drop = FALSE]
  }
  if ("drug" %in% names(clin)) {
    clin <- clin[!grepl("Ipilimumab", as.character(clin$drug), ignore.case = TRUE), , drop = FALSE]
  }
  idx <- match(err_accessions, clin$err_accession)
  os_col <- grep("^Overall\\.Survival", names(clin), value = TRUE)[1]
  pfs_col <- grep("^Progression\\.Free\\.Survival", names(clin), value = TRUE)[1]
  if (is.na(os_col)) stop("Gide clinic missing Overall.Survival column.", call. = FALSE)
  sample_meta$os_time <- days_to_months(clin[[os_col]][idx])
  sample_meta$os_event <- map_event_01(clin$status[idx], scheme = "dead_alive")
  if (!is.na(pfs_col) && "Progressed" %in% names(clin)) {
    sample_meta$pfs_time <- days_to_months(clin[[pfs_col]][idx])
    sample_meta$pfs_event <- map_event_01(clin$Progressed[idx], scheme = "yes_no")
  }
  harmonize_survival_na(sample_meta)
}
