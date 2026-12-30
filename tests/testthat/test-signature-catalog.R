# Extended signature catalog: integrity, provenance and backward compatibility

extended <- function(...) get_builtin_signatures(..., catalog = "extended")
fixture <- function(f) {
  utils::read.delim(testthat::test_path("fixtures", f), colClasses = "character", na.strings = "NA")
}

test_that("the default catalog is identical to v0.5.2", {
  ref <- fixture("catalog_core_v0.5.2.tsv")
  sigs <- get_builtin_signatures()
  expect_identical(names(sigs), unique(ref$signature))
  for (nm in names(sigs)) {
    r <- ref[ref$signature == nm, ]
    s <- sigs[[nm]]
    expect_identical(s$genes, r$symbol, info = nm)
    expect_identical(s$direction, r$direction[1], info = nm)
    expect_identical(s$category, r$category[1], info = nm)
    expect_identical(s$min_genes, as.integer(r$min_genes[1]), info = nm)
    if (is.null(s$weights)) {
      expect_true(all(is.na(r$weight)), info = nm)
    } else {
      expect_equal(unname(s$weights), as.numeric(r$weight), info = nm)
    }
  }
})

test_that("the extended catalog appends to core and respects include_controls", {
  ext <- extended()
  expect_length(ext, 29L)
  expect_identical(ext[1:12], get_builtin_signatures())
  role <- vapply(ext, `[[`, character(1), "control_role")
  expect_identical(as.integer(table(role)[c("negative_control", "none", "positive_control")]), c(3L, 24L, 2L))
  expect_identical(names(ext)[role == "positive_control"], c("PosCtrl_CD8A", "PosCtrl_CXCL9"))

  bare <- extended(include_controls = FALSE)
  expect_identical(bare, ext[role == "none"])
  expect_error(get_builtin_signatures(catalog = "all"), "arg")
})

test_that("new entries have unique current HGNC symbols and complete provenance", {
  hgnc <- fixture("catalog_hgnc.tsv")
  expect_true(all(grepl("^HGNC:[0-9]+$", hgnc$hgnc_id)))
  new <- extended()[-(1:12)]
  expect_length(new, 17L)
  for (nm in names(new)) {
    s <- new[[nm]]
    expect_identical(s$signature_name, nm)
    expect_false(anyDuplicated(s$genes) > 0L, info = nm)
    expect_true(all(s$genes %in% hgnc$symbol), info = nm)
    expect_gte(length(s$genes), s$min_genes)
    expect_match(s$doi, "^10\\.[0-9]+/", info = nm)
    expect_match(s$pmid, "^[0-9]+$", info = nm)
    expect_true(s$direction_evidence %in% c("published", "published_conditional", "mechanistic", "control"), info = nm)
    expect_true(all(nzchar(c(s$original_reference, s$known_limitations, s$biological_category))), info = nm)
    expect_identical(unique(unname(s$gene_directions)), if (s$direction == "negative") "-" else "+")
  }
})

test_that("published gene counts are complete", {
  n <- lengths(lapply(extended()[-(1:12)], `[[`, "genes"))
  expect_identical(n, c(
    CD8_Teff_Mariathasan = 8L, Teff_McDermott = 5L, TLS_Cabrita = 9L, Bcell_Budczies = 8L,
    Cytotoxic_Danaher = 10L, Exhausted_CD8_Danaher = 4L, NK_Danaher = 3L, NK_CD56dim_Danaher = 4L,
    MHC_I_Liu = 8L, MHC_II_Liu = 13L, Pan_F_TBRS = 19L, Hallmark_EMT = 200L,
    Myeloid_Inflammation_McDermott = 6L, Angiogenesis_McDermott = 6L, Hallmark_Hypoxia = 200L,
    PosCtrl_CD8A = 1L, PosCtrl_CXCL9 = 1L
  ))
  # Renamed genes use the current symbol, not the one printed in the paper
  expect_true(all(c("CCN2", "RFLNB") %in% extended()$Pan_F_TBRS$genes))
  expect_false(any(c("CTGF", "FAM101B") %in% extended()$Pan_F_TBRS$genes))
})

test_that("source cohorts of a signature are flagged as non-independent", {
  ext <- extended()
  expect_identical(ext$Pan_F_TBRS$derived_from, "imvigor210_2018")
  expect_identical(ext$CD8_Teff_Mariathasan$derived_from, "imvigor210_2018")
  expect_identical(ext$MHC_I_Liu$derived_from, "liu_2019")
  expect_identical(ext$MHC_II_Liu$derived_from, "liu_2019")
})

test_that("algorithmic scores are not disguised as gene sets", {
  expect_length(grep("TIDE|IMPRES|IPS|COX", names(extended()), value = TRUE), 0L)
})

test_that("catalog text is ASCII and identical under the C locale", {
  ref <- extended()
  txt <- unlist(ref, use.names = FALSE)
  expect_false(any(grepl("[^ -~]", txt[!is.na(txt)])))
  withr::with_locale(c(LC_CTYPE = "C"), {
    .extended_catalog_cache$genes <- NULL # force a re-read of the file
    expect_identical(extended(), ref)
  })
})

test_that("choice labels, context lines and generated code support the extended catalog", {
  expect_identical(unname(format_signature_choice_labels()), names(get_builtin_signatures()))
  lab <- format_signature_choice_labels(catalog = "extended")
  expect_identical(unname(lab), names(extended()))
  expect_identical(names(lab)[lab == "PosCtrl_CD8A"], "PosCtrl_CD8A (positive control)")
  expect_match(format_signature_context_lines("Pan_F_TBRS"), "Limitation:", fixed = TRUE)

  code <- function(s) {
    paste(generate_r_code(signature_name = s, methods = "zscore", dataset_names = "riaz_2017"), collapse = "\n")
  }
  expect_match(code("Pan_F_TBRS"), "catalog = \"extended\"", fixed = TRUE)
  expect_false(grepl("extended", code("Myeloid_Suppression"), fixed = TRUE))
  # The generated selection lines run and return the requested signature
  lines <- grep("builtin_sigs", strsplit(code("Pan_F_TBRS"), "\n")[[1]], value = TRUE)
  env <- new.env(parent = environment())
  eval(parse(text = lines), envir = env)
  expect_identical(env$sigs, extended()["Pan_F_TBRS"])
})
