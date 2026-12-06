# Faz 3: registry v2.0 (7 cohorts) + cancer_type stratification + remote codegen

test_that("registry v2 exposes 7 cohorts with cancer_type and survival coverage fields", {
  reg <- yaml::read_yaml(system.file("extdata", "cohort_registry.yml", package = "SigBenchR"))
  expect_identical(length(reg$cohorts), 7L)
  expect_true(all(c(
    "van_allen_2015", "hugo_2016", "riaz_2017", "gide_2019",
    "imvigor210_2018", "braun_2020", "liu_2019"
  ) %in% names(reg$cohorts)))

  expect_identical(reg$cohorts$imvigor210_2018$cancer_type, "urothelial")
  expect_identical(reg$cohorts$braun_2020$cancer_type, "rcc")
  expect_identical(reg$cohorts$liu_2019$cancer_type, "melanoma")
  expect_identical(reg$cohorts$braun_2020$treatment, "anti-PD1")
  expect_identical(reg$cohorts$imvigor210_2018$treatment, "anti-PD-L1")

  # Zenodo v2.0.0 URLs / version DOI filled after publish
  for (nm in names(reg$cohorts)) {
    ft <- reg$cohorts[[nm]]$full_transcriptome
    expect_true(is.list(ft))
    expect_true(nzchar(ft$md5))
    expect_true(nzchar(ft$sha256))
    expect_identical(
      ft$url,
      paste0(
        "https://zenodo.org/records/24865363/files/",
        nm, "_full_transcriptome.rds?download=1"
      )
    )
    expect_identical(ft$doi, "10.5281/zenodo.24865363")
    expect_true(is.finite(as.integer(ft$n_genes)))
    expect_gte(as.integer(ft$n_genes), 15000L)
    expect_lte(as.integer(ft$n_genes), 20500L)
  }
})

test_that("summarize_auc accepts cancer_type stratification across mixed cancers", {
  skip_if_not_installed("pROC")
  set.seed(305)
  genes <- c("IFNG", "CXCL9", "CXCL10", "STAT1", "IDO1", "HLA-DRA", paste0("BG", 1:12))
  mk <- function(name, cancer, treatment, endpoint) {
    n <- 20L
    mat <- matrix(rnorm(length(genes) * n), nrow = length(genes), ncol = n,
                  dimnames = list(genes, paste0(name, "_S", seq_len(n))))
    y <- rep(c("CR", "PD"), each = n / 2)
    for (g in c("IFNG", "CXCL9", "STAT1")) mat[g, ] <- mat[g, ] + 1.2 * (y == "CR")
    list(
      expr = mat,
      sample_meta = data.frame(
        sample_id = colnames(mat),
        response_label = y,
        stringsAsFactors = FALSE
      ),
      info = list(
        normalization = "TPM",
        scale = "log2",
        cancer_type = cancer,
        treatment = treatment,
        endpoint_type = endpoint
      )
    )
  }
  ds <- list(
    mel_a = mk("mel_a", "melanoma", "anti-PD1", "RECIST"),
    uro_a = mk("uro_a", "urothelial", "anti-PD-L1", "RECIST"),
    rcc_a = mk("rcc_a", "rcc", "anti-PD1", "RECIST")
  )
  sigs <- list(IFNG6 = list(
    genes = c("IDO1", "CXCL9", "CXCL10", "HLA-DRA", "STAT1", "IFNG"),
    direction = "positive"
  ))
  res <- suppressWarnings(run_benchmark(
    sigs, ds, methods = "mean", compute_pr = FALSE, compute_null = FALSE, seed = 305L
  ))
  expect_true(all(c("melanoma", "urothelial", "rcc") %in% unique(res$cancer_type)))
  sm <- suppressWarnings(summarize_auc(
    res,
    method = "mean",
    stratify_by = c("cancer_type", "treatment", "endpoint_type")
  ))
  expect_true(is.data.frame(sm) && nrow(sm) >= 3L)
  expect_true(all(c("cancer_type", "treatment", "endpoint_type") %in% names(sm)))
})

test_that("generate_r_code uses load_cohort for remote registry cohorts", {
  code <- generate_r_code(
    signature_name = "IFNG6",
    methods = "mean",
    dataset_names = c("hugo_2016", "liu_2019", "imvigor210_2018"),
    compute_pr = FALSE,
    compute_null = FALSE
  )
  expect_silent(parse(text = code))
  expect_false(grepl("datasets_ici", code, fixed = TRUE))
  expect_true(grepl("load_cohort", code, fixed = TRUE))
  expect_true(grepl("liu_2019", code, fixed = TRUE))
  expect_true(grepl("imvigor210_2018", code, fixed = TRUE))
})

test_that("load_cohort refuses subset fallback for remote-only cohorts", {
  expect_error(
    suppressMessages(load_cohort(
      "braun_2020",
      prefer_full = FALSE,
      allow_subset_fallback = TRUE
    )),
    "registry-only|no bundled demo subset"
  )
})

test_that("format_methods_paragraph mentions bundled OS", {
  skip_if_not_installed("pROC")
  data(datasets_ici, package = "SigBenchR")
  data(signatures_demo, package = "SigBenchR")
  res <- suppressWarnings(run_benchmark(
    signatures_demo["IFNG6"],
    datasets_ici["hugo_2016"],
    methods = "mean",
    compute_pr = FALSE,
    compute_null = FALSE
  ))
  mp <- format_methods_paragraph(results = res)
  expect_false(grepl("lack OS/PFS", mp$text, fixed = TRUE))
  expect_true(grepl("OS months", mp$text, fixed = TRUE) || grepl("OS", mp$limitations, fixed = TRUE))
})
