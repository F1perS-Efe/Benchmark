# Direction and calibration of catalog signatures against known ground truth

all_methods <- c("mean", "zscore", "rank", "ss_rank")
ext <- get_builtin_signatures(catalog = "extended")

test_that("Pan_F_TBRS is scored as a negative predictor and never flipped to fit the data", {
  auc <- function(delta) {
    ds <- withr::with_seed(4101L, catalog_cohort(ext$Pan_F_TBRS$genes, delta))
    run_benchmark(ext["Pan_F_TBRS"], list(C1 = ds), methods = all_methods)
  }
  resist <- auc(-1.5)
  expect_true(all(resist$auc > 0.75))
  # Opposite truth: the same signature must fall below chance
  expect_true(all(auc(1.5)$auc < 0.25))
})

test_that("a positive signature keeps the opposite orientation", {
  ds <- withr::with_seed(4102L, catalog_cohort(ext$MHC_II_Liu$genes, 1.5))
  r <- run_benchmark(ext["MHC_II_Liu"], list(C1 = ds), methods = all_methods)
  expect_true(all(r$auc > 0.75))
})

test_that("positive controls detect an injected immune signal while negative controls stay near chance", {
  sel <- ext[c("PosCtrl_CD8A", "PosCtrl_CXCL9", grep("^NegCtrl_", names(ext), value = TRUE))]
  aucs <- withr::with_seed(4103L, vapply(seq_len(20L), function(i) {
    ds <- catalog_cohort(c("CD8A", "CXCL9"), delta = 1.5, rho = 0.8)
    run_benchmark(sel, list(C1 = ds), methods = "zscore")$auc
  }, numeric(length(sel))))
  m <- stats::setNames(rowMeans(aucs), names(sel))
  expect_true(all(m[1:2] > 0.75))
  expect_true(all(abs(m[3:5] - 0.5) < 0.06))
})

test_that("label null is calibrated for a correlated Pan_F_TBRS module and a single-gene control", {
  null_p <- function(sig, i) {
    ds <- catalog_cohort(sig$genes, delta = 0, n = 40L, rho = 0.6)
    y <- as.integer(ds$sample_meta$response_label == "CR")
    # Only the module and the background genes are needed here
    keep <- rownames(ds$expr) %in% sig$genes | grepl("^BG", rownames(ds$expr))
    null_permutation_test(
      ds$expr[keep, ], y,
      n_genes = length(sig$genes), exclude_genes = sig$genes, signature_genes = sig$genes,
      method = "zscore", direction = normalize_roc_direction(sig$direction),
      n_perm = 99L, seed = i, min_genes = sig$min_genes
    )$null_p_label
  }
  for (nm in c("Pan_F_TBRS", "PosCtrl_CD8A")) {
    p <- withr::with_seed(4104L, vapply(seq_len(200L), function(i) null_p(ext[[nm]], i), numeric(1)))
    rate <- mean(p <= 0.05)
    expect_gte(rate, 0.01)
    expect_lte(rate, 0.10)
    expect_lt(abs(mean(p) - 0.5), 0.08)
  }
})
