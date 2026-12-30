# ESTIMATE purity scores: agreement with the published algorithm, recovery of a
# known purity gradient, and honest failure on unsuitable input.

test_that("ESTIMATE gene lists are complete, also under a C locale", {
  check <- function(l) {
    expect_length(unique(l$stromal), 141L)
    expect_length(unique(l$immune), 141L)
    expect_length(unique(l$common), 10391L)
    expect_length(intersect(l$stromal, l$immune), 0L)
    expect_true(all(c(l$stromal, l$immune) %in% l$common))
    expect_true(all(c("DCN", "CD2") %in% l$common))
  }
  check(.estimate_gene_lists())
  old <- .estimate_gene_cache$lists
  on.exit(.estimate_gene_cache$lists <- old, add = TRUE)
  .estimate_gene_cache$lists <- NULL
  withr::with_locale(c(LC_CTYPE = "C"), check(.estimate_gene_lists()))
})

test_that("scores and purity match the reference ESTIMATE implementation", {
  # Frozen output of tidyestimate 1.1.1 estimate_score(is_affymetrix = TRUE)
  # on this deterministic matrix (contains many tied zeros).
  genes <- .estimate_gene_lists()$common
  m <- outer(seq_along(genes), 1:4, function(i, j) {
    pmax(0, ((i * 37) %% 101) / 10 +
           ((i * 7919 + j * 104729 + (i %% 97) * (j * 31)) %% 10007) / 2500 - 3)
  })
  dimnames(m) <- list(genes, paste0("S", 1:4))
  s <- estimate_tumor_purity(m)$scores
  expect_equal(
    s$stromal_score,
    c(598.067723377238, 539.409145740008, 544.776154799787, 771.594515806318),
    tolerance = 1e-10
  )
  expect_equal(
    s$immune_score,
    c(690.124458389130, 727.499979746276, 732.250549435947, 681.440969064762),
    tolerance = 1e-10
  )
  expect_equal(
    s$purity_affy_calibrated,
    c(0.700942029289782, 0.703166774312932, 0.702110025355879, 0.683480720521534),
    tolerance = 1e-10
  )
  expect_equal(s$purity_score, -s$estimate_score)
  # Genes outside the common universe must not change the score
  extra <- matrix(5, 3000, 4, dimnames = list(paste0("NOTCOMMON", 1:3000), colnames(m)))
  expect_equal(estimate_tumor_purity(rbind(extra, m))$scores, s)
})

test_that("a known purity gradient is recovered with the correct sign", {
  withr::local_seed(11)
  latent <- stats::rnorm(60)
  s <- estimate_tumor_purity(purity_background(60, latent))$scores
  expect_gt(stats::cor(s$purity_score, latent, method = "spearman"), 0.9)
  expect_lt(stats::cor(s$immune_score, latent, method = "spearman"), -0.8)
  expect_lt(stats::cor(s$stromal_score, latent, method = "spearman"), -0.8)
})

test_that("scoring is single-sample: other samples do not affect a score", {
  withr::local_seed(12)
  m <- purity_background(30)
  full <- estimate_tumor_purity(m)$scores
  part <- estimate_tumor_purity(m[, 1:10])$scores
  expect_identical(part$purity_score, full$purity_score[1:10])
})

test_that("Affymetrix-calibrated purity is withheld when it would mislead", {
  withr::local_seed(13)
  # Full set coverage but few common genes: relative score only
  res <- estimate_tumor_purity(purity_background(10))
  expect_identical(res$diagnostics$status, "ok")
  expect_true(all(is.finite(res$scores$purity_score)))
  expect_true(all(is.na(res$scores$purity_affy_calibrated)))
})

test_that("low coverage gives NA with a reason, partial coverage is flagged", {
  withr::local_seed(14)
  lists <- .estimate_gene_lists()
  m <- purity_background(12)
  drop_to <- function(frac) {
    k <- ceiling(141 * frac)
    m[!rownames(m) %in% lists$stromal[-seq_len(k)], ]
  }
  low <- estimate_tumor_purity(drop_to(0.10))
  expect_identical(low$diagnostics$status, "invalid")
  expect_match(low$diagnostics$reason, "coverage")
  expect_true(all(is.na(low$scores$purity_score)))

  part <- estimate_tumor_purity(drop_to(0.50))
  expect_identical(part$diagnostics$status, "low_power")
  expect_true(all(is.finite(part$scores$purity_score)))

  none <- estimate_tumor_purity(matrix(1:6, 3, dimnames = list(c("X1", "X2", "X3"), NULL)))
  expect_identical(none$diagnostics$status, "invalid")
  expect_error(estimate_tumor_purity(matrix(1:6, 3)), "row names")
})

test_that("gene-centred matrices are rejected, NA genes are dropped and counted", {
  withr::local_seed(15)
  m <- purity_background(20)
  z <- t(scale(t(m)))
  res <- estimate_tumor_purity(z)
  expect_identical(res$diagnostics$status, "invalid")
  expect_match(res$diagnostics$reason, "z-scored")

  m[1:3, 2] <- NA
  res_na <- estimate_tumor_purity(m)
  expect_identical(res_na$diagnostics$n_genes_dropped_na, 3L)
  expect_true(all(is.finite(res_na$scores$purity_score)))
})

test_that("bundled demo cohorts report insufficient coverage instead of a number", {
  data("datasets_ici", package = "SigBenchR", envir = environment())
  for (nm in names(datasets_ici)) {
    d <- estimate_tumor_purity(datasets_ici[[nm]]$expr)
    expect_identical(d$diagnostics$status, "invalid", info = nm)
    expect_true(all(is.na(d$scores$purity_score)), info = nm)
  }
})

test_that("purity AUC has a fixed orientation and handles a single class", {
  withr::local_seed(16)
  latent <- stats::rnorm(60)
  m <- purity_background(60, latent)
  y <- stats::setNames(as.integer(latent < 0), colnames(m))
  expect_lt(.cohort_purity(m, y)$auc, 0.1)
  expect_gt(.cohort_purity(m, 1L - y)$auc, 0.9)
  y[] <- 1L
  expect_true(is.na(.cohort_purity(m, y)$auc))
})
