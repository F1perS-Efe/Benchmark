# Scenarios shared by test-null-index-equivalence.R and by the script that
# wrote fixtures/null_index_reference.rds from the name-based code (0.5.2).

.nie_matrix <- function() {
  withr::with_seed(11L, {
    y <- rep(c(1L, 0L), times = c(18L, 22L))
    mat <- matrix(
      stats::rnorm(300L * 40L, mean = 6), 300L,
      dimnames = list(paste0("G", 1:300), paste0("S", 1:40))
    )
    mat[1:8, ] <- mat[1:8, ] + rep(stats::rnorm(40L) + 0.6 * y, each = 8L)
    list(mat = mat, y = stats::setNames(y, colnames(mat)))
  })
}

.nie_null_cases <- function() {
  d <- .nie_matrix()
  na_mat <- d$mat
  na_mat[cbind(c(1, 50, 90, 200, 290), c(3, 7, 7, 20, 40))] <- NA
  dup_mat <- d$mat
  rownames(dup_mat)[c(120, 260)] <- c("G119", "G30")
  up <- paste0("G", 1:5)
  dn <- paste0("G", 6:8)
  w <- stats::setNames(c(0.5, 1, 0.2, 0.8, 0.4, -0.3, -0.9, -0.6), paste0("G", 1:8))
  run <- function(mat, ...) {
    suppressWarnings(null_permutation_test(
      mat = mat, response = d$y, n_perm = 60L, seed = 7L, ...
    ))
  }
  one <- function(mat, method, ...) {
    run(mat, method = method, n_genes = 5L, exclude_genes = up, signature_genes = up, ...)
  }
  two <- function(mat, method, ...) {
    run(mat, method = method, n_genes = 5L, n_genes_down = 3L, exclude_genes = c(up, dn),
        signature_genes = up, signature_genes_down = dn, ...)
  }
  list(
    mean_up = one(d$mat, "mean"), zscore_up = one(d$mat, "zscore"),
    median_up = one(d$mat, "median"), rank_up = one(d$mat, "rank"),
    ss_rank_up = one(d$mat, "ss_rank"),
    zscore_reverse = one(d$mat, "zscore", direction = ">"),
    mean_updown = two(d$mat, "mean"), zscore_updown = two(d$mat, "zscore"),
    ss_rank_updown = two(d$mat, "ss_rank"),
    mean_weighted = two(d$mat, "mean", weights = w),
    rank_weighted = two(d$mat, "rank", weights = w),
    zscore_na = two(na_mat, "zscore"), mean_na = one(na_mat, "mean"),
    mean_duplicates = two(dup_mat, "mean"), zscore_duplicates = one(dup_mat, "zscore"),
    mean_matched = two(d$mat, "mean", match_expression = TRUE),
    down_only = run(d$mat, method = "mean", n_genes = 0L, n_genes_down = 3L,
                    exclude_genes = dn, signature_genes_down = dn, observed_scores = -colMeans(d$mat[dn, ]))
  )
}

.nie_keep <- c("obs_auc", "null_aucs", "null_p", "null_p_label", "rho_bar_obs", "rho_bar_null", "match_failed", "pool_size")

.nie_beyond_cases <- function() {
  d <- .nie_matrix()
  ds <- list(A = list(
    expr = d$mat,
    sample_meta = data.frame(sample_id = colnames(d$mat), response_label = ifelse(d$y == 1L, "CR", "PD")),
    info = list(scale = "log2", normalization = "synthetic")
  ))
  sigs <- list(
    up = list(genes = paste0("G", 1:5)),
    updown = list(genes_up = paste0("G", 1:5), genes_down = c("G6", "G40")),
    weighted = list(weights = c(G1 = 0.5, G2 = 1, G9 = -0.4)),
    negative = list(genes = paste0("G", 1:5), direction = "negative")
  )
  out <- list()
  for (m in c("zscore", "rank", "mean")) {
    for (s in names(sigs)) {
      out[[paste(m, s)]] <- suppressWarnings(test_beyond_infiltration(
        ds, sigs[[s]], infiltration_genes = c("G7", "G8", "G20", "MISSING1"),
        method = m, n_repeats = 3L
      ))$per_cohort
    }
  }
  out
}
