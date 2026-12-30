# Synthetic cohorts whose expression carries a known tumor-purity gradient.
#
# ESTIMATE genes fall as latent purity rises; other common genes are flat.
# Signature genes (SIGG*) are not ESTIMATE genes, so they never enter the
# purity score and can be built from it afterwards.
purity_background <- function(n, latent = stats::rnorm(n), n_other = 500L, noise = 1) {
  lists <- .estimate_gene_lists()
  sets <- c(lists$stromal, lists$immune)
  other <- setdiff(lists$common, sets)[seq_len(n_other)]
  genes <- c(sets, other)
  slope <- c(rep(-0.8, length(sets)), rep(0, n_other))
  base <- stats::runif(length(genes), 2, 12)
  m <- base + outer(slope, latent) +
    matrix(stats::rnorm(length(genes) * n, sd = noise), length(genes))
  dimnames(m) <- list(genes, sprintf("S%03d", seq_len(n)))
  m
}

purity_dataset <- function(expr, y) {
  list(
    expr = expr,
    sample_meta = data.frame(
      sample_id = colnames(expr),
      response_label = ifelse(y == 1L, "CR", "PD"),
      stringsAsFactors = FALSE
    ),
    info = list(scale = "log2", normalization = "synthetic", endpoint_type = "RECIST")
  )
}

add_signature_genes <- function(expr, signal, k = 6L, noise = 0.7) {
  s <- t(vapply(seq_len(k), function(i) {
    6 + signal + stats::rnorm(length(signal), sd = noise)
  }, numeric(length(signal))))
  rownames(s) <- paste0("SIGG", seq_len(k))
  rbind(expr, s)
}

purity_sig <- function(direction = "<", k = 6L) {
  list(genes = paste0("SIGG", seq_len(k)), direction = direction)
}

measured_purity_z <- function(expr) {
  as.numeric(scale(estimate_tumor_purity(expr)$scores$purity_score))
}
