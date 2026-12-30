# Synthetic full-coverage cohort for extended-catalog signatures.
#
# Every catalog gene is present. Genes of `module` share a latent factor
# (pairwise correlation `rho`) that is shifted by `delta` SD in responders;
# all other genes are independent noise.
catalog_cohort <- function(module, delta = 0, n = 80L, rho = 0.5) {
  y <- rep(c(1L, 0L), each = n / 2L)
  sigs <- get_builtin_signatures(catalog = "extended")
  genes <- unique(c(unlist(lapply(sigs, `[[`, "genes"), use.names = FALSE), paste0("BG", 1:300)))
  expr <- matrix(stats::rnorm(length(genes) * n), length(genes), n)
  dimnames(expr) <- list(genes, sprintf("S%03d", seq_len(n)))
  latent <- stats::rnorm(n) + delta * y
  hit <- genes %in% module
  expr[hit, ] <- sqrt(rho) * matrix(latent, sum(hit), n, byrow = TRUE) +
    sqrt(1 - rho) * expr[hit, ]
  list(
    expr = expr + 8,
    sample_meta = data.frame(
      sample_id = colnames(expr), response_label = ifelse(y == 1L, "CR", "PD")
    ),
    info = list(scale = "log2", normalization = "synthetic", endpoint_type = "RECIST")
  )
}
