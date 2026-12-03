## Stamp builtin_demo_subset metadata onto datasets_ici without touching expr.
## Run from package root:
##   Rscript data-raw/stamp_subset_metadata.R

root <- if (file.exists("DESCRIPTION")) {
  normalizePath(".", mustWork = TRUE)
} else {
  stop("Run from the SigBenchR package root.", call. = FALSE)
}

rda_path <- file.path(root, "data", "datasets_ici.rda")
if (!file.exists(rda_path)) {
  stop("Missing data/datasets_ici.rda", call. = FALSE)
}

e <- new.env(parent = emptyenv())
load(rda_path, envir = e)
datasets_ici <- e$datasets_ici

for (nm in names(datasets_ici)) {
  ds <- datasets_ici[[nm]]
  n_genes <- as.integer(nrow(ds$expr))
  ds$info$is_subset <- TRUE
  ds$info$n_genes <- n_genes
  ds$info$gene_universe <- "builtin_demo_subset"
  if (is.null(ds$info$n_genes_packaged)) {
    ds$info$n_genes_packaged <- n_genes
  }
  datasets_ici[[nm]] <- ds
  message(nm, ": is_subset=TRUE, n_genes=", n_genes, ", gene_universe=builtin_demo_subset")
}

if (requireNamespace("usethis", quietly = TRUE)) {
  usethis::use_data(datasets_ici, overwrite = TRUE, compress = "xz")
} else {
  save(
    datasets_ici,
    file = rda_path,
    compress = "xz"
  )
  message("Wrote ", rda_path, " via save(..., compress = \"xz\")")
}
