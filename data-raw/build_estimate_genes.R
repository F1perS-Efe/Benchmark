# Build inst/extdata/estimate_genes.tsv: ESTIMATE stromal / immune gene sets and
# the common-gene universe (Yoshihara et al. 2013, doi:10.1038/ncomms3612).
#
# Source: CRAN package tidyestimate 1.1.1 (GPL >= 2), pinned commit below.
# Usage: Rscript data-raw/build_estimate_genes.R <dir with the two .rda files>
#
#   base <- "https://raw.githubusercontent.com/cran/tidyestimate/"
#   sha  <- "2b67ce554714c972c38307d8eda5f42d1b5cbe78"
#   files: data/gene_sets.rda, data/common_genes.rda
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
expected_md5 <- c(
  gene_sets.rda = "f973cff7235784e6c41bf5a9369e187b",
  common_genes.rda = "e9dc4fd3723211d2f48ecc6c70d7ee20"
)
paths <- file.path(args[1], names(expected_md5))
stopifnot(identical(unname(tools::md5sum(paths)), unname(expected_md5)))

env <- new.env()
for (p in paths) load(p, envir = env)
stromal <- toupper(env$gene_sets$stromal_signature)
immune <- toupper(env$gene_sets$immune_signature)
common <- sort(unique(toupper(env$common_genes$hgnc_symbol)), method = "radix")
stopifnot(
  length(unique(stromal)) == 141L, length(unique(immune)) == 141L,
  length(intersect(stromal, immune)) == 0L,
  length(common) == 10391L, all(c(stromal, immune) %in% common),
  all(grepl("^[ -~]+$", common))
)
out <- data.frame(
  symbol = common,
  set = ifelse(common %in% stromal, "stromal", ifelse(common %in% immune, "immune", "common"))
)
utils::write.table(
  out, file.path("inst", "extdata", "estimate_genes.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
