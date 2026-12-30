# Build the extended signature catalog gene lists:
#   inst/extdata/signature_catalog.tsv        (signature, symbol, source_symbol)
#   tests/testthat/fixtures/catalog_hgnc.tsv  (symbol, hgnc_id)
#
# Usage: Rscript data-raw/build_signature_catalog.R <dir with the files below>
#
#   IMvigor210CoreBiologies_1.0.1.tar.gz  research-pub.gene.com/IMvigor210CoreBiologies
#   h.all.v2026.1.Hs.symbols.gmt          data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/
#   TLS_Cabrita.csv                       raw.githubusercontent.com/bhklab/SignatureSets/
#                                         ed57eb0555e6ea91fada846bbec10b8409ca198f/data-raw/IO/
#   hgnc_complete_set_2026-12-04.tsv      storage.googleapis.com/public-download-files/hgnc/
#                                         archive/archive/monthly/tsv/
#
# Lists typed below were copied from the open-access full text of the cited paper.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
expected_md5 <- c(
  "IMvigor210CoreBiologies_1.0.1.tar.gz" = "347b390baf2f375f383726fa1157db29",
  "h.all.v2026.1.Hs.symbols.gmt" = "367eec875967c2cfbf664a1a065b7b8d",
  "TLS_Cabrita.csv" = "485981b0342673e9b7278a21f50286ac",
  "hgnc_complete_set_2026-12-04.tsv" = "0cc5cba9e6e5de5b39050d18dbf10827"
)
paths <- stats::setNames(file.path(args[1], names(expected_md5)), names(expected_md5))
stopifnot(identical(unname(tools::md5sum(paths)), unname(expected_md5)))

sp <- function(x) strsplit(trimws(x), "\\s+")[[1]]

# Mariathasan 2018: objects shipped by the authors ("gene19" is pan-F-TBRS)
tmp <- tempfile("imvigor")
dir.create(tmp)
member <- "IMvigor210CoreBiologies/data/human_gene_signatures.RData"
utils::untar(paths[[1]], files = member, exdir = tmp)
env <- new.env()
load(file.path(tmp, member), envir = env)
imv <- env$human_gene_signatures

gmt <- strsplit(readLines(paths[["h.all.v2026.1.Hs.symbols.gmt"]]), "\t", fixed = TRUE)
names(gmt) <- vapply(gmt, `[[`, character(1), 1L)
hallmark <- function(id) gmt[[id]][-(1:2)]

src <- list(
  CD8_Teff_Mariathasan = imv[["CD 8 T effector"]],
  # McDermott 2018, Methods, "Gene signatures were defined as follows"
  Teff_McDermott = sp("CD8A EOMES PRF1 IFNG CD274"),
  TLS_Cabrita = utils::read.csv(paths[["TLS_Cabrita.csv"]])$gene_name,
  # Budczies 2021, Methods (MS4A1 is misprinted there as "MA4A1")
  Bcell_Budczies = sp("BLK CD19 FCRL2 MS4A1 TNFRSF17 TCL1A SPIB PNOC"),
  # Danaher 2017, table of selected marker genes
  Cytotoxic_Danaher = sp("PRF1 GZMA GZMB NKG7 GZMH KLRK1 KLRB1 KLRD1 CTSW GNLY"),
  Exhausted_CD8_Danaher = sp("LAG3 CD244 EOMES PTGER4"),
  NK_Danaher = sp("XCL1 XCL2 NCR1"),
  NK_CD56dim_Danaher = sp("KIR2DL3 KIR3DL1 KIR3DL2 IL21R"),
  # Liu 2019, Methods, ssGSEA gene sets
  MHC_I_Liu = sp("HLA-A HLA-B HLA-C HLA-E HLA-F TAP1 TAP2 B2M"),
  MHC_II_Liu = sp(paste(
    "HLA-DMA HLA-DMB HLA-DOA HLA-DOB HLA-DPA1 HLA-DPB1 HLA-DQA1 HLA-DQA2",
    "HLA-DQB1 HLA-DQB2 HLA-DRA HLA-DRB1 HLA-DRB5"
  )),
  Pan_F_TBRS = imv[["gene19"]],
  Hallmark_EMT = hallmark("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"),
  # McDermott 2018, Methods (IL6 is printed as "IL-6")
  Myeloid_Inflammation_McDermott = sp("IL6 CXCL1 CXCL2 CXCL3 CXCL8 PTGS2"),
  Angiogenesis_McDermott = sp("VEGFA KDR ESM1 PECAM1 ANGPTL4 CD34"),
  Hallmark_Hypoxia = hallmark("HALLMARK_HYPOXIA"),
  PosCtrl_CD8A = "CD8A",
  PosCtrl_CXCL9 = "CXCL9"
)
expected_n <- c(8L, 5L, 9L, 8L, 10L, 4L, 3L, 4L, 8L, 13L, 19L, 200L, 6L, 6L, 200L, 1L, 1L)
stopifnot(identical(unname(lengths(src)), expected_n))

# Update previous symbols to the current HGNC symbol; anything else is an error
hgnc <- utils::read.delim(
  paths[["hgnc_complete_set_2026-12-04.tsv"]], colClasses = "character", quote = "", comment.char = ""
)
hgnc <- hgnc[hgnc$status == "Approved", ]
prev <- strsplit(hgnc$prev_symbol, "|", fixed = TRUE)
prev_map <- data.frame(old = unlist(prev), new = rep(hgnc$symbol, lengths(prev)))
to_current <- function(s) {
  if (s %in% hgnc$symbol) return(s)
  hit <- unique(prev_map$new[prev_map$old == s])
  if (length(hit) != 1L) stop("Cannot resolve symbol to HGNC: ", s)
  hit
}
out <- do.call(rbind, lapply(names(src), function(nm) {
  g <- as.character(src[[nm]])
  data.frame(signature = nm, symbol = vapply(g, to_current, character(1)), source_symbol = g)
}))
stopifnot(
  !anyDuplicated(out[c("signature", "symbol")]),
  all(grepl("^[A-Za-z0-9-]+$", unlist(out)) | grepl("_", unlist(out), fixed = TRUE))
)
renamed <- out[out$symbol != out$source_symbol, ]
print(renamed, row.names = FALSE)

write_tsv <- function(x, path) {
  utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
}
write_tsv(out, file.path("inst", "extdata", "signature_catalog.tsv"))
sym <- sort(unique(out$symbol), method = "radix")
fix_dir <- file.path("tests", "testthat", "fixtures")
dir.create(fix_dir, showWarnings = FALSE)
write_tsv(
  data.frame(symbol = sym, hgnc_id = hgnc$hgnc_id[match(sym, hgnc$symbol)]),
  file.path(fix_dir, "catalog_hgnc.tsv")
)
