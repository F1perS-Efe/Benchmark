.extended_catalog_cache <- new.env(parent = emptyenv())

#' Gene lists of the extended catalog
#'
#' Built by `data-raw/build_signature_catalog.R`. `source_symbol` keeps the
#' symbol printed in the source when HGNC has since renamed the gene.
#'
#' @return Named list of character vectors.
#' @noRd
.extended_gene_lists <- function() {
  if (is.null(.extended_catalog_cache$genes)) {
    path <- system.file("extdata", "signature_catalog.tsv", package = "SigBenchR")
    if (!nzchar(path)) {
      stop("Signature catalog not found (extdata/signature_catalog.tsv).", call. = FALSE)
    }
    tab <- utils::read.delim(
      path, colClasses = "character", quote = "", comment.char = "", na.strings = ""
    )
    .extended_catalog_cache$genes <- split(
      tab$symbol, factor(tab$signature, levels = unique(tab$signature))
    )
  }
  .extended_catalog_cache$genes
}

#' Signatures and positive controls added by `catalog = "extended"`
#'
#' @noRd
.extended_signatures <- function() {
  genes <- .extended_gene_lists()
  sig <- function(name, ..., category = "literature_ici", min_genes = 3L) {
    .make_builtin_sig(
      signature_name = name, genes = genes[[name]], category = category,
      min_genes = min_genes, ...
    )
  }

  mariathasan <- "Mariathasan S, Turley SJ, Nickles D, et al. TGF-beta attenuates tumour response to PD-L1 blockade by contributing to exclusion of T cells. Nature. 2018;554(7693):544-548."
  mcdermott <- "McDermott DF, Huseni MA, Atkins MB, et al. Clinical activity and molecular correlates of response to atezolizumab alone or in combination with bevacizumab versus sunitinib in renal cell carcinoma. Nat Med. 2018;24(6):749-757."
  danaher <- "Danaher P, Warren S, Dennis L, et al. Gene expression markers of Tumor Infiltrating Leukocytes. J Immunother Cancer. 2017;5:18."
  liu <- "Liu D, Schilling B, Liu D, et al. Integrative molecular and clinical modeling of clinical outcomes to PD1 blockade in patients with metastatic melanoma. Nat Med. 2019;25(12):1916-1927."
  hallmark <- "Liberzon A, Birger C, Thorvaldsdottir H, et al. The Molecular Signatures Database (MSigDB) hallmark gene set collection. Cell Syst. 2015;1(6):417-425."
  danaher_limit <- "Cell-type marker panel selected by co-expression in TCGA, not trained on treatment outcome; the direction assumes that higher infiltration favours response."
  liu_limit <- "The authors evaluated this set in liu_2019, which is therefore flagged as non-independent."

  out <- list(
    sig(
      "CD8_Teff_Mariathasan",
      direction = "positive", derived_from = "imvigor210_2018",
      biological_category = "t_effector", direction_evidence = "published",
      biological_interpretation = "CD8 T-effector activity with IFN-gamma-induced chemokines",
      original_reference = mariathasan, doi = "10.1038/nature25501", pmid = "29443960",
      known_limitations = "Association with response was reported in imvigor210_2018, which is flagged as non-independent. The authors scored it by principal component analysis, not by a gene average. Nearly collinear with other cytotoxic and IFN-gamma signatures."
    ),
    sig(
      "Teff_McDermott",
      direction = "positive",
      biological_category = "t_effector", direction_evidence = "published",
      biological_interpretation = "T-effector and IFN-gamma signature from the IMmotion150 renal cell carcinoma trial",
      original_reference = mcdermott, doi = "10.1038/s41591-018-0053-3", pmid = "29867230",
      known_limitations = "Defined in renal cell carcinoma treated with atezolizumab with or without bevacizumab; includes CD274, so it is not independent of PD-L1 expression."
    ),
    sig(
      "TLS_Cabrita",
      direction = "positive",
      biological_category = "tls", direction_evidence = "published",
      biological_interpretation = "Tertiary lymphoid structure signature derived in melanoma",
      original_reference = "Cabrita R, Lauss M, Sanna A, et al. Tertiary lymphoid structures improve immunotherapy and survival in melanoma. Nature. 2020;577(7791):561-565.",
      doi = "10.1038/s41586-019-1914-8", pmid = "31942071",
      known_limitations = "EIF1AY is on chromosome Y, so scores depend on patient sex. The gene list was checked against secondary publications because the article is not open access. The authors evaluated it in published melanoma checkpoint-inhibitor cohorts, so results in those cohorts are not a new validation."
    ),
    sig(
      "Bcell_Budczies",
      direction = "positive",
      biological_category = "b_cell", direction_evidence = "published",
      biological_interpretation = "B-cell marker expression",
      original_reference = "Budczies J, Kirchner M, Kluck K, et al. A gene expression signature associated with B cells predicts benefit from immune checkpoint blockade in lung adenocarcinoma. Oncoimmunology. 2021;10(1):1860586.",
      doi = "10.1080/2162402X.2020.1860586", pmid = "33520406",
      known_limitations = "Outcome association reported in lung adenocarcinoma. The article misprints MS4A1 as MA4A1. Marker expression is low in tumors with few B cells."
    ),
    sig(
      "Cytotoxic_Danaher",
      direction = "positive",
      biological_category = "cytotoxic", direction_evidence = "mechanistic",
      biological_interpretation = "Cytotoxic cell abundance (T and NK cells)",
      original_reference = danaher, doi = "10.1186/s40425-017-0215-8", pmid = "28239471",
      known_limitations = danaher_limit
    ),
    sig(
      "Exhausted_CD8_Danaher",
      direction = "positive",
      biological_category = "t_exhaustion", direction_evidence = "mechanistic",
      biological_interpretation = "Exhausted CD8 T-cell marker expression",
      original_reference = danaher, doi = "10.1186/s40425-017-0215-8", pmid = "28239471",
      known_limitations = paste(danaher_limit, "In bulk RNA it mostly tracks total CD8 infiltration and cannot separate exhausted from active T cells.")
    ),
    sig(
      "NK_Danaher",
      direction = "positive",
      biological_category = "nk_cell", direction_evidence = "mechanistic",
      biological_interpretation = "NK cell marker expression",
      original_reference = danaher, doi = "10.1186/s40425-017-0215-8", pmid = "28239471",
      known_limitations = paste(danaher_limit, "XCL1 and XCL2 are also expressed by activated CD8 T cells.")
    ),
    sig(
      "NK_CD56dim_Danaher",
      direction = "positive",
      biological_category = "nk_cell", direction_evidence = "mechanistic",
      biological_interpretation = "CD56dim NK cell marker expression",
      original_reference = danaher, doi = "10.1186/s40425-017-0215-8", pmid = "28239471",
      known_limitations = paste(danaher_limit, "KIR genes are polymorphic, present in variable copy number and expressed at low levels, so short-read quantification is noisy.")
    ),
    sig(
      "MHC_I_Liu",
      direction = "positive", derived_from = "liu_2019",
      biological_category = "mhc_class_i", direction_evidence = "published",
      biological_interpretation = "MHC class I antigen presentation",
      original_reference = liu, doi = "10.1038/s41591-019-0654-5", pmid = "31792460",
      known_limitations = paste(liu_limit, "Its genes only trended higher in responders. HLA genes are polymorphic; expression does not reveal loss of heterozygosity or B2M mutation.")
    ),
    sig(
      "MHC_II_Liu",
      direction = "positive", derived_from = "liu_2019",
      biological_category = "mhc_class_ii", direction_evidence = "published_conditional",
      biological_interpretation = "MHC class II antigen presentation",
      original_reference = liu, doi = "10.1038/s41591-019-0654-5", pmid = "31792460",
      known_limitations = paste(liu_limit, "Higher scores in responders were seen after prior ipilimumab, not in ipilimumab-naive patients, and were not significant in the validation cohort. Bulk expression mixes tumor cells and professional antigen-presenting cells.")
    ),
    sig(
      "Pan_F_TBRS",
      direction = "negative", derived_from = "imvigor210_2018",
      biological_category = "tgfb_stroma", direction_evidence = "published_conditional",
      biological_interpretation = "Pan-fibroblast TGF-beta response signature",
      original_reference = mariathasan, doi = "10.1038/nature25501", pmid = "29443960",
      known_limitations = "Association with non-response was reported only in immune-excluded tumors of imvigor210_2018, which is flagged as non-independent; a cohort-wide AUC near 0.5 does not contradict it. The authors scored it by principal component analysis. CCN2 (printed as CTGF) and RFLNB (printed as FAM101B) are absent from several cohort matrices."
    ),
    sig(
      "Hallmark_EMT",
      direction = "negative",
      biological_category = "emt_stroma", direction_evidence = "published_conditional",
      biological_interpretation = "Epithelial-mesenchymal transition and stromal program (MSigDB M5930)",
      original_reference = paste(hallmark, "Checkpoint-inhibitor context: Wang L, Saci A, Szabo PM, et al. Nat Commun. 2018;9:3503."),
      doi = "10.1016/j.cels.2015.12.004; 10.1038/s41467-018-05992-x", pmid = "26771021",
      known_limitations = "Wang et al. reported worse outcome only in tumors with high CD8 infiltration, not for the signature alone. In bulk tissue the signal comes largely from stromal cells and is strongly correlated with Pan_F_TBRS."
    ),
    sig(
      "Myeloid_Inflammation_McDermott",
      direction = "negative",
      biological_category = "myeloid_inflammation", direction_evidence = "published",
      biological_interpretation = "Myeloid inflammation (IL6, CXCR2 ligands, PTGS2)",
      original_reference = mcdermott, doi = "10.1038/s41591-018-0053-3", pmid = "29867230",
      known_limitations = "Reported for progression-free survival on atezolizumab monotherapy in renal cell carcinoma, not for objective response. Several genes are also expressed by tumor cells."
    ),
    sig(
      "Angiogenesis_McDermott",
      direction = "negative",
      biological_category = "angiogenesis", direction_evidence = "mechanistic",
      biological_interpretation = "Angiogenesis signature from the IMmotion150 renal cell carcinoma trial",
      original_reference = mcdermott, doi = "10.1038/s41591-018-0053-3", pmid = "29867230",
      known_limitations = "The source links this signature to benefit from sunitinib, not to checkpoint-inhibitor resistance; the negative direction is a biological hypothesis. PECAM1 is absent from some cohort matrices."
    ),
    sig(
      "Hallmark_Hypoxia",
      direction = "negative",
      biological_category = "hypoxia", direction_evidence = "mechanistic",
      biological_interpretation = "Hypoxia response program (MSigDB M5891)",
      original_reference = hallmark, doi = "10.1016/j.cels.2015.12.004", pmid = "26771021",
      known_limitations = "General hypoxia program, not derived from treated patients; the negative direction is a biological hypothesis. Overlaps with glycolysis."
    ),
    sig(
      "PosCtrl_CD8A",
      direction = "positive", category = "positive_control", min_genes = 1L,
      biological_category = "positive_control", direction_evidence = "control",
      biological_interpretation = "Single-gene CD8 T-cell marker used as a positive control",
      original_reference = danaher, doi = "10.1186/s40425-017-0215-8", pmid = "28239471",
      known_limitations = "Positive control for a known immune axis, not an upper bound on AUC. If it shows no signal in a cohort, near-chance results of other signatures there are not informative. A single gene has no inter-gene correlation (rho_bar is NA)."
    ),
    sig(
      "PosCtrl_CXCL9",
      direction = "positive", category = "positive_control", min_genes = 1L,
      biological_category = "positive_control", direction_evidence = "control",
      biological_interpretation = "Single-gene IFN-gamma-induced chemokine used as a positive control",
      original_reference = "Litchfield K, Reading JL, Puttick C, et al. Meta-analysis of tumor- and T cell-intrinsic mechanisms of sensitization to checkpoint inhibition. Cell. 2021;184(3):596-614.",
      doi = "10.1016/j.cell.2021.01.002", pmid = "33508232",
      known_limitations = "Positive control for a known immune axis, not an upper bound on AUC. The supporting meta-analysis may include cohorts also used here, so agreement is not independent validation. CXCL9 is a member of several signatures. rho_bar is NA for a single gene."
    )
  )
  stats::setNames(out, vapply(out, `[[`, character(1), "signature_name"))
}
