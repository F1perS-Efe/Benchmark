# Contributing new ICI cohorts (registry-first)

SigBenchR keeps the CRAN tarball under 5 MB by shipping melanoma demo gene
panels only. Full protein-coding matrices live on Zenodo
(`10.5281/zenodo.24865363`, concept `10.5281/zenodo.24782799`) and are fetched into
`tools::R_user_dir("SigBenchR", "cache")`.

## Contract (do not break)

1. Core scoring never pools raw expression across cohorts.
2. Each cohort is `list(expr, sample_meta, info)` validated by
   `validate_dataset()`.
3. Registry YAML is the single discovery surface for cancer type, treatment,
   endpoint, checksums, and optional `full_transcriptome` remote metadata.
4. New cancer types (NSCLC, urothelial, RCC, …) are added as **registry
   entries + Zenodo artifacts**, not as bundled `.rda` in the package.

## Checklist for a new cohort

1. Build a validated `.rds` with `info$scale`, `info$normalization`,
   `info$is_subset = FALSE`, `info$gene_universe`, and RECIST/clinical labels.
2. Compute MD5 + SHA256; publish to Zenodo (or a local path for private data).
3. Add a YAML block (see `inst/extdata/cohort_registry_template_nsclc.yml`)
   with `cancer_type`, `treatment`, `endpoint_type`, and nested
   `full_transcriptome` URL/DOI/checksum fields.
4. Register locally with `register_cohort()` or merge into a custom registry
   path passed to `list_cohort_registry()` / `load_cohort()`.
5. Add a test that loads the registry entry (mocked `file://` URL is enough)
   and asserts `validate_dataset()` + gene-background classification.
6. Document provenance in `data-raw/PROVENANCE.md` (or your lab notebook) —
   never commit full matrices into the git tree.

## Minimal API path

```r
register_cohort(
  cohort_id = "my_nsclc_pd1",
  file_path = "path/to/cohort.rds",
  registry_path = "my_registry.yml",
  cancer_type = "NSCLC",
  treatment = "anti-PD1",
  endpoint_type = "RECIST"
)
ds <- load_registered_cohort("my_nsclc_pd1", registry_path = "my_registry.yml")
```

For remote full transcriptomes, populate `full_transcriptome` in YAML and use
`fetch_cohort()` / `load_cohort(prefer_full = TRUE)`.
