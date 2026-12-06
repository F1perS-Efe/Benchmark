# Full-transcriptome release artifacts

The packaged `datasets_ici` object is a **demo gene subset** (~2,800 genes) kept under the CRAN/Bioconductor size budget. Full protein-coding backgrounds (~16,000–19,500 genes) are built here and hosted **outside** the package (Zenodo preferred).

## Prerequisites

- R >= 4.2 with packages: `yaml`, `digest`, `withr`, `readxl` (plus `jsonlite` once to cache cBioPortal clinical CSV)
- Network access on the first run (GEO / GitHub / NCBI / ENA / cBioPortal / Liulab Gide.rda)
- Existing `data/datasets_ici.rda` (integrity check against packaged sample IDs)

### Packaged OS/PFS (Faz 1)

`Rscript data-raw/prepare_ici_datasets.R` joins real OS(/PFS) into `datasets_ici` `sample_meta` (months; event `1`/`0`). See `PROVENANCE.md` and `ici_survival_summary.csv`. Do not invent missing times.

## Build

From the package root:

```r
Rscript data-raw/build_full_cohorts.R
```

Outputs (gitignored `*.rds`):

| Path | Purpose |
|------|---------|
| `data-raw/release_artifacts/*_full_transcriptome.rds` | One validated cohort object each |
| `data-raw/release_artifacts/release_manifest.yml` | File sizes, `n_genes`, MD5, SHA256 |
| `data-raw/release_artifacts/cohort_registry_full_blocks.yml` | Paste-ready `full_transcriptome` YAML |

The script **refuses to publish** if:

- `sample_id` / `response_label` differ from packaged `datasets_ici`
- packaged subset genes are missing from the full matrix
- `n_genes` is outside `[15000, 20500]` (NCBI protein-coding filter applied)

## Publish to Zenodo (primary)

1. Create a Zenodo deposit (or new version of an existing deposit).
2. Upload the four `*_full_transcriptome.rds` files.
3. Publish to obtain a **DOI** and per-file download URLs.
4. Copy MD5/SHA256 from `release_manifest.yml` into
   [`inst/extdata/cohort_registry.yml`](../inst/extdata/cohort_registry.yml)
   under each cohort’s `full_transcriptome:` block (`url`, `doi`, `md5`, `sha256`, `n_genes`).
5. Bump package docs/`NEWS.md` if the public URLs change.

Optional mirror: attach the same files to a GitHub Release and keep Zenodo as the canonical DOI.

## End-user install after publish

```r
# Once registry URLs/checksums are filled:
SigBenchR::fetch_all_cohorts()
ds <- SigBenchR::load_cohort("hugo_2016", prefer_full = TRUE)
```

Offline / hospital servers: copy verified `.rds` files into
`sigbenchr_cache_dir()` (or set `SIGBENCHR_CACHE_DIR`) using the
`{cohort_id}_full_transcriptome.rds` naming scheme; checksums must still match
the registry.

## Known source gene gaps

`van_allen_2015` TPM (`TPM_RSEM_VAScience2015.txt` via Ensembl→HGNC collapse) **does not contain** `CCL3`, `CCL4`, `CCL5`, or `CCL18`. The build refuses to invent rows; `finalize_full_dataset()` records `info$missing_signature_genes_from_source` and emits a warning. Consequences:

- `T_Cell_Inflamed_GEP` runs with 17/18 genes (missing `CCL5`)
- `Chemokine_12` coverage ≈ 66.7% → excluded from coverage-gated meta-analysis

Re-build after expanding `must_keep` still cannot restore genes absent from the public TPM file; fix requires a different Van Allen expression release with those symbols.

## What this pipeline never does

- Add synthetic or random gene rows to real ICI cohorts
- Filter to top-variable or immune-only genes
- Ship full matrices inside `data/` or `inst/extdata/`
