# SigBenchR Independent Audit — v0.5.2

Date: 2026-12-30. Commit audited: `d1ec41d`.
Environment: R 4.3.3 (Ubuntu 24.04), all `Imports` + test-relevant `Suggests` installed.
`babelgene`, `homologene` and `SummarizedExperiment` were absent; tests depending on
them skipped cleanly. Zenodo fetch and MD5 verification were exercised for `hugo_2016`.

## Summary

| Run | PASS | FAIL | ERROR |
|---|---:|---:|---:|
| `LC_CTYPE=POSIX`, before fix | 1823 | 12 | **58** |
| `LANG=C.UTF-8`, before fix | 2125 | 1 | 0 |
| `LC_CTYPE=POSIX`, after fix | **2136** | 1 | **0** |

The single remaining FAIL is environmental: `test-faz9-package-hygiene.R` compares
`Config/roxygen2/version` (8.1.1) against the installed roxygen2 (7.3.1 in this
container). Not a defect.

Three findings follow. Finding 1 is a shipped defect and is fixed in this commit.
Findings 2 and 3 are open and require design decisions.

---

## Finding 1 — Non-ASCII bytes made shipped YAML locale-dependent (FIXED)

`yaml::read_yaml()` mis-handles non-ASCII bytes when `LC_CTYPE` is not UTF-8.
Three shipped YAML files each contained an em-dash (U+2014), producing **three
distinct failure modes**:

| File | Byte position | Failure mode | Visible? |
|---|---|---|---|
| `interpretation_rules.yml` L184 | inside a double-quoted scalar | hard scanner error | yes — 58 cascading errors |
| `cohort_registry_template_nsclc.yml` L1 | leading comment | parses to an **empty document** | **no** |
| `cohort_registry.yml` L308 | plain multi-line scalar | scalar **silently truncated** | **no** |

The hard error cascades through `load_interpretation_rules()` into
`build_report_model()`, `build_reproducibility_manifest()`,
`format_methods_paragraph()`, verdict cards, the HTML report, the publication
bundle and the Shiny report tab — i.e. the entire reporting layer.

The two silent modes are more serious than the loud one. Measured on
`cohort_registry.yml`:

```
liu_2019$note   LANG=C.UTF-8 : 157 characters
liu_2019$note   LC_CTYPE=C   :  95 characters
```

The truncated 62 characters are `"zero string overlap does not prove zero
biological overlap"` — the provenance caveat about possible patient overlap
between `liu_2019` and `van_allen_2015`. Under a C locale that scientific
warning silently disappears from the registry and from every manifest and
publication bundle built from it. No condition is raised.

This matters beyond tidiness: C is the default `LC_CTYPE` in minimal Docker
images, cron jobs, systemd units and several CI runners.

**Fix applied in this commit**

- All non-ASCII replaced with ASCII in `R/`, `inst/`, `man/` and `NAMESPACE`:
  `—` → `--`, `–` → `-`, `→` → `->`. User-visible Shiny strings use `\uXXXX`
  escapes instead, so rendered output is byte-identical.
- `DESCRIPTION` is deliberately exempt: it declares `Encoding: UTF-8`, carries
  the author's name, and is not read by `yaml::read_yaml()`.
- New `tests/testthat/test-encoding-portability.R` asserts (a) no non-ASCII
  bytes in shipped files and (b) that all three YAML files parse *with full
  content* under `LC_CTYPE=C` — content assertions, because the silent modes
  raise nothing.
- New CI job `c-locale-tests` runs the suite under `LC_ALL=C`. The existing
  UTF-8 job structurally cannot detect any of this.

As a side effect this also clears the `non-ASCII strings` NOTE that blocks CRAN
submission. Note that `data-raw/ascii_fix.R` already existed in the repo — the
tooling was there, the character simply crept back in.

---

## Finding 2 — The random-gene null does not preserve co-expression structure (OPEN)

`null_permutation_test()` matches random draws to the signature on mean
expression (5 quantiles) and gene SD (3 tertiles), but not on **mean inter-gene
correlation (rho-bar)**. Published signatures are tightly co-expressed modules;
random sets drawn from matched expression/SD cells are not.

Measured on `hugo_2016`, observed rho-bar vs 500 matched random draws:

| Gene set | Observed rho-bar | Matched random (median) | 95th pct | Random draws below observed |
|---|---:|---:|---:|---:|
| `NegCtrl_Ribosomal` | **+0.581** | +0.041 | +0.223 | 500 / 500 |
| `T_Cell_Inflamed_GEP` | **+0.636** | +0.012 | +0.152 | 500 / 500 |

A roughly 14-fold gap, with no random draw approaching the observed value. The
null pool is therefore not structurally comparable to *any* real gene set —
signatures and negative controls alike. Because
`Var(mean) = (sigma^2 / k) * [1 + (k-1) * rho-bar]`, a set with rho-bar near
zero collapses toward a constant as k grows and cannot discriminate anything,
so the comparison is biased in favour of the observed signature.

The symptom is already visible in the shipped data. In `hugo_2016`, the only
signature with complete gene coverage in a default run is a negative control,
and it passes:

| Signature | Coverage | `coverage_status` | AUC | `null_p` |
|---|---|---|---:|---:|
| `NegCtrl_Ribosomal` | 10/10 (100%) | `ok` | 0.696 | **0.027 – 0.034** |
| `T_Cell_Inflamed_GEP` | 7/18 (39%) | `low_power` | 0.464 | 0.549 |

`null_p` for the control is stable across seeds 1 / 42 / 99 / 2026 at 2000
permutations (0.0275, 0.0335, 0.0320, 0.0340), so this is structural rather
than permutation noise. Ribosomal genes form a tight co-expression module —
exactly like a real signature — and the null contains nothing comparably tight.

`test-faz10-calibration-sim.R` (10.1) validates Type-I error on an i.i.d.
`rnorm` matrix, where rho-bar is ~0 for both the signature and the null. It
therefore cannot detect this bias by construction. None of the 2125 passing
assertions covers it.

**Correction (2026-12-30, Package 1)**

The variance argument above does not explain the bias on its own. AUC is
invariant to score scale, so a low-variance mean score is not pulled towards
0.5. In simulation (label-independent module, rho-bar 0.7, n = 40, k = 10, 500
runs), rejection rates at p <= 0.05 were:

| Background correlation | Competitive | Label permutation |
|---:|---:|---:|
| 0.0 | 0.054 | 0.044 |
| 0.1 | 0.184 | 0.060 |
| 0.3 | 0.284 | 0.042 |

The competitive null is inflated when *background* genes share a common factor:
random-set AUCs then cluster (SD 0.091 at 0.0, 0.042 at 0.3) and the null is too
narrow. Items 1 and 2 below are implemented; item 3 is still open, so the
competitive p-value itself is not corrected.

**Suggested direction**

1. Report observed rho-bar and the null draws' rho-bar per signature x cohort as
   a diagnostic column. Cheapest, and consistent with the package's existing
   honesty contract.
2. Add a **label-permutation (self-contained) null** alongside the current
   gene-resampling (competitive) null. These answer different questions —
   "is this association real?" vs "is this gene set special among gene sets?" —
   and reporting both, with an explicit flag where they disagree, is itself a
   contribution.
3. Add rho-bar as a third matching axis via rejection sampling, or stratify the
   pool by co-expression module. For a >=15,000-gene background, subsample the
   pool or chunk the correlation matrix rather than materialising it whole.

Prior art worth citing: Wu & Smyth, *NAR* 2012 (`camera`, variance inflation
from inter-gene correlation); Goeman & Bühlmann, *Bioinformatics* 2007
(competitive vs self-contained gene-set tests).

---

## Finding 3 — Bundled demo data reduces the flagship signature to a fraction of its genes (OPEN)

Running the README Quick Start verbatim:

| Cohort | `T_Cell_Inflamed_GEP` genes found | AUC | `null_p` |
|---|---|---:|---:|
| `van_allen_2015` | 4 / 18 (22%) | 0.643 | 0.025 |
| `gide_2019` | **5 / 18 (28%)** | **0.819** | **0.001** |
| `hugo_2016` | 7 / 18 (39%) | 0.464 | 0.549 |
| `riaz_2017` | 9 / 18 (50%) | 0.643 | 0.060 |

The README documents 17/18 with `CCL5` missing, but that describes the Zenodo
full-transcriptome layer, not what ships. `low_coverage = TRUE` and
`coverage_status = "low_power"` are set correctly, yet an AUC and a `null_p`
are still produced and still flow into pooled summaries. The most striking
number in the demo — `gide_2019`, AUC 0.819, `null_p` 0.001 — is computed from
5 of the signature's 18 genes.

Compounding this: in the bundled subset the negative controls usually resolve
to 0–2 genes and return `NA`, so the one safeguard that would surface Finding 2
is itself disabled by the subsetting.

**Suggested direction**

Below a coverage threshold (e.g. 70%), return `NA` for `null_p` with an
explicit reason rather than a flagged number. The flag is correct today, but a
first-time user reads the number, not the flag. Alternatively, ship a subset
chosen to retain full coverage for the built-in signatures and controls.

---

## Package 2 -- Tumor purity as a confounder (IMPLEMENTED, 2026-12-30)

The original audit did not cover purity. Immune signatures correlate negatively
with it, so an AUC can reflect tumor content. Added `estimate_tumor_purity()`,
`test_beyond_purity()` and a `Tumor_Purity` reference axis.

Checks behind the design, on the 7 cached full cohorts and 4 demo cohorts:

- The ESTIMATE score scales with the number of ranked genes. Without the
  10391-gene common universe the cosine purity falls to -0.61; with it, values
  lie in 0.19-0.99. Scores match the reference implementation to 5e-12.
- A value in [0, 1] is not evidence of validity: the demo subsets give 0.76-0.86
  from 6-16% coverage of the stromal or immune set. They now return `NA`.
- Median signature-purity Spearman correlation across cohorts is -0.70 to -0.80
  for the built-in immune signatures.

Open limitations:

1. **Residual confounding.** The test is calibrated for measured purity only.
   Simulated false-positive rate (n = 100, response driven by true purity): 2%
   when purity is measured exactly, 24% at reliability 0.80, 66% at 0.54. An
   errors-in-variables sensitivity analysis or DNA-based purity would address it.
2. **Suppression.** In `imvigor210_2018` and `gide_2019` immune-signature
   coefficients grow after adjustment although purity alone is uninformative,
   because estimated purity is minus (stromal + immune). The result is partly an
   immune-versus-stromal contrast. This is disclosed in the narrative and report.

Related defect, found here and **fixed** separately: the beyond-*infiltration*
card read `summary$adds_independent_value`, a column that does not exist, and
fell back to `min_lrt_p_adj_bh < 0.05` alone, ignoring effect direction and
delta-AUC. It now uses `n_independent`.

---

## Package 3 -- Extended catalog and positive controls (IMPLEMENTED, 2026-12-30)

`get_builtin_signatures(catalog = "extended")` adds 15 published signatures and
2 single-gene positive controls. The default panel is unchanged.

Measured on the 7 cached full cohorts (zscore):

- Coverage of every new signature is at least 83% in every cohort.
- **Redundancy.** For 26 signatures and controls the effective number of
  independent scores (participation ratio of the correlation matrix) is only 2.0
  to 3.9 per cohort. A larger panel makes the FDR family larger, not the evidence
  broader.
- **Positive controls are weak in absolute terms.** Pooled AUC is 0.59 for CD8A
  and 0.61 for CXCL9, against 0.48-0.52 for the negative controls. Neither
  exceeds 0.55 in `hugo_2016` or `braun_2020`, so near-chance results there are
  not informative.
- **Negative-direction signatures are near chance** (pooled AUC 0.47-0.53). Their
  directions are published or mechanistic and were not adjusted to the data. AUC
  was not used to select signatures.

Open limitations:

1. The published associations of `Pan_F_TBRS` and `Hallmark_EMT` are conditional
   on immune phenotype. The package has no interaction test for this.
2. `CCN2` and `RFLNB` are missing from several cohort matrices under both current
   and previous symbols, which suggests loss during matrix construction.
3. The `TLS_Cabrita` list was checked against secondary sources only.

The beyond-infiltration card also showed "Exploratory ... signal" for low EPV or
high VIF alone. This is **fixed**: it now requires `exploratory_independent`.

---

## Package 4 -- Cutoff transfer between cohorts (IMPLEMENTED, 2026-12-30)

Added `cross_cohort_transfer()` and `plot_threshold_transfer()`. AUC needs only
the ranking of samples to hold in a new cohort; a fixed cutoff also needs the
same score scale. Raw transfer needs scores on the absolute expression scale, so
the report, bundle and Shiny app use `method = "mean"` for this analysis.

Design checks (simulation, normal scores, AUC 0.80, 600 runs):

- The best cutoff of the test cohort itself is optimistic. With no signal at
  n = 40 its balanced accuracy (BA) is 0.59, and with two identically distributed
  cohorts the apparent drop exceeds 0.10 in 22% of runs. Flags therefore use a
  cross-validated reference, which is 0.50 without signal.
- Standardization has a cost. When the responder fraction differs (20% in
  training, 60% in test, n = 100), standardized BA is 0.69 and raw BA 0.71.

Measured on the 7 cached full cohorts (12 core signatures, `mean`, Youden):

- 312 pairs of non-control signatures have adequate coverage and independent
  cohorts. Only **44** have AUC of at least 0.60 in both cohorts.
- In those 44, the raw cutoff collapses (sensitivity or specificity at most 0.10)
  in **27** and the standardized cutoff in **0**. Median BA is 0.50 raw, 0.58
  standardized and 0.61 for the cross-validated reference; median AUC is 0.67.
- 15 of the 44 raw transfers are flagged. No negative-control pair is flagged.
- Standardization prevents collapse, but BA stays modest because AUC is modest.

Limitations:

1. **Few cohorts carry the result.** The 44 pairs come from four cohorts
   (`gide_2019`, `riaz_2017`, `van_allen_2015`, `imvigor210_2018`) and share
   cohorts and genes. Counts and medians are descriptive.
2. **Normalization and cohort are confounded.** All 44 pairs combine different
   normalizations, so the effect of units cannot be separated from other cohort
   differences. A matching label is no guarantee: from `riaz_2017` to
   `hugo_2016` (both FPKM) 7 of 8 raw cutoffs collapse, although `hugo_2016` has
   too little signal to judge the loss.
3. Cohorts can lack different signature genes, which also moves raw scores
   (`gene_set_match`). Restricting to shared genes would make the training cutoff
   depend on the test cohort, so it is reported and not corrected.
4. The bootstrap interval behind the flag does not include the uncertainty of the
   cross-validated reference.
5. Standardized transfer needs the whole test cohort and cannot score one patient.

**Open data finding: `braun_2020` scale.** The cohort is labelled log2, but its
expression values have median 31.3 and maximum 44.4, far above any log2(TPM + 1)
matrix. Its own metadata gives median 23.3 and maximum 68.3. The cause is unknown
and the data were not changed. All 88 raw transfers involving it collapse. This
does not affect the counts above: its best signature AUC is 0.58, so it enters
none of the 44 pairs, and leaving it out gives the same summary.

---

## Not defects

`R CMD check`-relevant structure, cohort cache integrity (including mocked
`file://` paths), ortholog policy, the two FDR families, PR-AUC tie and
small-class guards, Shiny immutable-snapshot wiring and `reproducibility_hash`
determinism all behave as documented. The negative controls, the `E3_NONE`
"insufficient evidence is not evidence of absence" wording, the pooled
heterogeneity guard and the `riaz_2017` ipilimumab-history caveat are stronger
disclosure practice than most published packages in this area.
