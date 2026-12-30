# SigBenchR (development version)

* **Fix: platform-stable rank scores:** rank-method sample means are computed
  from integer rank sums, so equal theoretical scores stay tied on macOS and
  Linux. Weighted rank scores are rounded to 12 decimals to drop platform
  accumulator noise. Competitive null p-values are unchanged; a few rank AUCs
  move by one Mann-Whitney step where a tie was previously broken by rounding.

* **Fix: gray page after an update under a running app:** `run_app()` now reads
  the app once at launch. Before, replacing the package or editing `app.R` while
  the app was open combined the new page with the old R code, and each new
  session disconnected. A lost connection now shows an explanation.

* **Fast core run and optional stress tests in the app:** "Run Benchmark" now
  computes scores, ROC-AUC, PR-AUC, the heatmap and the summary cards only. The
  null and co-expression test, the purity and infiltration adjustment and the
  cutoff transfer are check boxes (off by default) and can also be started later
  from their own tab without repeating the benchmark; results and
  `reproducibility_hash` equal those of a single run with the test selected.
  "Run All Stress Tests (Publication Mode)" runs everything with at least
  1000 permutations, the PR-AUC bootstrap and the stable-disease policy check,
  which were the previous app defaults. Tests that were not run are labelled
  "Not run" and never shown as a pass. Exports still complete the infiltration,
  purity and transfer analyses, but do not start the null test.
* **Faster null models, identical results:** `null_permutation_test()` scores
  its draws in blocks with an exact rank-sum AUC, and `run_benchmark()` shares
  the cohort-level row statistics between signatures and methods. The app reuses
  prepared cohorts, ESTIMATE purity and cohort fingerprints within a session,
  keyed by data content. Package defaults and plain R calls are unchanged.

* **Shiny app and HTML report redesign (presentation only):** the app opens on
  a start page with cohorts grouped by cancer type, and the first results tab
  and the top of the report answer five questions in plain language (cohorts,
  signal, null models, confounding, cutoff transfer) with the tables one click
  away. Cohorts are grouped by cancer type with treatment and gene-background
  tags and one-click selections; signatures are searchable, grouped by role and
  have presets (`Core 9`, `Full 29`, `+ Controls`). New `build_question_summary()`
  and `status_tone()` produce the answers and badge tones from an existing report
  model. No statistic, default, rule or `reproducibility_hash` changes; a test
  that was not run or could not be evaluated is never shown as a pass.

* **Faster benchmark and on-demand deep analyses:** the random gene-set null and
  the repeated cross-validation look up genes once instead of in every draw or
  fold; results are identical for the same seed (`match_expression = TRUE`,
  `ss_rank` and duplicated gene names keep the previous path). In the app, "Run
  Benchmark" shows its current step and no longer waits for the
  beyond-infiltration, beyond-purity and cutoff-transfer analyses; "Run Deep
  Analyses" runs them once per input set, and exports always include them. A
  "Fast preview" option lowers only the number of null permutations and is
  labelled as a preview. The Cohort & Method Performance and Biological Depth
  tabs now show one takeaway, one figure and a short table per question.
  `run_benchmark()` gains `progress`, for display only.

* **Cutoff transfer between cohorts:** new `cross_cohort_transfer()` learns a
  cutoff on one cohort, applies it unchanged to another, and compares raw with
  within-cohort standardized scores (`transfer_drop_*`, `threshold_shift_flag`,
  `transfer_status`). Flags compare against a cross-validated cutoff of the test
  cohort, because the cohort's own best cutoff is optimistic in small samples.
  New `plot_threshold_transfer()`.
* `build_report_model()`, `export_report()` and `export_publication_bundle()`
  gain `threshold_transfer`. With datasets, signatures and at least two cohorts,
  the HTML report, bundle (two tables and a figure) and Shiny app include the
  analysis, always with `method = "mean"`. `run_benchmark()` output, evidence
  tiers and interpretation rules are unchanged.
* **Extended signature catalog:** `get_builtin_signatures(catalog = "extended")`
  adds 15 published signatures (10 positive, 5 negative direction) with DOI,
  PMID and `direction_evidence`, for 29 entries in total. The default
  (`catalog = "core"`) is unchanged, so existing FDR families keep their size.
  TIDE, IMPRES, the full IPS and COX-IS are excluded because they are not gene
  averages; see the help page for all exclusions.
* **Positive controls:** `PosCtrl_CD8A` and `PosCtrl_CXCL9` (category
  `"positive_control"`). Verdict cards gain `control_role`, `posctrl_status` and
  `posctrl_detail`; the new alert `POSCTRL-NO-SIGNAL` lists cohorts where no
  positive control shows signal. Evidence tiers are unchanged, and a positive
  control is never reported as the best signature.
* Fixed the "Exploratory beyond-infiltration signal" label, which appeared for
  any cohort with low EPV or high VIF even without a signal. It now requires at
  least one cohort with `exploratory_independent`. A cohort that passes every
  gate is no longer downgraded by low EPV in another cohort.
* Interpretation rules version 1.5.0 (added `posctrl_comparison`), which changes
  the rules MD5 and therefore `reproducibility_hash`.
* **Tumor purity:** new `estimate_tumor_purity()` computes ESTIMATE stromal,
  immune and relative purity scores (Yoshihara et al. 2013) in base R, with no
  new dependency. The Affymetrix-calibrated purity value is descriptive only for
  RNA-seq. Cohorts with less than 20% stromal or immune gene coverage, including
  all bundled demo cohorts, return `NA` with a reason.
* **Confounder test:** new `test_beyond_purity()`, `plot_beyond_purity()` and
  `format_beyond_purity_narrative()` test whether a signature predicts response
  beyond estimated purity (`delta_auc_purity`, `purity_confounding_status`).
  Purity is estimated with error, so residual confounding is not excluded; see
  the function's help page.
* `correlate_reference_axes(include_purity = TRUE)` adds a `Tumor_Purity` axis
  and `run_benchmark(compute_purity = TRUE)` fills new `purity_*` columns
  (present but `NA` by default). Existing values are unchanged.
* Verdict cards gain `beyond_purity_status` / `beyond_purity_detail`; new alerts
  `BP-PURITY-CONFOUNDED` and `BP-LOW-PURITY-COVERAGE`; the publication bundle
  gains two beyond-purity tables and a figure. Evidence tiers are unchanged.
* Fixed the beyond-infiltration verdict card, which showed "Adds value beyond
  infiltration" whenever any cohort had a BH-adjusted LRT p < 0.05, even if the
  adjusted effect or the CV delta-AUC was negative. It now uses
  `n_independent`, so some cards change to "No clear added value".
* Interpretation rules version 1.4.0 (added `beyond_purity`), which changes the
  rules MD5 and therefore `reproducibility_hash`.
* **Label-permutation null:** `null_permutation_test()` and
  `run_benchmark(compute_null = TRUE)` now report a self-contained null
  (signature fixed, response labels permuted) next to the existing random-gene
  null: `null_p_label`, `null_p_label_adj_bh`, `null_p_label_adj_bh_global`.
  `null_concordance` marks rows where the two disagree at raw p = 0.05.
  Existing `null_p` values and evidence tiers are unchanged.
* **Inter-gene correlation diagnostics:** new columns `rho_bar_obs` and
  `rho_bar_null_mean`. Random draws are not matched on rho-bar; the competitive
  null can still be anti-conservative when background genes are co-expressed.
* **Changed default:** `test_beyond_infiltration(n_repeats = )` is now `20L`
  (was `5L`), because the point estimate could change sign between seeds and no
  interval was available. `delta_auc_combined`, and therefore
  `adds_independent_value`, may differ from earlier versions; pass
  `n_repeats = 5L` to reproduce old results. Cross-validation takes about 3.5
  times longer.
* Fixed the `match_failed` counter in `null_permutation_test()`, which always
  returned 0 (and wrote to the global environment) when expression-matched draws
  failed. p-values are unaffected.

# SigBenchR 0.5.2

* **Zenodo v2.0 cohort registry:** `cohort_registry.yml` lists 7 cohorts
  (4 bundled melanoma subsets + remote `imvigor210_2018` urothelial,
  `braun_2020` rcc nivolumab-only, `liu_2019` melanoma) with full-transcriptome
  checksums and OS/PFS coverage fields; registry `full_transcriptome` blocks
  point to the published Zenodo v2 record (version DOI 10.5281/zenodo.24865363;
  concept DOI 10.5281/zenodo.24782799). Shiny stratifies by
  `cancer_type`/`treatment`/`endpoint_type`; survival
  UI/Methods text reflects bundled OS(/PFS). `generate_r_code()` emits
  `load_cohort()` for remote registry IDs. Liu↔Van Allen string-ID overlap note
  documented in registry/PROVENANCE.
* Fixed `isTRUE()` being applied to a multi-cohort `is_subset` column in `build_report_model()`, which prevented the subset flag from ever firing.
* Verdict cards and the HTML report now flag pooled estimates that combine cohorts differing in treatment, endpoint type or cancer type (`R_POOLED_HETEROGENEOUS`) and cap Strong evidence at Moderate in that case; pooled AUC values themselves are unchanged.
* Evidence tier `E2_MODERATE` now requires the pooled AUC 95% CI lower bound to exceed chance for every number of cohorts (previously a fallback branch ignored it for k > 2); such cards are now `E3_NONE`. Pooled AUC values are unchanged.
* The pooled-heterogeneity guard now normalises treatment labels like `summarize_auc()` (e.g. `anti-PD-L1` = `anti-PDL1`), so equivalent spellings no longer count as heterogeneous.
* `weights_as_published` is now TRUE only when all genes of the weighted signature are present (e.g. FALSE for `T_Cell_Inflamed_GEP` on cohorts lacking `CCL5`); scores are unchanged.
* Negative-control cards no longer display "No NegCtrl in run"; they show "n/a (negative control)".
* Evidence tier `E3_NONE` wording now states that insufficient evidence is not evidence of no effect; tier logic is unchanged.
* Beyond-infiltration narrative now reports how many cohorts were exploratory (low EPV/collinear) or not testable (VIF >= 10), and states that non-significance there is not evidence of absence.
* `run_benchmark()` now emits a single message when bundled demo-subset cohorts are used.
* New signature category `curated_axis` for the curator-assembled panels `B7_Immune_Exclusion`, `Checkpoint_Axis` and `Myeloid_Suppression`, which are not validated published ICI signatures; `get_builtin_signatures()` still returns them by default.
* Interpretation rules version 1.3.0 (added `R_POOLED_HETEROGENEOUS`; reworded `E3_NONE` and `R_SOURCE_GENE_GAP`).
* `Cytokine-5` metadata now carries the full TCGEx citation, PMID and selection method, plus an explicit training-overlap caveat.
* `Cytokine-5` metadata no longer claims derivation from the bundled cohorts; the non-independence flag is documented as a conservative choice pending overlap verification.
* README now has a consolidated "Bilinen Sınırlılıklar" (known limitations) section.
* Updated `vignettes/SigBenchR-methodology.Rmd` to list all 18 standardized built-in signature metadata fields (including `citation` and `pmid`).
* Updated `R_GENE_BG_NARROW` alert wording in `interpretation_rules.yml` to say "one or more cohorts" instead of singular "this cohort".
* Unified `chance_level` resolution across `R/report_model.R` with a safe `0.50` fallback and dynamic threshold formatting in card labels, sorting, best-signature selection, and alerts.
* Aligned HTML report gene-background labels (`inst/rmd/benchmark_report.Rmd`) with the canonical 10,000/15,000-gene thresholds and added a `curated_axis` provenance note in the Shiny app.

# SigBenchR 0.5.1

* **Reference-standard audit (K1–K4, O1–O10, V1/V2/V4/V6):** View vs export
  honesty banner; `generate_r_code` user-cohort/weights parity; survival KM-raw
  vs Cox-oriented labels; ortholog banner string fix; Stouffer unadjusted
  synthesis note; pool-only 2D null breaks + `match_failed`; YAML evidence-tier
  cleanup (`min_ci_low >= chance_level`, k<3 Weak/Unevaluable cap); weighted
  primary → `mean`; survival direction via `normalize_roc_direction`; dynamic
  publication-bundle legend + beyond-infiltration figure; Methods paragraph
  (`format_methods_paragraph`); verdict red-flag card + rule-ID chain; cohort
  contribution docs/template; README `n_perm=1000` / fetch partial-success
  messaging aligned with Shiny defaults.
* **Scientific honesty (audit follow-up):** Unified gene-background thresholds
  (`n < 10000` narrow/demo, `n >= 15000` full transcriptome, intermediate
  otherwise) across null `background_type`, reports, manifests, README, and
  Shiny. Documented that Ayers/Cristescu `weights` recover the published linear
  predictor only with `method = "mean"` on log2 expression
  (`weights_as_published`); other methods warn. Documented Van Allen source TPM
  missing `CCL3/4/5/18`, Myeloid_Suppression bulk IFN/CD8 co-variation,
  Stouffer signs from `beta_adjusted` (with `delta_auc_sign_conflict`).
  Added report alerts `R_SOURCE_GENE_GAP` / `R_MYELOID_BULK_CAVEAT`.

# SigBenchR 0.5.0

* **Two-tier transcriptome architecture:** Bundled `datasets_ici` remains a
  CRAN-safe ~2.8k-gene demo subset (`info$is_subset`, `gene_universe =
  builtin_demo_subset`). Full protein-coding cohorts are hosted externally
  (Zenodo) and fetched into `tools::R_user_dir("SigBenchR", "cache")` via
  `fetch_cohort()` / `fetch_all_cohorts()` with atomic `.tmp` download, MD5 +
  SHA256 (`digest`) verification, and `validate_dataset()` before cache
  commit. `load_cohort(prefer_full = TRUE)` falls back to the subset with an
  explicit message (or stops when `allow_subset_fallback = FALSE`).
* Extended `cohort_registry.yml` with `tier`, `gene_universe`, nested
  `full_transcriptome` URL/DOI/checksum fields; `list_cohort_registry()` and
  `register_cohort(tier = local)` stay backward compatible.
* Interpretation rules `1.2.0` add `R_GENE_BG_NARROW` / `R_GENE_BG_FULL`;
  `run_benchmark()` emits `cohort_n_genes` / `cohort_is_subset`;
  reproducibility fingerprints record `tier` / `is_subset` / `gene_universe`.
* Shiny shows gene-background badges and a non-blocking info banner (console
  fetch only; no automatic network). Reports, publication bundles, and
  `generate_r_code(prefer_full = ...)` document which layer was used.
* Added `data-raw/build_full_cohorts.R` + `data-raw/README.md` for reproducible
  Zenodo artifact builds (never shipped inside the package tarball).

# SigBenchR 0.4.5

* **Verdict / UX decision layer:** Enriched `build_report_model()` signature
  cards with plain-language `verdict_label` / `why_text`, null / NegCtrl /
  beyond-infiltration / SD-sensitivity statuses, `k < 3` exploratory-meta
  guard, `stat_glossary()`, `prefer_primary_method()`, `summarize_skip_reasons()`,
  `theme_sigbenchr()` / `plot_reference_axes()`, and Shiny 4-tab IA with
  Verdict Cards (`render_verdict_cards()`). Defaults: primary method `zscore`,
  `compute_null = TRUE`. Report Rmd and `generate_r_code()` stay in sync.
* **Run narrative & clinical context (P1–P2):** Added `format_run_narrative()`,
  `format_cohort_choice_labels()`, `format_signature_choice_labels()`, and
  `format_signature_context_lines()` so Shiny and HTML Tier 1 show a calm
  English summary of what was run; cohort/signature selectors expose treatment,
  endpoint, and biology notes (including `T_Cell_Inflamed_GEP` / NanoString
  nCounter caveats and NegCtrl guidance). KPI label uses Priority band alongside
  Verdict cards.
* **Beyond-infiltration sync, honesty alerts, observability (P3–P5):** Shiny
  report-model beyond-infiltration now follows the Biological Depth axis
  selector; `format_beyond_inf_narrative()` replaces the machine one-liner;
  `test_beyond_infiltration()` returns `skipped_cohorts`; null cards distinguish
  not-run vs unavailable; soft UI alerts cover `match_expression` OFF, panel
  null universe, and high expression missingness via
  `summarize_expression_missingness()`.
* **Phase 1–7 Scientific, Statistical & Architectural Hardening:**
  * **Runtime & Reproducibility (Phase 1):** Unified deterministic `reproducibility_hash` (MD5) across standalone `export_manifest()`, `export_publication_bundle()`, and `export_report()`; locked Shiny reactive outputs and exports to the immutable `results()` snapshot; centralized `.resolve_min_genes()` so 2-gene `Cytolytic_Activity` (`GZMA`, `PRF1`) is scored consistently across all functions; added signed custom `genes_up`/`genes_down` R code generation in `generate_r_code()`.
  * **Cancer Immunology & Signature Fidelity (Phase 2):** Implemented continuous gene weight support (`weights`) across `score_signature()`, `run_benchmark()`, `analyze_gene_contributions()`, `null_permutation_test()`, and `generate_r_code()` using the published Ayers (2017) / Cristescu (2018) 18-gene `T_Cell_Inflamed_GEP` regression coefficients (including negatively weighted `CD276 = -0.023900` and `STAT1 = 0.250229`, with explicit disclaimers that RNA-seq evaluation does not claim analytical equivalence to the commercial NanoString nCounter assay); separated `Checkpoint_Axis` (9-gene classic adaptive checkpoint axis: `PDCD1`, `CD274`, `PDCD1LG2`, `CTLA4`, `LAG3`, `HAVCR2`, `TIGIT`, `IDO1`, `VSIR`) from 3-gene `B7_Immune_Exclusion` (`CD276`, `VTCN1`, `HHLA2`); removed pan-macrophage marker `CD68` and IFN-gamma target `IDO1` from `Myeloid_Suppression`; standardized 15 metadata fields across `get_builtin_signatures()`.
  * **Mouse-to-Human Ortholog & Background Integrity (Phase 3):** Expanded curated 1:1 MGI-HGNC ortholog dictionary to 160+ genes; added `ortholog_table`, `ortholog_policy = c("strict_1to1", "many_to_1")`, explicit 1:many ambiguity rejection, and provenance metrics (`attr(res, "ortholog_stats")`); preserved full transcriptome background in `attr(res, "transcriptome_bg_expr")` (`keep_unmapped_context = TRUE`) for `ss_rank` and `null_permutation_test()`.
  * **Statistical Engine, Null Permutation & Beyond Infiltration (Phase 4):** Eliminated CV test-set leakage in `test_beyond_infiltration()` via fold-inside gene scaling (`zscore`/`rank`) and predictor standardization; replaced pooled out-of-fold AUC with paired fold-level CV delta-AUC and uncertainty (`sd_delta_auc`, `delta_auc_ci_low`, `delta_auc_ci_high`); gated `adds_independent_value` on BH-adjusted `lrt_p_adj_bh < 0.05`; introduced sample-size weighted directional Stouffer Z synthesis (`combined_lrt_p`, `stouffer_z`, `direction_conflict`) alongside unsigned `fisher_omnibus_p`; added EPV (`epv`, `low_epv`) and VIF (`vif`, `high_collinearity`, `analysis_status`) guards; upgraded `null_permutation_test(match_expression = TRUE)` to 2D mean-quantile x SD-tertile matching with `background_type` classification; added `null_p_adj_bh_global` and `scope` to `adjust_null_p()`; separated `cox_p` (`p_adj_bh`), `logrank_p` (`logrank_p_adj_bh`), and unadjusted diagnostic `ph_p` in `run_survival_benchmark()`; hardened `pr_auc()` tie handling (`tie_fraction`, `small_positive_class`, `n_boot_valid`, `ci_unreliable`).
  * **Shiny UI/UX, Reporting & Resilience (Phases 5–8):** Integrated all Phase 4 diagnostic columns, human-readable explanations, collapsible statistical glossaries, paired CV delta-AUC forest plot, and rule-based warning banners into Shiny (`inst/shiny/app.R`), static HTML reports (`inst/rmd/benchmark_report.Rmd`), and `export_publication_bundle()`; added multi-cohort failure isolation, writable directory guards, and vectorized `zscore` matrix scoring; added methodology vignette `vignettes/SigBenchR-methodology.Rmd`.
* Documentation release: CI badge, overview and publication-ready
  Methods paragraph in `README.md`.
* Added CRAN-style `NEWS.md`, one-page lab pitch (`docs/LAB_PITCH.md`), and
  one-command HTML demo script (`inst/scripts/render_demo_report.R`).
* Ignored `docs/` and demo HTML artifacts in `.Rbuildignore` / `.gitignore`
  to keep CRAN check size and notes clean.
* P0 hygiene: ignore/untrack `.cursor/` and `sigbenchr_audit.zip`; align Shiny
  version badge with `DESCRIPTION` (0.4.5); fix stale README claim that gene
  alias rescue was absent.

# SigBenchR 0.4.4

* Added survival / clinical-benefit evaluation: `evaluate_survival()`,
  `run_survival_benchmark()`, and `combine_response_and_survival()`.
* Continuous Cox PH (1-SD scaled score) with HR, Wald p, and C-index; median
  split Kaplan–Meier log-rank with group median survival.
* Optional `os_time`/`os_event` and `pfs_time`/`pfs_event` columns validated in
  `validate_dataset()` (backward compatible when absent).
* `export_report()` accepts optional `surv_res`; report renders a Clinical
  Benefit section when survival results are present.
* Added Recommended package `survival` to `Suggests` (loaded via
  `requireNamespace()`).

# SigBenchR 0.4.3

* Biological context axes via `correlate_reference_axes()` (IFN-gamma,
  cytotoxicity, T-cell infiltration).
* Hanley–McNeil power analysis (`estimate_auc_power()`) with per-row
  `power_auc70` in `run_benchmark()`.
* Normalization labels and stratified reporting helpers for forest/heatmap
  interpretation across heterogeneous ICI cohorts.

# SigBenchR 0.4.2

* Gene alias rescue for 53 immuno-oncology symbols; `coverage_status`
  (`ok` / `low_power` / `invalid`) with clearer low-coverage messaging.
* Expanded built-in literature ICI panel (8+) plus negative controls via
  `get_builtin_signatures()`.
* GMT adapter (`read_gmt()`) and optional `SummarizedExperiment` coercion
  without hard Bioconductor Imports.

# SigBenchR 0.4.1

* Fixed ROC SD leakage (score/encode only on `enc$kept` samples).
* Shiny init/report synchronization fixes; signed-null edge cases; README
  honesty updates for bundled gene-pool limits.

# SigBenchR 0.4.0

* Logit-AUC REML + truncated HKSJ random-effects meta-analysis in
  `summarize_auc()` / forest plots.
* SD-handling spectrum sensitivity via `check_sd_sensitivity()`.
* Benchmark vignette for reproducible ICI signature evaluation.

# SigBenchR 0.3.1

* Redesigned Shiny layout: collapsible controls, KPI strip, contextual tabs.

# SigBenchR 0.3.0

* Cohort-independent `ss_rank` scoring (pure base R).
* Signed `+`/`-` signatures (`genes_up` / `genes_down` or named numeric genes).
* Subgroup stratification (`stratify_by`) for treatment / endpoint slices.

# SigBenchR 0.2.0

* Local user dataset contract (`read_user_dataset()`).
* Lossless cohort bundle loader (`load_cohort_bundle()`).
* Detailed gene coverage reporting for arbitrary signatures.

# SigBenchR 0.1.1

* Data provenance documentation and cohort integrity tests.
* GitHub Actions `R-CMD-check` workflow.

# SigBenchR 0.1.0

* Initial CRAN-oriented MVP: `list(expr, sample_meta, info)` contract,
  multi-method scoring, ROC-AUC / PR-AUC, null permutation, weighted
  summaries, Shiny UI, and curated melanoma ICI demo cohorts.
