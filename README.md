# SigBenchR

[![R-CMD-check](https://github.com/F1perS-Efe/Benchmark/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/F1perS-Efe/Benchmark/actions/workflows/R-CMD-check.yaml)

SigBenchR, bir gen imzasının immünoterapi yanıt sınıflarını birden fazla kohortta ayırt edip etmediğini (discrimination) ve temel T-hücresi infiltrasyonu ötesinde bağımsız bilgi katıp katmadığını tekrarlanabilir biçimde sınayan bir R/Bioconductor paketidir. AUC burada klinik tahmin veya kalibrasyon modeli değildir.

**Klinik Sorumluluk Reddi:** Araç klinik karar desteği için değildir. Sonuçlar yalnızca araştırma amaçlıdır; küçük örneklemlerde ($\text{EPV} < 5$ veya $k \le 4$) belirsizlik yüksektir. “Kanıt yok” da geçerli bir bilimsel sonuçtur. Eşikleri sonuçlara baktıktan sonra değiştirmeyin.

Paket zorunlu Bioconductor `Imports` bağımlılığı taşımaz (`LazyData: false`). Veri setleri `list(expr, sample_meta, info)` sözleşmesini izler; isteğe bağlı GMT (`read_gmt()`) ve `SummarizedExperiment` (`as_sigbenchr_dataset()`) adaptörleri `Suggests` üzerinden desteklenir.

## Kurulum

R 4.2 veya üzeri gerekir. Depo kökünde:

```sh
Rscript setup.R
```

Betik `renv` proje kütüphanesini açar, `renv.lock` içindeki paketleri kurar, Shiny arayüzü, HTML rapor ve testler için `Suggests` paketlerini (`shiny`, `DT`, `rmarkdown`, `knitr`, `survival`, `testthat`, `zip`) yükler ve `SigBenchR` paketini aynı kütüphaneye kurar. Ardından:

```r
library(SigBenchR)
SigBenchR::run_app()
```

## Hızlı Başlangıç

### CLI İş Akışı

```r
library(SigBenchR)

data(datasets_ici, package = "SigBenchR")
sigs <- get_builtin_signatures(include_controls = TRUE)

res <- run_benchmark(
  signatures = sigs[c("IFNG6", "T_Cell_Inflamed_GEP", "Cytolytic_Activity", "Myeloid_Suppression")],
  datasets = datasets_ici,
  methods = c("mean", "zscore", "ss_rank"),
  compute_pr = TRUE,
  n_boot = 200L,
  compute_null = TRUE,
  n_perm = 1000L,
  match_expression = TRUE,
  seed = 42L
)

# Yöntem-içi (null_p_adj_bh) ve yöntemler-arası global (null_p_adj_bh_global) FDR
head(res[, c(
  "dataset", "signature", "method", "auc", "auc_ci_low", "auc_ci_high",
  "pr_auc", "ci_unreliable", "null_p", "null_p_adj_bh", "null_p_adj_bh_global",
  "background_type"
)])

# Logit-AUC REML + kesilmiş HKSJ meta-analiz özeti
sm <- summarize_auc(res, method = "zscore", stratify_by = c("treatment", "endpoint_type"))

# Temel T-hücresi infiltrasyonu ötesinde bağımsız değer testi (fold-içi CV + yönlü Stouffer Z)
bi <- test_beyond_infiltration(
  datasets = datasets_ici,
  signature = sigs[["T_Cell_Inflamed_GEP"]],
  infiltration_axis = "CD8_T_Cell",
  method = "zscore",
  seed = 42L
)
print(bi$summary)
print(bi$per_cohort[, c(
  "cohort", "n", "epv", "low_epv", "vif", "high_collinearity",
  "delta_auc_combined", "sd_delta_auc", "delta_auc_ci_low", "delta_auc_ci_high",
  "lrt_p", "lrt_p_adj_bh", "adds_independent_value", "analysis_status"
)])
```

### Shiny Arayüzü

```r
SigBenchR::run_app()
# Yerel CSV/TSV kohort yükleme özelliğini açmak için (100 MB yükleme sınırı):
SigBenchR::run_app(allow_upload = TRUE)
```

Shiny arayüzü genişletilmiş kataloğun tamamını (24 imza, 3 negatif ve 2 pozitif kontrol; `get_builtin_signatures(catalog = "extended")`), tek yönlü veya işaretli (`genes_up` / `genes_down`) özel imza girişini ve `van_allen_2015`, `hugo_2016`, `riaz_2017`, `gide_2019` kohortlarını sunar. Tüm sekmeler, grafikler, kopyalanabilir R kodu, HTML rapor (`download_report`), JSON manifest (`download_manifest`) ve Publication Bundle (`download_pub_bundle`) yalnızca son çalıştırılan **değişmez (immutable) `results()` snapshot** nesnesinden beslenir ve aynı deterministik `reproducibility_hash` (MD5) değerini paylaşır.

## Temel Bilimsel ve İstatistiksel Özellikler

1. **Skorlama Motoru ve Sürekli Ağırlıklı İmzalar (`score_signature()`):**
   - Yöntemler: `mean`, `zscore` (vektörleştirilmiş gen z-skoru; GSVA değil), `median`, `rank` (kohort-içi sıralama), `ss_rank` (örnek-içi dikey sıralama; `singscore` normalizasyonuyla uyumlu).
   - **Sürekli Regresyon Katsayıları (`weights`):** `T_Cell_Inflamed_GEP` (Ayers et al., *JCI* 2017; Cristescu et al., *Science* 2018) 18 genlik modelinde 17 pozitif IFN-$\gamma$/adaptif direnç geninin yanında negatif katsayılı **`CD276 = -0.023900`** ve **`STAT1 = 0.250229`** ağırlıkları **yalnızca `method = "mean"`** ve log2 ölçekli ifadede orijinal doğrusal kombinasyon ($\sum w_i x_{i,j}$) olarak yayın kestiricisini verir (`weights_as_published = TRUE` yalnızca `method = "mean"` **ve** 18 genin tamamı bulunduğunda; aksi halde, örneğin CCL5 eksikken, `FALSE`). `zscore` / `rank` / `ss_rank` aynı büyüklükleri gen dönüşümünden **sonra** uygular; bu ilgili ama analitik olarak eşdeğer olmayan bir skordur ve uyarı üretir. *Not:* RNA-seq TPM/FPKM/normalized_counts skorları ticari NanoString nCounter klinik tahlili ile analitik eşdeğerlik iddia etmez; CCL5, `van_allen_2015`, `braun_2020` ve `liu_2019` kohortlarında yoktur (GEP 17/18 gen); eksik gen düşürülür, ağırlıklar yeniden ölçeklenmez.
   - **Biyolojik Eksen Ayrımı:** `Checkpoint_Axis` (9 genlik klasik adaptif checkpoint ekseni: `PDCD1`, `CD274`, `PDCD1LG2`, `CTLA4`, `LAG3`, `HAVCR2`, `TIGIT`, `IDO1`, `VSIR`) ile immün dışlanma (immune exclusion) belirteçleri olan 3 genlik `B7_Immune_Exclusion` (`CD276`, `VTCN1`, `HHLA2`) birbirinden ayrılmıştır. `Myeloid_Suppression` imzasından M1/TAM ayrımı yapmayan pan-makrofaj belirteci `CD68` ve IFN-$\gamma$ hedefi `IDO1` çıkarılmıştır (`direction = "negative"`); bulk ICI RNA-seq’te panel sıklıkla IFN/CD8 eksenleriyle pozitif korelasyon gösterir ve oriented AUC ~0.50’de kalabilir.

2. **2D İfade-Dispersiyon Eşleşmeli Null Permutation ve Çoklu Test Aileleri (`null_permutation_test()`, `adjust_null_p()`):**
   - `match_expression = TRUE` seçildiğinde rastgele genler yalnızca ortalama ifadeye göre değil, **5 ortalama ifade quantile $\times$ 3 gen standart sapması/dispersiyon tertile** (15 hücreli 2D ızgara) içinden örneklenir.
   - Sürekli ağırlıklı (`weights`) ve işaretli (`genes_up`/`genes_down`) imzaların null çekilişleri, gözlenen imzanın katsayı büyüklük dağılımıyla skorlanır.
   - `background_type` alanı, kullanılan arka plan evrenini `interpretation_rules.yml` ile aynı sözleşmede sınıflandırır: `"subsampled_panel_cohort"` ($n < 10.000$ veya demo subset), `"intermediate_gene_background"` ($10.000 \le n < 15.000$), `"full_transcriptome"` ($n \ge 15.000$) veya `"partial_ortholog_subset"`.
   - `adjust_null_p()` hem yöntem-içi BH FDR (`null_p_adj_bh`) hem de tüm `method x signature x dataset` ailesi üzerinden global BH FDR (`null_p_adj_bh_global`) değerlerini ayrı sütunlarda raporlar.
   - `null_p_label`, imzayı sabit tutup yanıt etiketlerini permute eden self-contained null'dır; `null_concordance` iki null'ın ham p = 0,05 düzeyinde çeliştiği satırları (`competitive_only`, `label_only`) işaretler. Kanıt düzeyleri yalnızca `null_p_adj_bh` kullanır.
   - `rho_bar_obs` / `rho_bar_null_mean`, imzanın ve rastgele gen setlerinin ortalama gen-içi korelasyonudur. Çekilişler bu değere göre eşleştirilmez; arka plan genleri ko-eksprese ise competitive null anlamlılığı abartabilir.

3. **Fare-İnsan Ortolog Dönüşümü ve Arka Plan Bütünlüğü (`map_mouse_to_human()`):**
   - Polimorfik MHC paralogları, kemirgende bulunmayan genler ve kör `toupper()` dönüşümü varsayılan olarak kapalıdır.
   - `ortholog_policy = "strict_1to1"` (varsayılan) ve `"many_to_1"` politikalarını destekler; `1:many` belirsiz eşleşmeler reddedilir ve `attr(res, "ortholog_stats")` içinde raporlanır.
   - `keep_unmapped_context = TRUE` (varsayılan) iken tam transkriptom arka planı `attr(res, "transcriptome_bg_expr")` içinde korunarak `ss_rank` dikey sıralamasının ve `null_permutation_test()` örnekleme havuzunun eşleşen gen altkümesine daralması önlenir.

4. **Beyond Infiltration (`test_beyond_infiltration()`):**
   - **Fold-İçi Ön-İşleme:** Çapraz doğrulama (CV) sırasında `zscore` ve `rank` gen dönüşümleri ile lojistik regresyon girdisi standardizasyonu (`sig_score_z`, `inf_score_z`) yalnızca eğitim fold'u (`tr_idx`) üzerinde öğrenilip test fold'una (`te_idx`) uygulanır (test sızıntısı önlenir).
   - **Eşleştirilmiş Fold-İçi CV $\Delta\text{AUC}$:** Foldlar arası olasılık birleştirmesi (OOF pooling) yerine fold-içi eşleştirilmiş test AUC farkları üzerinden `delta_auc_combined`, `sd_delta_auc`, `delta_auc_ci_low` ve `delta_auc_ci_high` hesaplanır. `delta_auc_ci_low` / `delta_auc_ci_high`, CV $\Delta\text{AUC}$ örneklerinin nicelikleridir ve yalnızca en az 20 örnek varsa doldurulur; varsayılan `n_repeats = 20` bunu sağlar, daha düşük değerlerde `NA` döner (doğrulandı: `gide_2019` / `T_Cell_Inflamed_GEP` için `n_repeats = 20` sonlu değerler verir). Bu aralıklar CV tekrarları arasındaki değişimi tanımlar, kohortun örnekleme belirsizliğini değil. Küçük kohortlarda `delta_auc_combined` nokta tahmini `n_repeats` ile değişebilir (doğrulanmış örnek: aynı seed ile `gide_2019` için 5 tekrarda −0,108, 20 tekrarda −0,058).
   - **Tanı Korumaları ve Yönlü Stouffer Z:** `adds_independent_value` kararı BH düzeltmeli **`lrt_p_adj_bh < 0.05`** şartına bağlıdır. Küçük örneklem ($\text{EPV} = \min(n_{\text{pos}}, n_{\text{neg}})/2 < 5 \implies \text{low\_epv}$) ve çoklu doğrusallık ($\text{VIF} = 1/(1-r^2) \ge 5 \implies \text{high\_collinearity}$; $\text{VIF} \ge 10 \implies \text{failed\_collinearity}$) açıkça işaretlenir. Kohortlar-arası p-değeri birleştirmesi örneklem büyüklüğü ağırlıklı **yönlü Stouffer Z** (`combined_lrt_p`, `stouffer_z`, `direction_conflict`) ile yapılır; kohort işareti **`beta_adjusted`**’dan gelir (CV `delta_auc` değil). `beta` ile `delta_auc` çelişirse `delta_auc_sign_conflict` / `beta_delta_sign_conflict` bayraklanır.

   - **Tümör saflığı (`estimate_tumor_purity()`, `test_beyond_purity()`):** ESTIMATE stromal/immün skorlarından göreli saflık hesaplanır ve imzanın kestirilen saflığın ötesinde değer taşıyıp taşımadığı aynı CV tasarımıyla test edilir (`delta_auc_purity`, `purity_confounding_status`). Tam transkriptom gerekir; gömülü demo kohortlarında gen kapsaması yetersiz olduğundan sonuç `NA`’dır.

   - **Eşik taşınabilirliği (`cross_cohort_transfer()`, `plot_threshold_transfer()`):** Bir kohortta öğrenilen kesme eşiği başka bir kohorta aynen uygulanır; ham skor ile kohort-içi standardize skor karşılaştırılır (`transfer_drop_*`, `threshold_shift_flag`, `transfer_status`). Bayraklar, test kohortunun iyimser kendi eşiğine değil çapraz doğrulanmış eşiğine göre hesaplanır. `zscore` ve `rank` skorları zaten kohorta göreli olduğundan rapor, bundle ve Shiny bu analizi her zaman `mean` ile yapar.

5. **PR-AUC Bağlı Değer (Tie) ve Küçük Sınıf Korumaları (`pr_auc()`):**
   - Yoğun bağlı skorlarda Davis-Goadrich interpolasyonu sonlu değilse otomatik olarak `auc.integral` tahminine geri dönülür; `tie_fraction`, `small_positive_class` ($n_{\text{pos}} < 5$ veya $n_{\text{neg}} < 5$), `n_boot_valid` ve `ci_unreliable` alanları üretilir.

6. **Sağkalım Hipotez Aileleri (`run_survival_benchmark()`):**
   - Sürekli Cox PH regresyonu (`cox_p` $\to$ `p_adj_bh`) ve medyan-dikotomize Kaplan-Meier log-rank testi (`logrank_p` $\to$ `logrank_p_adj_bh`) ayrı hipotez aileleri olarak bağımsız BH düzeltmesine tabi tutulur.
   - Schoenfeld artıkları orantısal tehlike varsayımı kontrolü (`ph_p`, `ph_violated`) bir model tanı testi olduğundan FDR düzeltmesiyle gizlenmemesi için kasıtlı olarak ham bırakılır.
   - Yerleşik dört melanoma ICI kohortunun (`van_allen_2015`, `hugo_2016`, `riaz_2017`, `gide_2019`) paket `sample_meta` nesnelerinde **`os_time`/`os_event` (ay)** vardır; `riaz_2017` ve `gide_2019` ayrıca **`pfs_time`/`pfs_event`** taşır. Registry v2.0 uzak kohortları (`imvigor210_2018`, `braun_2020`, `liu_2019`) Zenodo full-transcriptome katmanında OS/PFS taşır. Eksik kaynak satırları NA bırakılır.

7. **Raporlama ve Publication Bundle (`export_report()`, `export_publication_bundle()`, `build_reproducibility_manifest()`):**
   - HTML raporu ve `.zip` Publication Bundle (`fig_auc_heatmap.{png,pdf}`, `fig_auc_forest.{png,pdf}`, `fig_roc_curves.{png,pdf}`, tam hassasiyetli CSV tabloları, `analysis_objects.rds`, `manifest.json`, `figure_legends.txt`) ham ve düzeltilmiş p-değerlerini ayrı başlıklar altında ve tüm Faz 4–7 tanı bayraklarıyla birlikte dışa aktarır.

## ICI Kohortları ve Kapsam Sınırlılıkları

| Kohort | n | n_pos | n_neg | n_SD | Normalizasyon | Ölçek | Kaynak |
|--------|--:|------:|------:|----:|---------------|-------|--------|
| `van_allen_2015` | 42 | 19 | 23 | 0 | TPM | linear | GitHub vanallenlab TPM |
| `hugo_2016` | 26 | 14 | 12 | 0 | FPKM | linear | GEO GSE78220 |
| `riaz_2017` | 49 | 10 | 23 | 16 | FPKM | linear | GEO GSE91061 (`PRCR`→`PR`, `UNK` dışlandı) |
| `gide_2019` | 41 | 19 | 16 | 6 | normalized counts | linear | GitHub Gide/Quek |

- **Bilinen sınırlılık (Riaz 2017):** Orijinal çalışma hem ipilimumab almamış hem de ipilimumab sonrası ilerlemiş hastaları içerir. Pakette bu ayrımı taşıyan bir değişken yoktur, dolayısıyla `riaz_2017` için tabakalama veya düzeltme yapılmamıştır; sonuçlar bu heterojenlik göz önünde bulundurularak yorumlanmalıdır.
- **Alt-Örneklenmiş Paket Kohortları vs Tam Transkriptom:** Paket boyutunu <5 MB tutmak için `datasets_ici` kohortları ~2.800 gen içerir (`background_type = "subsampled_panel_cohort"`, $n < 10.000$). Bu nedenle rastgele dış imzalarda gen kapsaması ~%14–15 olabilir. Tam protein-kodlayan transkriptomlar ($n \ge 15.000$, `background_type = "full_transcriptome"`; 7 kohort: melanoma + urothelial + RCC) Zenodo **v2** sürümünde yayınlanmıştır ([version DOI: 10.5281/zenodo.24865363](https://doi.org/10.5281/zenodo.24865363); [concept DOI: 10.5281/zenodo.24782799](https://doi.org/10.5281/zenodo.24782799)); `fetch_all_cohorts()` ile tek komutla indirilip MD5/SHA256 doğrulanır, ardından `load_cohort(id, prefer_full = TRUE)` ile kullanılır. Doğrulanmış kaynak-gen boşlukları (7 önbellekteki tam transkriptom kohortu): CCL5, `van_allen_2015`, `braun_2020` ve `liu_2019` kohortlarında yoktur (`T_Cell_Inflamed_GEP` 17/18, `Cytokine-5` 4/5, `Ayers_Expanded18` 17/18); CCL3, CCL4, CCL5 ve CCL18 aynı üç kohortta yoktur (`Chemokine_12` 8/12, durum `low_power`); MRC1 aynı üç kohortta yoktur (`Myeloid_Suppression` 8/9); VSIR `hugo_2016`, `gide_2019`, `imvigor210_2018` ve `braun_2020` kohortlarında yoktur (`Checkpoint_Axis` 8/9). Eksik gen düşürülür, ağırlıklar yeniden ölçeklenmez. Yerel özel kohortlar için `read_user_dataset()` veya `load_cohort_bundle()` geçerlidir.
- **`imvigor210_2018` normalizasyonu:** `imvigor210_2018` ham sayımlar (raw_counts) olarak saklanır; paket yalnızca log2(x+1) uygular, kütüphane büyüklüğü normalizasyonu yapmaz. Doğrulama koşusunda CPM normalizasyonu AUC'yi en fazla 0,016 değiştirdi ve kütüphane büyüklüğünün tek başına yanıtla ilişkisi yoktu (AUC 0,511).

## Bilinen Sınırlılıklar

- Kohortlar küçüktür (melanoma anti-PD1 kohortlarında `hugo_2016` / `riaz_2017` / `gide_2019`: n = 26–49); bu büyüklükte AUC güven aralıkları geniştir. “Yetersiz kanıt” (`E3_NONE`) etkinin yokluğunun kanıtı değildir.
- Paketle gelen kohortlar ~2.800 genlik demo alt kümesidir; gerçek analiz için `fetch_all_cohorts()` ile tam transkriptom kohortları kullanılmalıdır.
- Registry’deki 7 kohort: 5 melanoma (`van_allen_2015`, `hugo_2016`, `riaz_2017`, `gide_2019`, `liu_2019`), 1 ürotelyal (`imvigor210_2018`), 1 RCC (`braun_2020`). `van_allen_2015` (anti-CTLA4 / clinical_benefit) ile anti-PD1 / RECIST kohortları farklı ortamlardır. Karma havuzlanan özetler `R_POOLED_HETEROGENEOUS` ile işaretlenir; tabakalı özet tercih edilmelidir.
- `riaz_2017`: ipilimumab öyküsü verisinde yoktur; tabakalama/düzeltme yapılamaz.
- `Cytokine-5`: orijinal eğitim çalışmaları paket kohortlarıyla karşılaştırılmamıştır; bu kohortlarda AUC iyimser olabilir. Paketteki 4 gömülü kohort muhafazakâr biçimde bağımsız sayılmaz.
- `liu_2019` ile `van_allen_2015`: string ID örtüşmesi 0’dır, ancak ikisi de dbGaP phs000452 ile ilişkilidir; hasta örtüşmesi kanıtlanmamıştır ama kesin olarak dışlanamaz.
- `B7_Immune_Exclusion`, `Checkpoint_Axis` ve `Myeloid_Suppression` yayımlanmış doğrulanmış imzalar değil, derlenmiş eksenlerdir (`curated_axis`).
- Bazı kohortlarda imza genleri eksiktir (CCL5: `van_allen_2015`, `braun_2020`, `liu_2019`; MRC1: aynı üç kohort; VSIR: `hugo_2016`, `gide_2019`, `imvigor210_2018`, `braun_2020`). Eksik gen düşürülür, ağırlıklar yeniden ölçeklenmez; `weights_as_published` yalnızca 18 genin tamamı bulunduğunda TRUE olur.
- `imvigor210_2018` ham sayımlardır; yalnızca log2(x+1) uygulanır (bu kohort için yapılan doğrulama koşusunda CPM normalizasyonu AUC’yi en fazla 0,016 değiştirdi).
- Beyond-infiltration: skor ile CD8 ekseni arasındaki korelasyon yüksektir; birçok kohort “exploratory” veya “failed_collinearity” olur ve anlamsız sonuç yokluk kanıtı değildir. `delta_auc_ci_low` / `delta_auc_ci_high` yalnızca `n_repeats >= 20` (varsayılan 20) iken hesaplanır; CV bölünme değişkenliğini gösterir, kohortun örnekleme belirsizliğini değil.
- Beyond-purity: saflık aynı RNA’dan ve hatayla kestirilir. Pozitif sonuç gerçek saflık kaynaklı karıştırmayı dışlamaz (simülasyonda n = 100 iken yanlış pozitif oranı, ölçüm güvenirliği 0,80’de yaklaşık %24, 0,54’te %66). ESTIMATE immün skor içerdiği için immün imzalarda aşırı düzeltme veya immün-stromal karşıtlığından kaynaklanan baskılama (suppression) görülebilir.
- Eşik taşınabilirliği: 7 tam kohortta her iki AUC'nin de en az 0,60 olduğu 44 imza-kohort çiftinin 27'sinde ham eşik çöker (duyarlılık veya özgüllük en fazla 0,10), standardize eşik hiçbirinde çökmez. Bu çiftler yalnızca dört kohorttan gelir ve hepsinde normalizasyon farklıdır; birim etkisi diğer kohort farklarından ayrılamaz. Standardize aktarım test kohortunun tamamını gerektirir, tek hastaya uygulanamaz.
- `braun_2020`: log2 etiketlidir ancak ifade medyanı 31,3'tür; nedeni bilinmiyor. Bu kohortla ham eşik aktarımı yorumlanmamalıdır.
- Yorumlama kural dosyasında `min_ci_low >= chance_level` koşulu çalışma anında doğrulanmaz (yalnızca varsayılan dosya bu koşulu sağlar).
- Araç klinik karar desteği değildir; tedavi öncesi bulk RNA-seq üzerinde araştırma amaçlıdır.

## Lisans

GNU GPL (>= 3). Ayrıntılar için `LICENSE.md`.
