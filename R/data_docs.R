#' Sentetik demo veri setleri (Faz 1)
#'
#' Iki kucuk sentetik ICI-benzeri kohort. Her biri sade bir listedir:
#' `list(expr, sample_meta, info)`. Birim testleri ve hizli ornekler icin;
#' Shiny varsayilani gercek kohortlar (`datasets_ici`) kullanir.
#'
#' @format Isimli liste (`demo_A`, `demo_B`).
#' @examples
#' data(datasets_demo)
#' names(datasets_demo)
#' datasets_demo$demo_A$info
"datasets_demo"

#' Gercek melanoma ICI kohortlari (Faz 3B Paket A)
#'
#' Pre-treatment, hasta basina tek ornek. Paketlenmis katman bir **demo alt
#' kumesidir** (`info$is_subset = TRUE`, `gene_universe = "builtin_demo_subset"`,
#' ~2800 gen/kohort: demo imza genleri + `seed = 42` tarafsiz null havuzu).
#' Tam transkriptom (~16k-19.5k protein-kodlayan gen) paket disinda yayinlanir;
#' `fetch_cohort()` / `load_cohort(prefer_full = TRUE)` ile onbellege alinir.
#' Registry v2.0 ayrica uzak tam-transkriptom kohortlari listeler:
#' `imvigor210_2018` (urothelial), `braun_2020` (rcc, nivolumab-only),
#' `liu_2019` (melanoma; `van_allen_2015` ile string ID overlap = 0, ikisi de
#' phs000452 ile iliskili).
#'
#' Klinik etiket notlari:
#' - `van_allen_2015`: anti-CTLA-4; IMS ikili **klinik yarar** (clinical benefit)
#'   etiketi (`n_pos = 19`, `n_neg = 23`). RECIST CR/PR-PD ile birebir degildir.
#' - `hugo_2016` / `riaz_2017` / `gide_2019`: anti-PD-1; RECIST CR/PR vs PD.
#'   `riaz_2017` 16 SD + once anti-CTLA-4 maruziyeti tasir.
#' - `gide_2019`: yalniz `PD1_*_PRE` monoterapi (`n = 41`); normalizasyon
#'   "normalized counts"; `ipiPD1_*` kombinasyon dahil degil.
#'
#' Sagkalim (`sample_meta`, birim ay): tum paketlenmis kohortlarda
#' `os_time`/`os_event` (1=olay, 0=sansur); `riaz_2017` ve `gide_2019` ayrica
#' `pfs_time`/`pfs_event`. Eksik kaynak satirlari NA (uydurma yok).
#' `info$survival_time_unit = "months"`.
#'
#' @format Isimli liste: `van_allen_2015`, `hugo_2016`, `riaz_2017`, `gide_2019`.
#' @examples
#' data(datasets_ici)
#' names(datasets_ici)
#' datasets_ici$hugo_2016$info[c("n", "n_pos", "n_neg", "normalization")]
"datasets_ici"

#' Demo gen imzalari
#'
#' Cytokine-5 (Kus et al. 2025), IFNG6 (Ayers et al. 2017) ve Random3.
#' `Cytokine-5$derived_from` gercek ICI kohort adlarini icerir
#' (`independent = FALSE`). `IFNG6` ve `Random3` acikca
#' `derived_from = character(0)` tasir (`independent = TRUE`).
#' `derived_from = NULL` (belirtilmemis) fail-closed `independent = NA` uretir.
#'
#' @format Isimli liste; her eleman `list(genes, direction, derived_from, citation)`.
#' @examples
#' data(signatures_demo)
#' signatures_demo$`Cytokine-5`$genes
#' signatures_demo$`Cytokine-5`$derived_from
"signatures_demo"
