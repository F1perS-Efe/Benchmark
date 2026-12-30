#' Rastgele gen null permutasyon testi (vektorlestirilmis AUC)
#'
#' Bulunan imza gen sayisi kadar rastgele gen seti skorlanir; gozlenen AUC
#' ile null dagilimdan tek yonlu ampirik p hesaplanir:
#' `(sum(null_aucs >= obs_auc) + 1) / (B + 1)`.
#'
#' Null AUC'ler `auc_mw()` ile hesaplanir (dongude `pROC` yok).
#' `zscore` / `rank` icin havuz satirlari donguden once bir kez donusturulur;
#' `ss_rank` icin sutun bazli dikey sira matrisi (`rank_mat`) ve `N_j`
#' donguden once bir kez hesaplanir; `mean` / `median` icin dongu ici
#' `match_genes()` tekrari yoktur.
#'
#' Not: `rank` kohort-ici ornekler arasi goreli siralamadir (singscore degil);
#' `ss_rank` kohorttan bagimsiz dikey tek-ornek siralamadir (singscore
#' normalizasyonu ile uyumlu saf base R); `zscore` basit ortalama gen
#' z-skorudur (`sqrt(k)` olcekli GSVA degil).
#'
#' Isaretli imzalar icin `n_genes_down > 0L` iken her permutasyonda birbirinden
#' ayrik `n_genes` (up) + `n_genes_down` (down) rastgele gen cekilir;
#' skor `up - down` (`ss_rank` icin `s_up + s_down`) olur.
#' Yalnizca down kolu (`n_genes = 0`, `n_genes_down >= 1`) icin skor `-down`
#' (`ss_rank` icin azalan sira `s_down`) uretilir.
#' Surekli agirlikli (`weights`) imzalar icin her rastgele cekilis ayni pozitif ve
#' negatif katsayi buyukluk dagilimiyla (`w_up`, `w_dn`) agirliklandirilir.
#'
#' @section Competitive and self-contained nulls:
#' Two one-sided empirical p-values with the same direction and `n_perm` are
#' returned. They answer different questions (Goeman and Buhlmann 2007):
#' - `null_p` (competitive): is this gene set special among random gene sets?
#'   Its reference draws treat genes as the sampling unit. When background genes
#'   share co-expression, the null AUC distribution is too narrow and Type-I
#'   error can exceed the nominal level.
#' - `null_p_label` (self-contained): is the fixed signature score associated
#'   with response at all? Response labels are permuted with class sizes held
#'   constant, so gene-gene correlation does not affect its calibration. It
#'   assumes exchangeable samples and does not adjust for confounders such as
#'   tumor purity, batch or treatment.
#'
#' `null_concordance` compares both raw p-values at 0.05. It is `NA` when either
#' p-value is missing or when too few permutations were run to reach 0.05.
#'
#' @section Inter-gene correlation (rho-bar):
#' `rho_bar_obs` and `rho_bar_null` are mean pairwise Pearson correlations of
#' the expression values over samples with a known response. For signed
#' signatures, down-arm genes are multiplied by -1 first, matching how they
#' enter the score. Correlation is not adjusted for response, so a strong true
#' signal also raises it. A gap between observed and null values is a
#' diagnostic, not a correction: draws are not matched on rho-bar.
#'
#' @param mat Gen x ornek ifade matrisi (hazirlanmis).
#' @param response 0/1 yanit (ornek sirasi `colnames(mat)` ile hizali veya isimli).
#' @param n_genes Cekilecek rastgele up / tek yonlu gen sayisi (kapsama sonrasi).
#'   Down-only isaretli null icin `0L` olabilir.
#' @param exclude_genes Havuzdan cikarilacak genler (imza genleri).
#' @param method Skorlama yontemi (`score_signature`).
#' @param direction Imza yonu.
#' @param n_perm Permutasyon sayisi B. Varsayilan 1000.
#' @param seed RNG tohumu.
#' @param match_expression TRUE ise imza genlerinin hem ortalama ifadesine (5 quantile)
#'   hem de gen dispersiyonuna/SD'sine (3 tertile) yakin 2D-bin eslestirilmis
#'   ornekleme yapar.
#' @param signature_genes `match_expression = TRUE` icin up / tek yonlu imza
#'   genleri (ifade ortalamasi/SD eslestirme referansi). `NULL` ise `exclude_genes`
#'   (up kolu yoksa eslestirme atlanir).
#' @param signature_genes_down `match_expression = TRUE` ve `n_genes_down > 0`
#'   iken down kolu ifade-bin referansi. `NULL` ise down kolu guvenli rastgele
#'   fallback kullanir.
#' @param observed_scores Opsiyonel: gozlenen imza skorlari (isimli).
#'   Verilmezse `signature_genes` ile skorlanir.
#' @param min_genes `score_signature` esigi.
#' @param n_genes_down Isaretli null icin down kolu gen sayisi. Varsayilan 0.
#' @param weights Opsiyonel isimli sayisal vektor: surekli gen agirliklari
#'   (orn. Ayers/Cristescu `T_Cell_Inflamed_GEP` regresyon katsayilari).
#'
#' @return Liste: `obs_auc`, `null_aucs`, `null_p`, `n_perm`, `n_genes`,
#'   `n_genes_effective`, `pool_size`, `universe_size`, `partial_background`,
#'   `background_type`, `match_failed`, `seed`; label permutation:
#'   `null_p_label`, `null_aucs_label`, `null_concordance`
#'   (`"both_significant"`, `"neither_significant"`, `"competitive_only"`,
#'   `"label_only"` or `NA`); co-expression: `rho_bar_obs`, `rho_bar_null`
#'   (one value per scored draw), `rho_bar_null_mean`. If the gene pool is too
#'   small, competitive fields are `NA` but label-permutation fields are still
#'   computed.
#' @references
#' Goeman JJ, Buhlmann P (2007). Analyzing gene expression data in terms of
#' gene sets: methodological issues. Bioinformatics 23(8):980-987.
#'
#' Wu D, Smyth GK (2012). Camera: a competitive gene set test accounting for
#' inter-gene correlation. Nucleic Acids Research 40(17):e133.
#' @export
null_permutation_test <- function(mat,
                                  response,
                                  n_genes,
                                  exclude_genes = character(0),
                                  method = c("mean", "zscore", "median", "rank", "ss_rank"),
                                  direction = c("<", ">"),
                                  n_perm = 1000L,
                                  seed = 42L,
                                  match_expression = FALSE,
                                  signature_genes = NULL,
                                  observed_scores = NULL,
                                  min_genes = 3L,
                                  n_genes_down = 0L,
                                  signature_genes_down = NULL,
                                  weights = NULL) {
  .null_permutation_run(
    mat = mat, response = response, n_genes = n_genes, exclude_genes = exclude_genes,
    method = match.arg(method), direction = match.arg(direction), n_perm = n_perm,
    seed = seed, match_expression = match_expression, signature_genes = signature_genes,
    observed_scores = observed_scores, min_genes = min_genes, n_genes_down = n_genes_down,
    signature_genes_down = signature_genes_down, weights = weights
  )
}

#' Row statistics and transformed matrices of one cohort for the null models
#'
#' Everything here depends on the expression matrix and the response only, so
#' `run_benchmark()` shares one context between all signatures and methods of a
#' cohort. Matrices are built on first use and carry no dimnames.
#'
#' @param context Environment; empty on first use.
#' @noRd
.null_context_fill <- function(context, mat, response) {
  if (!is.null(context$row_n)) {
    return(invisible(context))
  }
  context$rows_up <- toupper(rownames(mat))
  # P1-1: vektorlestirilmis satir SD (apply yerine)
  context$row_n <- rowSums(is.finite(mat))
  context$row_mean <- rowMeans(mat, na.rm = TRUE)
  context$row_sd <- sqrt(
    rowSums((mat - context$row_mean)^2, na.rm = TRUE) / pmax(context$row_n - 1L, 1L)
  )
  context$known <- which(!is.na(response))
  invisible(context)
}

.null_context_scores <- function(context, mat, method) {
  slot <- paste0("scores_", method)
  if (is.null(context[[slot]])) {
    out <- if (method == "zscore") {
      z <- (mat - context$row_mean) / context$row_sd
      z[!is.finite(z)] <- NA_real_
      z
    } else if (method == "rank") {
      .rank_scaled_matrix(mat)
    } else {
      mat
    }
    attributes(out) <- list(dim = dim(mat))
    context[[slot]] <- out
  }
  context[[slot]]
}

# Centered, unit-norm rows over samples with a known response, for rho-bar
.null_context_unit <- function(context, mat) {
  if (is.null(context$unit)) {
    x <- mat[, context$known, drop = FALSE]
    attributes(x) <- list(dim = dim(x))
    complete <- rowSums(!is.finite(x)) == 0L
    centered <- x - rowMeans(x)
    norms <- sqrt(rowSums(centered^2))
    context$unit <- centered / norms
    context$unit_ok <- complete & is.finite(norms) & norms > 0
  }
  context$unit
}

#' Rank-sum AUC for many score vectors at once
#'
#' Same value as `auc_mw()` for every row: one `order()` over all rows, with
#' average ranks for ties.
#'
#' @param scores Draw x sample matrix, already oriented.
#' @param response 0/1 vector without missing values.
#' @noRd
.auc_mw_block <- function(scores, response) {
  n_draw <- nrow(scores)
  n <- ncol(scores)
  pos <- response == 1L
  n_pos <- sum(pos)
  n_neg <- n - n_pos
  complete <- rowSums(!is.finite(scores)) == 0L
  if (n_draw == 0L || n_pos == 0L || n_neg == 0L || !all(complete)) {
    out <- rep(NA_real_, n_draw)
    if (any(complete) && !all(complete)) {
      out[complete] <- .auc_mw_block(scores[complete, , drop = FALSE], response)
    }
    for (b in which(!complete)) {
      out[b] <- auc_mw(scores[b, ], response)
    }
    return(out)
  }
  draw <- rep.int(seq_len(n_draw), n)
  value <- as.vector(scores)
  ord <- order(draw, value, method = "radix")
  value <- value[ord]
  draw <- draw[ord]
  total <- length(value)
  first <- which(c(TRUE, value[-1L] != value[-total] | draw[-1L] != draw[-total]))
  len <- diff(c(first, total + 1L))
  ranks <- numeric(total)
  ranks[ord] <- rep.int(first + (len - 1) / 2, len) - (draw - 1) * n
  dim(ranks) <- c(n_draw, n)
  (rowSums(ranks[, pos, drop = FALSE]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

#' Worker behind `null_permutation_test()`; `context` can be shared by calls
#' that use the same `mat` and `response`.
#' @noRd
.null_permutation_run <- function(mat, response, n_genes, exclude_genes, method, direction,
                                  n_perm, seed, match_expression, signature_genes,
                                  observed_scores, min_genes, n_genes_down,
                                  signature_genes_down, weights,
                                  context = new.env(parent = emptyenv())) {
  if (!is.matrix(mat)) {
    mat <- as.matrix(mat)
  }
  n_genes <- as.integer(n_genes)
  n_genes_down <- as.integer(n_genes_down)
  if (length(n_genes) != 1L || is.na(n_genes) || n_genes < 0L) {
    stop("`n_genes` must be a non-negative integer.", call. = FALSE)
  }
  if (length(n_genes_down) != 1L || is.na(n_genes_down) || n_genes_down < 0L) {
    stop("`n_genes_down` must be a non-negative integer.", call. = FALSE)
  }
  if (n_genes < 1L && n_genes_down < 1L) {
    stop("At least one of `n_genes` and `n_genes_down` must be positive.", call. = FALSE)
  }
  if (is.null(rownames(mat)) || is.null(colnames(mat))) {
    stop("`mat` rownames and colnames are required.", call. = FALSE)
  }

  ostat <- attr(mat, "ortholog_stats")
  bg_expr <- attr(mat, "transcriptome_bg_expr")
  partial_background <- FALSE
  if (is.matrix(bg_expr) && ncol(bg_expr) == ncol(mat)) {
    mat <- bg_expr
  } else if (!is.null(ostat) && isTRUE(ostat$is_partial_mapping)) {
    partial_background <- TRUE
    warning(
      sprintf(
        paste0(
          "Null permutation on partial ortholog-mapped matrix (mapped=%d of %d ",
          "input genes, retention=%.1f%%) without preserved background context: ",
          "null sampling pool is restricted to mapped ortholog subset and does ",
          "not represent full transcriptome background."
        ),
        ostat$n_mapped, ostat$n_input, 100 * ostat$retention_rate
      ),
      call. = FALSE
    )
  }
  universe_size <- nrow(mat)
  background_type <- .classify_gene_background(
    universe_size = universe_size,
    partial_ortholog = isTRUE(partial_background)
  )

  # Yaniti orneklerle hizala (zscore/rank tum kohortta hesaplanir, NA yanit AUC adiminda dislanir)
  if (!is.null(names(response))) {
    response <- as.integer(response[colnames(mat)])
  } else {
    response <- as.integer(response)
    if (length(response) != ncol(mat)) {
      stop("`response` length must match `ncol(mat)`.", call. = FALSE)
    }
  }

  excl_raw <- as.character(exclude_genes)
  excl_raw <- excl_raw[!is.na(excl_raw) & nzchar(trimws(excl_raw))]
  excl_matched <- if (length(excl_raw) > 0L) {
    tryCatch(match_genes(mat, excl_raw, use_aliases = TRUE)$found, error = function(e) character(0))
  } else {
    character(0)
  }
  exclude_up <- unique(toupper(c(excl_raw, excl_matched)))
  .null_context_fill(context, mat, response)
  rows_up <- context$rows_up
  row_n <- context$row_n
  row_mean <- context$row_mean
  row_sd <- context$row_sd
  gene_ok <- row_n > 1L & is.finite(row_sd) & row_sd > 0

  # R2: zscore/rank sirasinda sifir-SD imza genleri dusuyorsa ayni efektif sayiyi cek
  n_genes_eff <- n_genes
  n_genes_down_eff <- n_genes_down
  if (method %in% c("zscore", "rank")) {
    if (n_genes > 0L && !is.null(signature_genes) && length(signature_genes) > 0L) {
      m_up <- tryCatch(match_genes(mat, signature_genes, use_aliases = TRUE)$found, error = function(e) character(0))
      hit_up_ok <- match(m_up, rownames(mat))
      hit_up_ok <- hit_up_ok[!is.na(hit_up_ok) & gene_ok[hit_up_ok]]
      if (length(hit_up_ok) > 0L && length(hit_up_ok) < n_genes_eff) {
        n_genes_eff <- length(hit_up_ok)
      }
    }
    if (n_genes_down > 0L && !is.null(signature_genes_down) && length(signature_genes_down) > 0L) {
      m_dn <- tryCatch(match_genes(mat, signature_genes_down, use_aliases = TRUE)$found, error = function(e) character(0))
      hit_dn_ok <- match(m_dn, rownames(mat))
      hit_dn_ok <- hit_dn_ok[!is.na(hit_dn_ok) & gene_ok[hit_dn_ok]]
      if (length(hit_dn_ok) > 0L && length(hit_dn_ok) < n_genes_down_eff) {
        n_genes_down_eff <- length(hit_dn_ok)
      }
    }
  }

  need_genes <- n_genes_eff + n_genes_down_eff
  pool_idx <- which(gene_ok & !(rows_up %in% exclude_up))
  pool_genes <- rownames(mat)[pool_idx]
  pool_size <- length(pool_genes)

  # Observed scores restricted to samples with a finite score and a known label
  .align_observed <- function(scores) {
    if (!is.null(names(scores))) {
      common <- intersect(names(scores), colnames(mat))
      s <- as.numeric(scores[common])
      r <- response[match(common, colnames(mat))]
    } else {
      s <- as.numeric(scores)
      r <- response
    }
    ok <- is.finite(s) & !is.na(r)
    list(scores = orient_score(s[ok], direction = direction), response = r[ok])
  }
  .score_observed <- function() {
    sig_use <- if (is.null(signature_genes)) exclude_genes else signature_genes
    score_signature(
      mat,
      genes = if (is.null(signature_genes_down) && is.null(weights)) sig_use else NULL,
      genes_up = if (!is.null(signature_genes_down) && is.null(weights)) sig_use else NULL,
      genes_down = if (!is.null(signature_genes_down) && is.null(weights)) signature_genes_down else NULL,
      weights = weights,
      method = method,
      min_genes = min_genes
    )
  }

  rho_cols <- which(!is.na(response))
  .found_rows <- function(genes) {
    if (length(genes) == 0L) {
      return(integer(0))
    }
    found <- tryCatch(match_genes(mat, genes, use_aliases = TRUE)$found, error = function(e) character(0))
    hit <- match(found, rownames(mat))
    hit[!is.na(hit)]
  }
  .rho_of_rows <- function(up, down) {
    .mean_intergene_cor(
      mat[c(up, down), rho_cols, drop = FALSE],
      signs = rep(c(1, -1), c(length(up), length(down)))
    )
  }
  rho_up <- if (n_genes > 0L) {
    .found_rows(if (is.null(signature_genes)) exclude_genes else signature_genes)
  } else {
    integer(0)
  }
  rho_dn <- if (n_genes_down > 0L) .found_rows(signature_genes_down) else integer(0)
  rho_bar_obs <- .rho_of_rows(rho_up, setdiff(rho_dn, rho_up))

  if (pool_size < need_genes) {
    # The label null needs no gene pool, so it is still reported.
    if (is.null(observed_scores)) {
      observed_scores <- tryCatch(.score_observed()$scores, error = function(e) NULL)
    }
    label_res <- if (is.null(observed_scores)) {
      list(null_p = NA_real_, null_aucs = numeric(0))
    } else {
      al <- .align_observed(observed_scores)
      .label_permutation_null(al$scores, al$response, n_perm = n_perm, seed = seed)
    }
    warning(
      "Null pool size (", pool_size, ") is below n_genes+n_genes_down (",
      need_genes, "); null permutation test skipped.",
      call. = FALSE
    )
    return(list(
      obs_auc = NA_real_,
      null_aucs = numeric(0),
      null_p = NA_real_,
      n_perm = as.integer(n_perm),
      n_genes = as.integer(n_genes),
      n_genes_effective = as.integer(n_genes_eff),
      pool_size = pool_size,
      universe_size = as.integer(universe_size),
      partial_background = partial_background,
      background_type = background_type,
      seed = seed,
      null_p_label = label_res$null_p,
      null_aucs_label = label_res$null_aucs,
      null_concordance = NA_character_,
      rho_bar_obs = rho_bar_obs,
      rho_bar_null = numeric(0),
      rho_bar_null_mean = NA_real_
    ))
  }

  # Gozlenen AUC
  if (is.null(observed_scores)) {
    scored <- .score_observed()
    if (isTRUE(scored$skipped) || is.null(scored$scores)) {
      stop("Observed signature could not be scored: ", scored$skip_reason, call. = FALSE)
    }
    observed_scores <- scored$scores
  }

  # Agirlikli imzalar icin up ve down agirlik buyukluklerini cozumle
  w_up_vec <- NULL
  w_dn_vec <- NULL
  if (!is.null(weights) && is.numeric(weights) && length(weights) > 0L && !is.null(names(weights))) {
    w_clean <- stats::setNames(as.numeric(weights), toupper(trimws(names(weights))))
    w_clean <- w_clean[nzchar(names(w_clean)) & is.finite(w_clean) & w_clean != 0]
    if (length(w_clean) > 0L) {
      pos_q <- names(w_clean)[w_clean > 0]
      neg_q <- names(w_clean)[w_clean < 0]
      if (length(pos_q) > 0L && n_genes_eff > 0L) {
        cov_p <- tryCatch(match_genes(mat, pos_q, use_aliases = TRUE), error = function(e) NULL)
        if (!is.null(cov_p) && length(cov_p$found) > 0L) {
          w_p <- abs(as.numeric(.resolve_found_weights(cov_p$found, w_clean, cov_p$alias_rescued)))
          w_p <- w_p[is.finite(w_p) & w_p > 0]
          if (length(w_p) > 0L) {
            w_up_vec <- rep_len(w_p, n_genes_eff)
          }
        }
      }
      if (length(neg_q) > 0L && n_genes_down_eff > 0L) {
        cov_n <- tryCatch(match_genes(mat, neg_q, use_aliases = TRUE), error = function(e) NULL)
        if (!is.null(cov_n) && length(cov_n$found) > 0L) {
          w_n <- abs(as.numeric(.resolve_found_weights(cov_n$found, w_clean, cov_n$alias_rescued)))
          w_n <- w_n[is.finite(w_n) & w_n > 0]
          if (length(w_n) > 0L) {
            w_dn_vec <- rep_len(w_n, n_genes_down_eff)
          }
        }
      }
    }
  }

  # Skor / yanit ortak ornekleri
  aligned <- .align_observed(observed_scores)
  obs_auc <- auc_mw(aligned$scores, aligned$response)
  label_res <- .label_permutation_null(
    aligned$scores, aligned$response,
    n_perm = n_perm, seed = seed
  )

  # Faz 4.6: 2D (5 Ortalama Ifade Quantile x 3 Gen SD/Dispersiyon Tertile) eslestirme
  # Breaks use the null pool only (exclude signature genes) so observed genes
  # do not shift quantile boundaries.
  pool_means <- row_mean[pool_idx]
  pool_sds <- row_sd[pool_idx]
  brks_mean <- unique(stats::quantile(
    pool_means[is.finite(pool_means)],
    probs = seq(0, 1, length.out = 6),
    na.rm = TRUE, names = FALSE
  ))
  brks_sd <- unique(stats::quantile(
    pool_sds[is.finite(pool_sds) & pool_sds > 0],
    probs = seq(0, 1, length.out = 4),
    na.rm = TRUE, names = FALSE
  ))

  pool_bins_mean <- NULL
  pool_bins_2d <- NULL
  sig_bins_mean <- NULL
  sig_bins_2d <- NULL
  sig_bins_down_mean <- NULL
  sig_bins_down_2d <- NULL
  has_sd_bins <- length(brks_sd) >= 2L

  match_up <- isTRUE(match_expression) && n_genes > 0L
  match_down <- isTRUE(match_expression) &&
    n_genes_down > 0L &&
    !is.null(signature_genes_down) &&
    length(signature_genes_down) > 0L

  if (length(brks_mean) < 2L) {
    match_up <- FALSE
    match_down <- FALSE
  } else {
    pool_bins_mean <- as.integer(cut(pool_means, breaks = brks_mean, include.lowest = TRUE, labels = FALSE))
    if (has_sd_bins) {
      pool_bins_sd <- as.integer(cut(pool_sds, breaks = brks_sd, include.lowest = TRUE, labels = FALSE))
      pool_bins_sd[is.na(pool_bins_sd)] <- 1L
      pool_bins_2d <- (pool_bins_mean - 1L) * 3L + pool_bins_sd
    } else {
      pool_bins_2d <- pool_bins_mean
    }
  }

  if (isTRUE(match_up)) {
    sig_ref <- if (is.null(signature_genes)) exclude_genes else signature_genes
    found_ref_up <- if (length(sig_ref) > 0L) {
      tryCatch(match_genes(mat, sig_ref, use_aliases = TRUE)$found, error = function(e) character(0))
    } else {
      character(0)
    }
    hit <- match(found_ref_up, rownames(mat))
    hit <- hit[!is.na(hit)]
    if (length(hit) == 0L) {
      warning("match_expression: no up signature genes found; falling back to random sampling.", call. = FALSE)
      match_up <- FALSE
    } else {
      sig_means <- row_mean[hit]
      sig_sds <- row_sd[hit]
      keep_s <- is.finite(sig_means)
      sig_means <- sig_means[keep_s]
      sig_sds <- sig_sds[keep_s]
      if (length(sig_means) == 0L) {
        warning("match_expression: up mean expression is NA; falling back to random sampling.", call. = FALSE)
        match_up <- FALSE
      } else {
        m_bins <- as.integer(cut(sig_means, breaks = brks_mean, include.lowest = TRUE, labels = FALSE))
        ok_b <- !is.na(m_bins)
        m_bins <- m_bins[ok_b]
        if (length(m_bins) == 0L) {
          warning("match_expression: sig_bins NA; falling back to random sampling.", call. = FALSE)
          match_up <- FALSE
        } else {
          sig_bins_mean <- m_bins
          if (has_sd_bins) {
            s_bins <- as.integer(cut(sig_sds[ok_b], breaks = brks_sd, include.lowest = TRUE, labels = FALSE))
            s_bins[is.na(s_bins)] <- 1L
            sig_bins_2d <- (m_bins - 1L) * 3L + s_bins
          } else {
            sig_bins_2d <- m_bins
          }
        }
      }
    }
  }

  if (isTRUE(match_down)) {
    found_ref_dn <- if (length(signature_genes_down) > 0L) {
      tryCatch(match_genes(mat, signature_genes_down, use_aliases = TRUE)$found, error = function(e) character(0))
    } else {
      character(0)
    }
    hit_dn <- match(found_ref_dn, rownames(mat))
    hit_dn <- hit_dn[!is.na(hit_dn)]
    if (length(hit_dn) == 0L) {
      warning("match_expression: no down signature genes found; falling back to random sampling.", call. = FALSE)
      match_down <- FALSE
    } else {
      sig_means_dn <- row_mean[hit_dn]
      sig_sds_dn <- row_sd[hit_dn]
      keep_sd <- is.finite(sig_means_dn)
      sig_means_dn <- sig_means_dn[keep_sd]
      sig_sds_dn <- sig_sds_dn[keep_sd]
      if (length(sig_means_dn) == 0L) {
        warning("match_expression: down mean expression is NA; falling back to random sampling.", call. = FALSE)
        match_down <- FALSE
      } else {
        m_bins_dn <- as.integer(cut(sig_means_dn, breaks = brks_mean, include.lowest = TRUE, labels = FALSE))
        ok_bd <- !is.na(m_bins_dn)
        m_bins_dn <- m_bins_dn[ok_bd]
        if (length(m_bins_dn) == 0L) {
          warning("match_expression: sig_bins_down NA; falling back to random sampling.", call. = FALSE)
          match_down <- FALSE
        } else {
          sig_bins_down_mean <- m_bins_dn
          if (has_sd_bins) {
            s_bins_dn <- as.integer(cut(sig_sds_dn[ok_bd], breaks = brks_sd, include.lowest = TRUE, labels = FALSE))
            s_bins_dn[is.na(s_bins_dn)] <- 1L
            sig_bins_down_2d <- (m_bins_dn - 1L) * 3L + s_bins_dn
          } else {
            sig_bins_down_2d <- m_bins_dn
          }
        }
      }
    }
  }

  # Skor / sira matrisi donguden once (satirlar `mat` ile ayni)
  rank_mat <- NULL
  N_j <- NULL
  score_mat <- NULL
  if (method == "ss_rank") {
    if (is.null(context$ss_rank)) {
      ss_ranks <- apply(mat, 2L, function(x) {
        rank(x, ties.method = "average", na.last = "keep")
      })
      context$ss_rank <- matrix(ss_ranks, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
      context$ss_n <- colSums(!is.na(mat))
    }
    rank_mat <- context$ss_rank
    N_j <- context$ss_n
  } else {
    score_mat <- .null_context_scores(context, mat, method)
    if (method == "rank" && is.null(context$rank_rows)) {
      context$rank_rows <- .rank_rows(mat)
    }
  }

  .sample_matched_arm <- function(n_need, bins_2d, bins_mean, already_picked) {
    if (n_need < 1L) {
      return(character(0))
    }
    avail <- setdiff(pool_genes, already_picked)
    if (length(avail) < n_need) {
      return(NULL)
    }
    picked <- character(0)
    for (idx_b in seq_along(bins_2d)) {
      if (length(picked) >= n_need) {
        break
      }
      bn2 <- bins_2d[idx_b]
      bn1 <- if (!is.null(bins_mean) && length(bins_mean) >= idx_b) bins_mean[idx_b] else NA_integer_
      # Oncelikle 2D (ortalama + SD) hucresinden aday sec
      cand_idx <- which(
        !is.na(pool_bins_2d) &
          pool_bins_2d == bn2 &
          pool_genes %in% avail &
          !(pool_genes %in% picked)
      )
      # 2D hucrede aday yoksa ayni ortalama ifade quantile (1D) hucresine geri don
      if (length(cand_idx) == 0L && !is.na(bn1)) {
        cand_idx <- which(
          !is.na(pool_bins_mean) &
            pool_bins_mean == bn1 &
            pool_genes %in% avail &
            !(pool_genes %in% picked)
        )
      }
      cand <- pool_genes[cand_idx]
      # Adjacent mean-quantile neighbors only (never unrestricted full-pool)
      if (length(cand) == 0L && !is.na(bn1) && !is.null(pool_bins_mean)) {
        neigh <- unique(c(bn1 - 1L, bn1 + 1L))
        neigh <- neigh[neigh >= 1L & neigh <= max(pool_bins_mean, na.rm = TRUE)]
        cand_idx <- which(
          !is.na(pool_bins_mean) &
            pool_bins_mean %in% neigh &
            pool_genes %in% avail &
            !(pool_genes %in% picked)
        )
        cand <- pool_genes[cand_idx]
      }
      if (length(cand) == 0L) {
        return(NULL)
      }
      picked <- c(picked, sample(cand, size = 1L))
    }
    if (length(picked) < n_need) {
      # Fill only from the union of requested 1D mean bins (not the full pool)
      bin_allow <- if (!is.null(bins_mean) && length(bins_mean) > 0L) {
        unique(as.integer(bins_mean[!is.na(bins_mean)]))
      } else {
        integer(0)
      }
      extra_idx <- if (length(bin_allow) > 0L && !is.null(pool_bins_mean)) {
        which(
          !is.na(pool_bins_mean) &
            pool_bins_mean %in% bin_allow &
            pool_genes %in% setdiff(avail, picked)
        )
      } else {
        integer(0)
      }
      extra <- pool_genes[extra_idx]
      need <- n_need - length(picked)
      if (length(extra) < need) {
        return(NULL)
      }
      picked <- c(picked, sample(extra, size = need))
    }
    picked[seq_len(n_need)]
  }

  # Unmatched draws can work on positions in `pool_genes` instead of gene names.
  # sample(x, k) is x[sample.int(length(x), k)], so the draws and the RNG stream
  # are the same; only the repeated name lookup over the whole matrix is avoided.
  # Duplicated gene names need the name-based path (a name maps to its first row).
  use_index <- !isTRUE(match_up) && !isTRUE(match_down) &&
    method != "ss_rank" && anyDuplicated(rownames(mat)) == 0L

  .pick_null_index <- function() {
    up <- if (n_genes_eff > 0L) sample.int(pool_size, n_genes_eff) else integer(0)
    down <- integer(0)
    if (n_genes_down_eff > 0L) {
      # Same as seq_len(pool_size)[-up][draw], without building that vector
      down <- sample.int(pool_size - length(up), n_genes_down_eff)
      for (u in sort(up)) {
        down <- down + (down >= u)
      }
    }
    list(up = up, down = down)
  }

  # Rows of `mat` / `score_mat` for a draw given as pool positions or gene names
  .score_rows <- function(genes) {
    pool_idx[if (is.integer(genes)) genes else match(genes, pool_genes)]
  }
  .rho_rows <- function(genes) {
    if (is.integer(genes)) pool_idx[genes] else match(genes, rownames(mat))
  }

  .pick_null_genes <- function() {
    if (use_index) {
      return(.pick_null_index())
    }
    if (n_genes_eff > 0L) {
      if (isTRUE(match_up) && !is.null(sig_bins_2d)) {
        picked_up <- .sample_matched_arm(n_genes_eff, sig_bins_2d, sig_bins_mean, character(0))
        if (is.null(picked_up)) {
          return(NULL)
        }
      } else {
        picked_up <- sample(pool_genes, size = n_genes_eff, replace = FALSE)
      }
    } else {
      picked_up <- character(0)
    }

    if (n_genes_down_eff > 0L) {
      if (isTRUE(match_down) && !is.null(sig_bins_down_2d)) {
        picked_down <- .sample_matched_arm(n_genes_down_eff, sig_bins_down_2d, sig_bins_down_mean, picked_up)
        if (is.null(picked_down)) {
          return(NULL)
        }
      } else {
        rem <- setdiff(pool_genes, picked_up)
        if (length(rem) < n_genes_down_eff) {
          return(NULL)
        }
        picked_down <- sample(rem, size = n_genes_down_eff, replace = FALSE)
      }
    } else {
      picked_down <- character(0)
    }
    list(up = picked_up, down = picked_down)
  }

  .arm_scores <- function(gene_names) {
    if (length(gene_names) == 0L) {
      return(NULL)
    }
    row_idx <- .score_rows(gene_names)
    if (anyNA(row_idx)) {
      return(NULL)
    }
    if (method == "rank") {
      return(.stabilize_rank_scores(
        .rank_mean_scores(context$rank_rows$ranks, context$rank_rows$n_obs, row_idx)
      ))
    }
    sub <- score_mat[row_idx, , drop = FALSE]
    if (method == "median") {
      out <- apply(sub, 2L, function(x) {
        if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
      })
    } else {
      out <- colMeans(sub, na.rm = TRUE)
      out[colSums(!is.na(sub)) == 0L] <- NA_real_
    }
    out
  }

  .null_weights <- function(n_up, n_down) {
    c(
      if (is.null(w_up_vec)) rep(1, n_up) else rep_len(abs(as.numeric(w_up_vec)), n_up),
      if (is.null(w_dn_vec)) rep(-1, n_down) else -rep_len(abs(as.numeric(w_dn_vec)), n_down)
    )
  }

  .weighted_linear_scores <- function(genes_up_pick, genes_dn_pick) {
    all_pick <- c(genes_up_pick, genes_dn_pick)
    if (length(all_pick) == 0L) {
      return(NULL)
    }
    row_idx <- .score_rows(all_pick)
    if (anyNA(row_idx)) {
      return(NULL)
    }
    sub <- score_mat[row_idx, , drop = FALSE]
    w <- .null_weights(length(genes_up_pick), length(genes_dn_pick))
    total_abs_w <- sum(abs(w))

    if (method == "median") {
      out <- apply(sub, 2L, function(x) {
        ok <- is.finite(x) & is.finite(w) & (w != 0)
        if (!any(ok)) return(NA_real_)
        w_ok <- w[ok]
        x_ok <- x[ok]
        vals <- sign(w_ok) * x_ok
        absw <- abs(w_ok)
        ord <- order(vals)
        vals <- vals[ord]
        absw <- absw[ord] / sum(absw)
        csum <- cumsum(absw)
        idx <- which(csum >= 0.5)[1]
        vals[idx] * total_abs_w
      })
      return(out)
    }

    w_mat <- matrix(w, nrow = nrow(sub), ncol = ncol(sub))
    abs_w_mat <- abs(w_mat)
    ok_mat <- is.finite(sub)
    w_mat[!ok_mat] <- 0
    abs_w_mat[!ok_mat] <- 0
    denom <- colSums(abs_w_mat)
    scale_fac <- ifelse(denom > 0 & total_abs_w > 0, total_abs_w / denom, 1)
    out <- colSums(sub * w_mat) * scale_fac
    out[colSums(ok_mat) == 0L] <- NA_real_
    if (method == "rank") {
      out <- .stabilize_rank_scores(out)
    }
    out
  }

  has_continuous_weights <- !is.null(w_up_vec) || !is.null(w_dn_vec)

  .scores_from_pick <- function(picked) {
    if (method == "ss_rank") {
      has_up <- length(picked$up) > 0L
      has_down <- length(picked$down) > 0L
      s_up <- if (has_up) {
        .ss_rank_arm(rank_mat, picked$up, N_j, reverse = FALSE, arm_weights = w_up_vec)
      } else {
        rep(0, ncol(mat))
      }
      s_down <- if (has_down) {
        .ss_rank_arm(rank_mat, picked$down, N_j, reverse = TRUE, arm_weights = w_dn_vec)
      } else {
        rep(0, ncol(mat))
      }
      scores <- if (has_up && has_down) {
        if (isTRUE(has_continuous_weights)) {
          sum_up <- if (!is.null(w_up_vec)) sum(abs(w_up_vec), na.rm = TRUE) else length(picked$up)
          sum_dn <- if (!is.null(w_dn_vec)) sum(abs(w_dn_vec), na.rm = TRUE) else length(picked$down)
          tot <- sum_up + sum_dn
          if (tot > 0) (sum_up * s_up + sum_dn * s_down) / tot else (s_up + s_down)
        } else {
          s_up + s_down
        }
      } else if (has_up) {
        s_up
      } else if (has_down) {
        s_down
      } else {
        return(NULL)
      }
      return(scores)
    }

    if (isTRUE(has_continuous_weights)) {
      return(.weighted_linear_scores(picked$up, picked$down))
    }

    scores_up <- .arm_scores(picked$up)
    scores_dn <- .arm_scores(picked$down)
    if (!is.null(scores_up) && !is.null(scores_dn)) {
      scores <- scores_up - scores_dn
    } else if (!is.null(scores_up)) {
      scores <- scores_up
    } else if (!is.null(scores_dn)) {
      scores <- -scores_dn
    } else {
      return(NULL)
    }
    scores
  }

  # All draws first (one RNG stream), then scoring in blocks. colMeans() and
  # colSums() run on gene x draw x sample arrays, so every sum has the same order
  # of terms as for a single draw and ties are kept exactly.
  picks <- withr::with_seed(seed, lapply(seq_len(n_perm), function(b) .pick_null_genes()))
  failed <- vapply(picks, is.null, logical(1))
  match_failed <- sum(failed)
  picks <- picks[!failed]

  known <- context$known
  y_known <- response[known]
  block_ok <- method %in% c("mean", "zscore", "rank")
  unit_mat <- .null_context_unit(context, mat)
  unit_ok <- context$unit_ok
  signs <- rep(c(1, -1), c(n_genes_eff, n_genes_down_eff))
  .block_rows <- function(block, arm, rows_of) {
    vapply(block, function(p) rows_of(p[[arm]]), integer(length(block[[1L]][[arm]])))
  }
  .both_arms <- function(block, rows_of) {
    rbind(
      matrix(.block_rows(block, "up", rows_of), ncol = length(block)),
      matrix(.block_rows(block, "down", rows_of), ncol = length(block))
    )
  }
  .block_array <- function(m, rows, n_draw) {
    x <- m[as.vector(rows), , drop = FALSE]
    dim(x) <- c(length(rows) / n_draw, n_draw, ncol(m))
    x
  }
  .block_arm <- function(block, arm) {
    if (length(block[[1L]][[arm]]) == 0L) {
      return(NULL)
    }
    rows <- .block_rows(block, arm, .score_rows)
    if (method == "rank") {
      n_draw <- length(block)
      out <- matrix(NA_real_, n_draw, ncol(mat))
      for (b in seq_len(n_draw)) {
        out[b, ] <- .stabilize_rank_scores(.rank_mean_scores(
          context$rank_rows$ranks, context$rank_rows$n_obs, rows[, b]
        ))
      }
      return(out)
    }
    colMeans(.block_array(score_mat, rows, length(block)), na.rm = TRUE)
  }
  .block_scores <- function(block) {
    if (block_ok && !has_continuous_weights) {
      up <- .block_arm(block, "up")
      down <- .block_arm(block, "down")
      return(if (is.null(down)) up else if (is.null(up)) -down else up - down)
    }
    if (block_ok) {
      w <- .null_weights(n_genes_eff, n_genes_down_eff)
      x <- .block_array(score_mat, .both_arms(block, .score_rows), length(block))
      if (all(is.finite(x))) {
        out <- colSums(x * w) * (sum(abs(w)) / colSums(matrix(abs(w))))
        if (method == "rank") {
          out <- .stabilize_rank_scores(out)
        }
        return(out)
      }
    }
    out <- vapply(block, .scores_from_pick, numeric(ncol(mat)))
    t(matrix(out, nrow = ncol(mat)))
  }
  .block_rho <- function(block) {
    k <- length(signs)
    if (k < 2L || length(known) < 3L) {
      return(rep(NA_real_, length(block)))
    }
    rows <- .both_arms(block, .rho_rows)
    ok <- colSums(!matrix(unit_ok[rows], nrow = k)) == 0L
    out <- rep(NA_real_, length(block))
    if (any(ok)) {
      z <- .block_array(unit_mat, rows[, ok, drop = FALSE], sum(ok))
      out[ok] <- (rowSums(colSums(z * signs)^2) - k) / (k * (k - 1))
    }
    for (b in which(!ok)) {
      out[b] <- .rho_of_rows(.rho_rows(block[[b]]$up), .rho_rows(block[[b]]$down))
    }
    out
  }

  null_aucs <- rep(NA_real_, length(picks))
  rho_bar_null <- rep(NA_real_, length(picks))
  block_size <- max(1L, min(100L, as.integer(2e6 / (need_genes * ncol(mat)))))
  for (start in seq.int(1L, by = block_size, length.out = ceiling(length(picks) / block_size))) {
    idx <- start:min(length(picks), start + block_size - 1L)
    block <- picks[idx]
    scores <- .block_scores(block)[, known, drop = FALSE]
    if (direction == ">") {
      scores <- -scores
    }
    enough <- rowSums(is.finite(scores)) >= 2L
    null_aucs[idx][enough] <- .auc_mw_block(scores[enough, , drop = FALSE], y_known)
    rho_bar_null[idx][enough] <- .block_rho(block)[enough]
  }

  null_aucs <- null_aucs[is.finite(null_aucs)]
  rho_bar_null <- rho_bar_null[is.finite(rho_bar_null)]
  B <- length(null_aucs)
  if (B == 0L || !is.finite(obs_auc)) {
    null_p <- NA_real_
  } else {
    k <- sum(null_aucs >= obs_auc)
    null_p <- (k + 1) / (B + 1)
  }

  list(
    obs_auc = obs_auc,
    null_aucs = null_aucs,
    null_p = null_p,
    n_perm = as.integer(n_perm),
    n_genes = as.integer(n_genes),
    n_genes_effective = as.integer(n_genes_eff),
    pool_size = pool_size,
    universe_size = as.integer(universe_size),
    partial_background = partial_background,
    background_type = background_type,
    match_failed = as.integer(match_failed),
    seed = seed,
    null_p_label = label_res$null_p,
    null_aucs_label = label_res$null_aucs,
    null_concordance = .classify_null_concordance(
      null_p, label_res$null_p,
      n_perm = min(B, length(label_res$null_aucs))
    ),
    rho_bar_obs = rho_bar_obs,
    rho_bar_null = rho_bar_null,
    rho_bar_null_mean = if (length(rho_bar_null) > 0L) mean(rho_bar_null) else NA_real_
  )
}

#' Self-contained null: permute labels, keep the signature score fixed
#'
#' `scores` must already be oriented (higher = responder). Uses its own RNG
#' stream so the competitive null draws are unaffected.
#'
#' @noRd
.label_permutation_null <- function(scores, response, n_perm = 1000L, seed = 42L) {
  empty <- list(null_p = NA_real_, null_aucs = numeric(0))
  obs_auc <- auc_mw(scores, response)
  n_perm <- as.integer(n_perm)
  if (!is.finite(obs_auc) || is.na(n_perm) || n_perm < 1L) {
    return(empty)
  }
  ranks <- rank(scores, ties.method = "average")
  n_pos <- sum(response == 1L)
  n_neg <- sum(response == 0L)
  # Permuting labels with fixed class sizes = drawing which ranks are positive
  r_pos <- withr::with_seed(
    .cell_seed(seed, "label_permutation", "", ""),
    vapply(seq_len(n_perm), function(b) {
      sum(ranks[sample.int(length(ranks), n_pos)])
    }, numeric(1))
  )
  null_aucs <- (r_pos - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
  list(
    null_p = (sum(null_aucs >= obs_auc) + 1) / (n_perm + 1),
    null_aucs = null_aucs
  )
}

#' Mean pairwise Pearson correlation between genes (rows)
#'
#' Closed form for complete data: with unit-norm centered rows z_i,
#' sum_{i != j} s_i s_j r_ij = ||sum_i s_i z_i||^2 - k.
#' Constant genes are dropped; missing values use pairwise-complete `cor()`.
#'
#' @noRd
.mean_intergene_cor <- function(x, signs = rep(1, nrow(x))) {
  if (ncol(x) < 3L) {
    return(NA_real_)
  }
  x[!is.finite(x)] <- NA_real_
  centered <- x - rowMeans(x, na.rm = TRUE)
  norms <- sqrt(rowSums(centered^2, na.rm = TRUE))
  keep <- is.finite(norms) & norms > 0
  k <- sum(keep)
  if (k < 2L) {
    return(NA_real_)
  }
  signs <- signs[keep]
  if (anyNA(x[keep, , drop = FALSE])) {
    r <- suppressWarnings(stats::cor(t(x[keep, , drop = FALSE]), use = "pairwise.complete.obs"))
    r <- r * outer(signs, signs)
    vals <- r[upper.tri(r)]
    vals <- vals[is.finite(vals)]
    return(if (length(vals) > 0L) mean(vals) else NA_real_)
  }
  z_sum <- colSums(centered[keep, , drop = FALSE] / norms[keep] * signs)
  (sum(z_sum^2) - k) / (k * (k - 1))
}

#' Compare competitive and label-permutation raw p-values
#'
#' @noRd
.classify_null_concordance <- function(p_competitive, p_label, n_perm = Inf, alpha = 0.05) {
  tol <- 1e-12
  if (!is.finite(p_competitive) || !is.finite(p_label) || 1 / (n_perm + 1) > alpha + tol) {
    return(NA_character_)
  }
  comp <- p_competitive <= alpha + tol
  lab <- p_label <= alpha + tol
  if (comp && lab) {
    "both_significant"
  } else if (comp) {
    "competitive_only"
  } else if (lab) {
    "label_only"
  } else {
    "neither_significant"
  }
}
