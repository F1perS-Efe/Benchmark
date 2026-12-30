#' Cross-cohort transfer of a signature cutoff
#'
#' For every signature and ordered cohort pair, learns a cutoff on the training
#' cohort and applies it unchanged to the test cohort. AUC depends only on the
#' ranking of samples, so it can hold up across cohorts while a fixed cutoff
#' fails. This function measures that gap.
#'
#' @details
#' **Orientation.** Scores are oriented with [orient_score()] so that higher
#' means predicted responder. A sample is called positive when its score is at
#' or above the cutoff. An AUC below 0.5 is never flipped.
#'
#' **Cutoff strategies.** `"youden"` maximizes sensitivity + specificity - 1
#' over midpoints between adjacent distinct scores; ties go to the cutoff
#' nearest the cohort's median score. `"fixed_specificity"` maximizes
#' sensitivity among cutoffs whose specificity is at least `target_specificity`.
#'
#' **Raw and standardized transfer.** Raw transfer applies the training cutoff to
#' the test scores as they are. Standardized (`_z`) transfer first centers and
#' scales each cohort by its own mean and SD. It uses no test labels to compute
#' them, but it needs the whole test cohort, so it cannot be applied to a single
#' new patient. It also assumes a similar case mix: a different responder
#' fraction moves the cohort mean and can make standardized transfer worse.
#' Samples without a usable response are removed first, as in [run_benchmark()].
#'
#' **Reference values.** `oracle_ba` uses the cutoff learned on the test cohort
#' itself and is optimistic: in small cohorts it exceeds 0.5 even without any
#' signal. `oracle_cv_ba` learns the same kind of cutoff by repeated stratified
#' cross-validation inside the test cohort. `transfer_drop_*` is relative to the
#' former and `transfer_drop_cv_*` to the latter. Flags use the latter.
#'
#' **Flags.** `threshold_shift_flag` is `TRUE` when both AUCs are at least
#' `auc_min`, `transfer_drop_cv_raw` is at least `drop_threshold`, and the upper
#' bootstrap limit of the transferred balanced accuracy is below `oracle_cv_ba`.
#' The interval resamples both cohorts and relearns the cutoff each time, but
#' the uncertainty of `oracle_cv_ba` itself is not included.
#' `threshold_shift_flag_z` is the same for standardized transfer.
#' `transfer_status` describes the pattern:
#' * `not_informative`: an AUC is below `auc_min`, so there is no signal to transfer
#' * `no_shift_detected`: neither drop reaches `drop_threshold`; in small cohorts
#'   this is not evidence that the cutoff is portable
#' * `scale_shift`: raw transfer fails and standardization restores it
#' * `distribution_shift`: both fail
#' * `standardization_harms`: only standardized transfer fails
#' * `inconclusive`: a drop is large but not supported by its interval. If
#'   `threshold_shift_flag` is `TRUE`, the raw failure itself is supported and
#'   only its cause (scale or distribution) is unclear.
#'
#' **Scoring method.** Only `"mean"` and `"median"` give scores on the absolute
#' expression scale. `"zscore"` and `"rank"` are already relative to the cohort,
#' so their "raw" transfer hides scale differences (see `score_scale`).
#'
#' Pairs share cohorts and are not independent, so no pooled p-value is given.
#'
#' @param datasets Named list of at least two datasets.
#' @param signatures Named list of signature definitions.
#' @param method Scoring method. Default `"mean"`.
#' @param threshold_strategy `"youden"` (default) or `"fixed_specificity"`.
#' @param target_specificity Specificity required by `"fixed_specificity"`.
#' @param direction Default direction for signatures that do not define one.
#' @param min_genes Minimum number of matched genes.
#' @param coverage_threshold,invalid_coverage Gene coverage limits (0-1).
#' @param apply_log2,sd_handling Passed to cohort preparation as in
#'   [run_benchmark()].
#' @param auc_min Minimum train and test AUC for a pair to be informative.
#' @param drop_threshold Loss of balanced accuracy treated as relevant.
#' @param collapse_threshold A transfer is `collapsed` when sensitivity or
#'   specificity is at or below this value.
#' @param n_boot Bootstrap repeats (`0` disables intervals and therefore flags).
#' @param cv_folds,cv_repeats Folds and repeats for `oracle_cv_ba`.
#' @param seed RNG seed. The global RNG state is preserved.
#'
#' @return A list with
#' * `pairs`: one row per signature and ordered cohort pair
#' * `summary`: descriptive medians and counts per signature (`scope =
#'   "signature"`), over all non-control signatures (`"overall"`), and with each
#'   cohort left out in turn (`"leave_one_cohort_out"`). Low-coverage pairs and
#'   pairs with a cohort the signature was derived from are left out.
#' * `skipped`: signature and cohort combinations without a usable score
#' * `params`: the settings used
#' @seealso [plot_threshold_transfer()]
#' @examples
#' set.seed(1)
#' make <- function(shift) {
#'   y <- rep(c(1, 0), each = 30)
#'   expr <- matrix(rnorm(5 * 60, mean = 6 + shift), 5) + rep(y, each = 5)
#'   dimnames(expr) <- list(paste0("G", 1:5), paste0("S", 1:60))
#'   list(
#'     expr = expr,
#'     sample_meta = data.frame(
#'       sample_id = colnames(expr), response_label = ifelse(y == 1, "CR", "PD")
#'     ),
#'     info = list(scale = "log2", normalization = "synthetic")
#'   )
#' }
#' tt <- cross_cohort_transfer(
#'   list(A = make(0), B = make(4)), list(SIG = paste0("G", 1:5)),
#'   n_boot = 50, cv_repeats = 2
#' )
#' tt$pairs[, c("train_cohort", "test_cohort", "test_auc", "ba_raw", "ba_z",
#'              "oracle_cv_ba", "transfer_status")]
#' @export
cross_cohort_transfer <- function(datasets,
                                  signatures,
                                  method = "mean",
                                  threshold_strategy = c("youden", "fixed_specificity"),
                                  target_specificity = 0.90,
                                  direction = "<",
                                  min_genes = 3L,
                                  coverage_threshold = 0.70,
                                  invalid_coverage = 0.20,
                                  apply_log2 = TRUE,
                                  sd_handling = "exclude",
                                  auc_min = 0.60,
                                  drop_threshold = 0.10,
                                  collapse_threshold = 0.10,
                                  n_boot = 500L,
                                  cv_folds = 5L,
                                  cv_repeats = 20L,
                                  seed = 42L) {
  threshold_strategy <- match.arg(threshold_strategy)
  method <- match.arg(method, c("mean", "zscore", "median", "rank", "ss_rank"))
  .check_named_list(signatures, "signatures", 1L)
  .check_named_list(datasets, "datasets", 2L)
  if (!is.numeric(target_specificity) || length(target_specificity) != 1L ||
      !isTRUE(target_specificity > 0 && target_specificity < 1)) {
    stop("`target_specificity` must be a single number between 0 and 1.", call. = FALSE)
  }
  n_boot <- as.integer(n_boot)[1]
  cv_folds <- as.integer(cv_folds)[1]
  cv_repeats <- as.integer(cv_repeats)[1]
  if (is.na(n_boot) || n_boot < 0L) {
    stop("`n_boot` must be a non-negative integer.", call. = FALSE)
  }
  if (is.na(cv_folds) || cv_folds < 2L || is.na(cv_repeats) || cv_repeats < 1L) {
    stop("`cv_folds` must be at least 2 and `cv_repeats` at least 1.", call. = FALSE)
  }

  learn <- function(s, y) .learn_cutoff(s, y, threshold_strategy, target_specificity)
  score_scale <- switch(
    method,
    mean = , median = "absolute",
    zscore = , rank = "cohort_relative",
    ss_rank = "within_sample"
  )

  # Everything learned from a cohort is computed from that cohort alone
  cells <- list()
  norms <- stats::setNames(rep("unknown", length(datasets)), names(datasets))
  skipped <- list()
  skip <- function(sig, cohort, reason) {
    skipped[[length(skipped) + 1L]] <<- data.frame(
      signature = sig, cohort = cohort, reason = reason, stringsAsFactors = FALSE
    )
  }
  for (ds_name in names(datasets)) {
    prep <- tryCatch(
      .prepare_cohort(
        datasets[[ds_name]], name = ds_name,
        apply_log2 = apply_log2, sd_handling = sd_handling
      ),
      error = function(e) e
    )
    if (inherits(prep, "error")) {
      for (sn in names(signatures)) skip(sn, ds_name, conditionMessage(prep))
      next
    }
    nrm <- as.character(prep$ds$info$normalization)
    if (length(nrm) > 0L && !is.na(nrm[1]) && nzchar(nrm[1])) norms[[ds_name]] <- nrm[1]

    for (sn in names(signatures)) {
      cell <- tryCatch(
        .transfer_cell(
          prep, signatures[[sn]], sn, ds_name, method, direction, min_genes,
          learn, n_boot, cv_folds, cv_repeats, seed
        ),
        error = function(e) e
      )
      if (inherits(cell, "error")) {
        skip(sn, ds_name, conditionMessage(cell))
      } else {
        cells[[sn]][[ds_name]] <- cell
      }
    }
  }

  known <- unique(norms[norms != "unknown"])
  if (identical(score_scale, "absolute") && length(known) > 1L) {
    warning(
      "Datasets have heterogeneous normalizations: ", paste(known, collapse = ", "),
      ". A raw cutoff is not expected to transfer between them.",
      call. = FALSE
    )
  }

  rows <- list()
  for (sn in names(cells)) {
    cc <- cells[[sn]]
    for (a in names(cc)) {
      for (b in setdiff(names(cc), a)) {
        rows[[length(rows) + 1L]] <- .transfer_pair(
          cc[[a]], cc[[b]], sn, a, b, method, score_scale, norms,
          coverage_threshold, invalid_coverage,
          auc_min, drop_threshold, collapse_threshold
        )
      }
    }
  }
  pairs <- if (length(rows) > 0L) do.call(rbind, rows) else data.frame()
  list(
    pairs = pairs,
    summary = .transfer_summary(pairs),
    skipped = if (length(skipped) > 0L) {
      do.call(rbind, skipped)
    } else {
      data.frame(signature = character(), cohort = character(), reason = character())
    },
    params = list(
      method = method, score_scale = score_scale,
      threshold_strategy = threshold_strategy, target_specificity = target_specificity,
      sd_handling = sd_handling, coverage_threshold = coverage_threshold,
      auc_min = auc_min, drop_threshold = drop_threshold,
      collapse_threshold = collapse_threshold, n_boot = n_boot,
      cv_folds = cv_folds, cv_repeats = cv_repeats, seed = seed
    )
  )
}

#' @noRd
.check_named_list <- function(x, arg, min_len) {
  if (!is.list(x) || length(x) < min_len || is.null(names(x)) ||
      any(!nzchar(names(x))) || anyDuplicated(names(x)) > 0L) {
    stop(
      "`", arg, "` must be a list of at least ", min_len,
      " element(s) with unique names.",
      call. = FALSE
    )
  }
}

#' Learn a cutoff for oriented scores (positive call: score >= cutoff)
#'
#' @return A finite cutoff, or `NA` when none exists (constant scores, or no
#'   cutoff reaches the target specificity).
#' @noRd
.learn_cutoff <- function(s, y, strategy = "youden", target_specificity = 0.90) {
  o <- order(s)
  v <- s[o]
  pos <- y[o] == 1L
  n1 <- sum(pos)
  n0 <- length(pos) - n1
  gap <- which(diff(v) > 0)
  if (n1 == 0L || n0 == 0L || length(gap) == 0L) {
    return(NA_real_)
  }
  sens <- (n1 - cumsum(pos)[gap]) / n1
  spec <- cumsum(!pos)[gap] / n0
  mid <- v[gap] + (v[gap + 1L] - v[gap]) / 2
  # Adjacent floating-point numbers can have a midpoint equal to the lower one
  mid <- ifelse(mid > v[gap], mid, v[gap + 1L])
  crit <- sens + spec
  if (identical(strategy, "fixed_specificity")) {
    crit <- ifelse(spec >= target_specificity - 1e-12, sens + spec * 1e-6, -Inf)
    if (all(crit == -Inf)) {
      return(NA_real_)
    }
  }
  best <- which(crit >= max(crit) - 1e-12)
  mid[best[which.min(abs(mid[best] - stats::median(v)))]]
}

#' Sensitivity, specificity and balanced accuracy at a cutoff
#'
#' @noRd
.cutoff_metrics <- function(s, y, cutoff) {
  sens <- mean(s[y == 1L] >= cutoff)
  spec <- mean(s[y == 0L] < cutoff)
  c(sens = sens, spec = spec, ba = (sens + spec) / 2, youden = sens + spec - 1)
}

#' Balanced accuracy with the cutoff learned by repeated stratified CV
#'
#' Predictions are pooled over folds within a repeat.
#'
#' @return Balanced accuracy per repeat.
#' @noRd
.cv_cutoff_ba <- function(s, y, learn, folds, repeats) {
  k <- min(folds, sum(y == 1L), sum(y == 0L))
  if (k < 2L) {
    return(rep(NA_real_, repeats))
  }
  vapply(seq_len(repeats), function(r) {
    fold <- integer(length(y))
    for (cl in 0:1) {
      i <- which(y == cl)
      fold[i] <- sample(rep_len(seq_len(k), length(i)))
    }
    cut <- vapply(seq_len(k), function(f) learn(s[fold != f], y[fold != f]), numeric(1))
    call <- s >= cut[fold]
    (mean(call[y == 1L]) + mean(!call[y == 0L])) / 2
  }, numeric(1))
}

#' Score one cohort and learn everything that depends on it alone
#'
#' @noRd
.transfer_cell <- function(prep, sig, sig_name, ds_name, method, direction, min_genes,
                           learn, n_boot, cv_folds, cv_repeats, seed) {
  sig <- .as_signature(sig, name = sig_name)
  compat <- sig$scoring_compatibility
  if (!is.null(compat) && !(method %in% as.character(compat))) {
    stop("Method '", method, "' is incompatible with this signature.", call. = FALSE)
  }
  scored <- suppressWarnings(score_signature(
    prep$expr_kept,
    genes = sig$genes, genes_up = sig$genes_up, genes_down = sig$genes_down,
    weights = sig$weights, method = method,
    min_genes = .resolve_min_genes(sig, default = min_genes)
  ))
  if (isTRUE(scored$skipped)) {
    stop(scored$skip_reason, call. = FALSE)
  }
  ids <- intersect(names(scored$scores), names(prep$y_kept))
  ids <- ids[is.finite(scored$scores[ids]) & !is.na(prep$y_kept[ids])]
  y <- unname(prep$y_kept[ids])
  s <- unname(orient_score(
    scored$scores[ids], .normalize_roc_direction(sig$direction, default = direction)
  ))
  if (length(unique(y)) < 2L) {
    stop("Single response class remaining (no cutoff can be learned).", call. = FALSE)
  }
  if (length(unique(s)) < 2L) {
    stop("Constant score (no cutoff can be learned).", call. = FALSE)
  }
  cutoff <- learn(s, y)
  if (is.na(cutoff)) {
    stop("No cutoff reaches the target specificity.", call. = FALSE)
  }
  roc <- roc_auc(s, y, direction = "<")

  run <- function() {
    cv <- .cv_cutoff_ba(s, y, learn, cv_folds, cv_repeats)
    i1 <- which(y == 1L)
    i0 <- which(y == 0L)
    pick <- function(i) matrix(i[sample.int(length(i), length(i) * n_boot, TRUE)], length(i))
    b1 <- pick(i1)
    b0 <- pick(i0)
    stat <- vapply(seq_len(n_boot), function(r) {
      sb <- s[c(b1[, r], b0[, r])]
      c(learn(sb, rep(1:0, c(length(i1), length(i0)))), mean(sb), stats::sd(sb))
    }, numeric(3))
    list(
      cv = cv,
      pos = matrix(s[b1], length(i1)), neg = matrix(s[b0], length(i0)),
      cutoff = stat[1, ], mean = stat[2, ], sd = stat[3, ]
    )
  }
  cell_seed <- .cell_seed(seed, ds_name, sig_name, paste0("transfer-", method))
  boot <- if (is.null(cell_seed)) run() else withr::with_seed(cell_seed, run())

  derived <- if (is.null(sig$derived_from)) {
    NA
  } else {
    tolower(ds_name) %in% tolower(as.character(sig$derived_from))
  }
  list(
    s = s, y = y, cutoff = cutoff, mean = mean(s), sd = stats::sd(s),
    oracle = .cutoff_metrics(s, y, cutoff), roc = roc, boot = boot,
    coverage_pct = scored$coverage$coverage_pct,
    found = toupper(scored$coverage$found), derived = derived
  )
}

#' Apply the cutoff of cohort `a` to cohort `b`
#'
#' @noRd
.transfer_pair <- function(a, b, sig, train, test, method, score_scale, norms,
                           coverage_threshold, invalid_coverage,
                           auc_min, drop_threshold, collapse_threshold) {
  cutoff_z <- (a$cutoff - a$mean) / a$sd
  raw <- .cutoff_metrics(b$s, b$y, a$cutoff)
  z <- .cutoff_metrics(b$s, b$y, b$mean + b$sd * cutoff_z)

  # Bootstrap: train resample r is paired with an independent test resample r
  boot_ba <- function(cut) {
    (colMeans(sweep(b$boot$pos, 2L, cut, ">=")) + colMeans(sweep(b$boot$neg, 2L, cut, "<"))) / 2
  }
  ci <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) < 20L) c(NA_real_, NA_real_) else unname(stats::quantile(x, c(0.025, 0.975)))
  }
  ci_raw <- ci_z <- c(NA_real_, NA_real_)
  if (length(a$boot$cutoff) > 0L) {
    ci_raw <- ci(boot_ba(a$boot$cutoff))
    ci_z <- ci(boot_ba(
      b$boot$mean + b$boot$sd * (a$boot$cutoff - a$boot$mean) / a$boot$sd
    ))
  }

  cv_ba <- mean(b$boot$cv)
  drop_cv <- c(raw = cv_ba - raw[["ba"]], z = cv_ba - z[["ba"]])
  informative <- a$roc$auc >= auc_min && b$roc$auc >= auc_min
  big <- drop_cv >= drop_threshold
  sure <- big & c(ci_raw[2], ci_z[2]) < cv_ba
  flag <- if (informative) unname(sure) else c(FALSE, FALSE)

  cov <- .classify_coverage(
    c(a$coverage_pct, b$coverage_pct),
    ok_threshold = coverage_threshold, invalid_threshold = invalid_coverage
  )
  norm <- unname(norms[c(train, test)])
  derived <- c(a$derived, b$derived)

  data.frame(
    signature = sig,
    train_cohort = train,
    test_cohort = test,
    method = method,
    score_scale = score_scale,
    n_train = length(a$y),
    n_test = length(b$y),
    train_responder_fraction = mean(a$y),
    test_responder_fraction = mean(b$y),
    train_auc = a$roc$auc,
    test_auc = b$roc$auc,
    test_auc_ci_low = b$roc$auc_ci_low,
    test_auc_ci_high = b$roc$auc_ci_high,
    # Cutoffs refer to oriented scores (higher = predicted responder)
    train_threshold = a$cutoff,
    train_threshold_z = cutoff_z,
    test_oracle_threshold = b$cutoff,
    threshold_shift_sd = (a$cutoff - b$cutoff) / b$sd,
    sens_raw = raw[["sens"]], spec_raw = raw[["spec"]],
    ba_raw = raw[["ba"]], ba_raw_ci_low = ci_raw[1], ba_raw_ci_high = ci_raw[2],
    youden_raw = raw[["youden"]],
    sens_z = z[["sens"]], spec_z = z[["spec"]],
    ba_z = z[["ba"]], ba_z_ci_low = ci_z[1], ba_z_ci_high = ci_z[2],
    youden_z = z[["youden"]],
    oracle_sens = b$oracle[["sens"]], oracle_spec = b$oracle[["spec"]],
    oracle_ba = b$oracle[["ba"]], oracle_youden = b$oracle[["youden"]],
    oracle_cv_ba = cv_ba, oracle_cv_ba_sd = stats::sd(b$boot$cv),
    transfer_drop_raw = b$oracle[["ba"]] - raw[["ba"]],
    transfer_drop_z = b$oracle[["ba"]] - z[["ba"]],
    transfer_drop_cv_raw = drop_cv[["raw"]],
    transfer_drop_cv_z = drop_cv[["z"]],
    collapsed_raw = min(raw[c("sens", "spec")]) <= collapse_threshold,
    collapsed_z = min(z[c("sens", "spec")]) <= collapse_threshold,
    threshold_shift_flag = flag[1],
    threshold_shift_flag_z = flag[2],
    transfer_status = .transfer_status(informative, unname(big), unname(sure)),
    normalization_train = norm[1],
    normalization_test = norm[2],
    normalization_match = if ("unknown" %in% norm) NA else norm[1] == norm[2],
    coverage_train_pct = a$coverage_pct,
    coverage_test_pct = b$coverage_pct,
    low_coverage = any(cov$low_coverage),
    n_genes_shared = length(intersect(a$found, b$found)),
    gene_set_match = setequal(a$found, b$found),
    small_cohort = a$roc$small_cohort || b$roc$small_cohort,
    independent = if (any(derived %in% TRUE)) FALSE else if (anyNA(derived)) NA else TRUE,
    stringsAsFactors = FALSE
  )
}

#' Pattern of a pair; `big` and `sure` hold the raw and standardized results
#'
#' @noRd
.transfer_status <- function(informative, big, sure) {
  if (anyNA(big) || anyNA(sure[big])) {
    return(if (informative) "inconclusive" else "not_informative")
  }
  if (!informative) {
    "not_informative"
  } else if (!any(big)) {
    "no_shift_detected"
  } else if (!all(sure[big])) {
    "inconclusive"
  } else if (all(big)) {
    "distribution_shift"
  } else if (big[1]) {
    "scale_shift"
  } else {
    "standardization_harms"
  }
}

#' Descriptive summary per signature, overall, and leaving out each cohort
#'
#' @noRd
.transfer_summary <- function(pairs) {
  if (nrow(pairs) == 0L) {
    return(data.frame())
  }
  one <- function(d, scope, signature, excluded = NA_character_) {
    use <- d[!d$low_coverage & !(d$independent %in% FALSE), , drop = FALSE]
    inf <- use[use$transfer_status != "not_informative", , drop = FALSE]
    med <- function(x) if (length(x) == 0L) NA_real_ else stats::median(x, na.rm = TRUE)
    data.frame(
      scope = scope, signature = signature, excluded_cohort = excluded,
      n_pairs = nrow(d),
      n_low_coverage = sum(d$low_coverage),
      n_non_independent = sum(d$independent %in% FALSE),
      n_informative = nrow(inf),
      median_test_auc = med(inf$test_auc),
      median_ba_raw = med(inf$ba_raw),
      median_ba_z = med(inf$ba_z),
      median_oracle_cv_ba = med(inf$oracle_cv_ba),
      median_transfer_drop_cv_raw = med(inf$transfer_drop_cv_raw),
      median_transfer_drop_cv_z = med(inf$transfer_drop_cv_z),
      n_collapsed_raw = sum(inf$collapsed_raw),
      n_collapsed_z = sum(inf$collapsed_z),
      n_flagged = sum(inf$threshold_shift_flag %in% TRUE),
      n_flagged_z = sum(inf$threshold_shift_flag_z %in% TRUE),
      stringsAsFactors = FALSE
    )
  }
  out <- lapply(unique(pairs$signature), function(sn) {
    one(pairs[pairs$signature == sn, ], "signature", sn)
  })
  main <- pairs[.control_role(pairs$signature) == "none", , drop = FALSE]
  if (nrow(main) > 0L) {
    out <- c(out, list(one(main, "overall", "(all non-control)")))
    cohorts <- unique(c(main$train_cohort, main$test_cohort))
    if (length(cohorts) > 2L) {
      out <- c(out, lapply(cohorts, function(co) {
        one(
          main[main$train_cohort != co & main$test_cohort != co, ],
          "leave_one_cohort_out", "(all non-control)", co
        )
      }))
    }
  }
  do.call(rbind, out)
}

#' Cutoff transfer for a report run
#'
#' Always uses `method = "mean"`: cohort-relative scores would hide the scale
#' differences this analysis is meant to show.
#'
#' @return `cross_cohort_transfer()` result, or `NULL` when inputs are missing.
#' @noRd
.threshold_transfer_for_report <- function(params_list) {
  if (length(params_list$datasets) < 2L || length(params_list$signatures) < 1L) {
    return(NULL)
  }
  or <- function(x, default) if (is.null(x)) default else x
  tryCatch(
    withCallingHandlers(
      cross_cohort_transfer(
        datasets = params_list$datasets,
        signatures = params_list$signatures,
        method = "mean",
        direction = or(params_list$direction, "<"),
        sd_handling = or(params_list$sd_handling, "exclude"),
        coverage_threshold = or(params_list$coverage_threshold, 0.70),
        seed = {
          s <- suppressWarnings(as.integer(or(params_list$seed, 42L))[1])
          if (is.na(s)) 42L else s
        }
      ),
      # The report states normalization differences itself
      warning = function(w) {
        if (startsWith(conditionMessage(w), "Datasets have heterogeneous normalizations")) {
          invokeRestart("muffleWarning")
        }
      }
    ),
    error = function(e) {
      warning("Threshold-transfer analysis failed: ", conditionMessage(e), call. = FALSE)
      NULL
    }
  )
}

#' Plot cross-cohort cutoff transfer
#'
#' `type = "scatter"` plots test AUC against transferred balanced accuracy for
#' all pairs. The dashed curve is the best balanced accuracy possible at a given
#' AUC when scores are normal with equal variance in both classes; it is a guide,
#' not a bound for real data. `type = "heatmap"` shows balanced accuracy for each
#' train and test cohort of one signature.
#'
#' @param x [cross_cohort_transfer()] result or its `pairs` table.
#' @param type `"scatter"` or `"heatmap"`.
#' @param signature Signature(s) to show. Defaults to all non-control signatures
#'   for the scatter plot and to the first signature for the heatmap.
#'
#' @return A `ggplot` object.
#' @export
plot_threshold_transfer <- function(x, type = c("scatter", "heatmap"), signature = NULL) {
  type <- match.arg(type)
  pairs <- if (is.data.frame(x)) x else if (is.list(x)) x$pairs else NULL
  if (!is.data.frame(pairs) || nrow(pairs) == 0L) {
    stop("No cohort pairs available to plot.", call. = FALSE)
  }
  if (is.null(signature)) {
    main <- unique(pairs$signature[.control_role(pairs$signature) == "none"])
    if (length(main) == 0L) main <- unique(pairs$signature)
    signature <- if (type == "heatmap") main[1] else main
  }
  if (type == "heatmap" && length(signature) != 1L) {
    stop("The heatmap shows one signature at a time.", call. = FALSE)
  }
  pairs <- pairs[pairs$signature %in% signature, , drop = FALSE]
  if (nrow(pairs) == 0L) {
    stop("Signature not found in the transfer results.", call. = FALSE)
  }
  labs <- c("Raw cutoff", "Within-cohort standardized")
  long <- rbind(
    data.frame(pairs, ba = pairs$ba_raw, collapsed = pairs$collapsed_raw, panel = labs[1]),
    data.frame(pairs, ba = pairs$ba_z, collapsed = pairs$collapsed_z, panel = labs[2])
  )
  long$panel <- factor(long$panel, levels = labs)
  pal <- sigbenchr_palette()

  if (type == "scatter") {
    guide <- data.frame(auc = seq(0.5, 0.99, by = 0.01))
    guide$ba <- stats::pnorm(stats::qnorm(guide$auc) / sqrt(2))
    long$state <- ifelse(long$collapsed, "Collapsed", "Not collapsed")
    return(
      ggplot2::ggplot(long, ggplot2::aes(x = .data$test_auc, y = .data$ba)) +
        ggplot2::geom_hline(yintercept = 0.5, colour = pal[["chance"]], linewidth = 0.3) +
        ggplot2::geom_line(
          data = guide, ggplot2::aes(x = .data$auc, y = .data$ba),
          linetype = "dashed", colour = pal[["accent"]]
        ) +
        ggplot2::geom_point(
          ggplot2::aes(colour = .data$state, shape = .data$state), size = 2, alpha = 0.75
        ) +
        ggplot2::facet_wrap(ggplot2::vars(.data$panel)) +
        ggplot2::scale_colour_manual(values = c(
          "Collapsed" = pal[["noise"]], "Not collapsed" = pal[["driver"]]
        )) +
        ggplot2::scale_shape_manual(values = c("Collapsed" = 4, "Not collapsed" = 16)) +
        ggplot2::labs(
          title = "Cutoff transfer between cohorts",
          x = "Test AUC (ranking)", y = "Balanced accuracy at training cutoff",
          colour = NULL, shape = NULL,
          caption = paste0(
            "Each point is one signature and train/test pair; pairs share cohorts. ",
            "Collapsed: very low sensitivity or specificity.\n",
            "Dashed: best value at that AUC for normal scores with equal variance."
          )
        ) +
        theme_sigbenchr() +
        ggplot2::theme(legend.position = "bottom")
    )
  }

  long$label <- paste0(sprintf("%.2f", long$ba), ifelse(long$collapsed, "*", ""))
  long$lab_col <- ifelse(long$ba < 0.70, "#0F172A", "#FFFFFF")
  ggplot2::ggplot(
    long, ggplot2::aes(x = .data$test_cohort, y = .data$train_cohort, fill = .data$ba)
  ) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label, colour = .data$lab_col), size = 3) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_gradientn(
      colours = unname(pal[c("low", "mid", "high")]), limits = c(0, 1),
      na.value = pal[["na"]], name = "Balanced\naccuracy"
    ) +
    ggplot2::facet_wrap(ggplot2::vars(.data$panel)) +
    ggplot2::labs(
      title = paste0("Cutoff transfer: ", signature),
      x = "Test cohort", y = "Training cohort",
      caption = "* Collapsed: very low sensitivity or specificity. 0.50 is chance."
    ) +
    theme_sigbenchr() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
    )
}
