# Optional cache for results that depend on a cohort only (never on a signature).
#
# It is off by default: plain R calls always compute. The Shiny app turns it on
# for its own calls with an environment that belongs to one session.

.session_cache_state <- new.env(parent = emptyenv())
.session_cache_state$active <- NULL

# Upper limit for one session; the least recently used entries go first
.session_cache_max_bytes <- 1e9

#' Reuse cohort-only results within one session
#'
#' Used by the Shiny app. Inside `with_session_cache()`, results that depend on
#' a cohort only (prepared expression matrix, ESTIMATE purity, expression
#' fingerprint) are computed once and reused. Values are identical to uncached
#' calls. Keys are digests of the data content, so changed data are computed
#' again. Outside `with_session_cache()` nothing is cached.
#'
#' @return `new_session_cache()`: an empty cache (environment).
#'   `with_session_cache()`: the value of `expr`.
#' @examples
#' data(datasets_demo, package = "SigBenchR")
#' cache <- new_session_cache()
#' purity <- with_session_cache(cache, estimate_tumor_purity(datasets_demo$demo_A$expr))
#' @keywords internal
#' @export
new_session_cache <- function() {
  cache <- new.env(parent = emptyenv())
  cache$entries <- list()
  cache$hits <- list()
  cache$misses <- list()
  cache
}

#' @param cache Environment from `new_session_cache()`.
#' @param expr Expression to evaluate.
#' @rdname new_session_cache
#' @export
with_session_cache <- function(cache, expr) {
  old <- .session_cache_state$active
  on.exit(.session_cache_state$active <- old, add = TRUE)
  .session_cache_state$active <- cache
  force(expr)
}

#' Reuse a cohort-level result when a cache is active
#'
#' The key is a digest of the content of `key`, so a cohort that was replaced
#' under the same name is computed again. Warnings and messages are stored and
#' signalled again on reuse. Errors are never stored.
#'
#' @param kind Name of the computation.
#' @param key List of everything the result depends on.
#' @param expr Computation, evaluated only when needed.
#' @noRd
.cohort_cached <- function(kind, key, expr) {
  cache <- .session_cache_state$active
  if (is.null(cache)) {
    return(expr)
  }
  id <- paste(kind, digest::digest(key, algo = "xxhash64"))
  hit <- cache$entries[[id]]
  if (!is.null(hit)) {
    cache$hits[[kind]] <- sum(cache$hits[[kind]], 1L)
    cache$entries <- c(cache$entries[names(cache$entries) != id], cache$entries[id])
    for (cond in hit$conditions) {
      if (inherits(cond, "warning")) warning(cond) else message(cond)
    }
    return(hit$value)
  }
  cache$misses[[kind]] <- sum(cache$misses[[kind]], 1L)
  conditions <- list()
  keep <- function(cond) conditions[[length(conditions) + 1L]] <<- cond
  value <- withCallingHandlers(expr, warning = keep, message = keep)
  size <- as.numeric(utils::object.size(value))
  cache$entries[[id]] <- list(value = value, conditions = conditions, size = size)
  sizes <- vapply(cache$entries, function(e) e$size, numeric(1))
  drop <- rev(cumsum(rev(sizes))) > .session_cache_max_bytes
  cache$entries <- cache$entries[!drop]
  value
}
