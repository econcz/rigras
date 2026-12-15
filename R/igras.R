#' Imputation-Initialized Generalized RAS
#'
#' Call [rtmpinvi::tmpinvi()] once and apply [gras()] once to its whole
#' fitted matrix, after the last block sweep for a reduced fit. Observed
#' values are soft priors. Balanced margins do not establish cell accuracy.
#'
#' @inheritParams gras
#' @param ival Numeric matrix or data frame with `NA` for unknown cells.
#' @param i,j Group sizes. Both must be 1 (one control per margin).
#' @param ... Named arguments for `tmpinvi`, including `alpha=1` for L2,
#'   `r`, `reduced=c(3,3)` and `sweep_limit`. Grouped margins, slack
#'   variables, `Z` and `symmetric=TRUE` are incompatible with balancing.
#' @param ibounds Static or function-valued bounds overriding `bounds`,
#'   evaluated on the processed prior after `preestimation`.
#' @param preestimation,postestimation TMPinvi hooks: the first may return a
#'   transformed prior. The second receives the seed model, or a model and
#'   one-based index per block of the final sweep.
#' @param update If true, retain observed prior entries in `data` only.
#'   This can disturb its margins. `x` always contains the balanced fit.
#' @param zero_diagonal `TRUE` adds a soft prior; `"exact"` fixes the
#'   diagonal at zero in both stages.
#' @param gras_tolerance,gras_iterations Relative margin tolerance and sweep
#'   limit for [gras()], separate from first-stage solver options. A small net
#'   total of large cells can be missed; see the precision notes of [gras()].
#' @param impute If `FALSE`, skip `tmpinvi` and balance `ival` itself (pure
#'   GRAS). `ival` must then be complete, and its zeros are structural.
#'   Bounds and `zero_diagonal="exact"` still apply. `i`, `j`, solver options, hooks,
#'   `update` and the soft `zero_diagonal=TRUE` belong to the first stage and
#'   are errors. `fit` and the fields taken from it are `NULL`.
#' @return An `igras` object with `x_seed`, `x`, completed `data`, original
#'   `fit`, its `full`, `model`, `replaced`, `sweeps`, `converged`, `check`
#'   fields, and a separate `gras` result. The seed and balanced matrices
#'   inherit the processed prior's dimension names. Replaced cells are an error.
#'   `summary(fit, i=1)` reports the first block and whole-table balance.
#' @examples
#' v <- rbind(c(2.59, -2.53, 3.59), c(NA, -4.91, NA))
#' f <- igras(c(8.9, -6.2), c(5.4, -6, 3.3), v, r=1, alpha=1,
#'            update=TRUE, gras_tolerance=1e-12)
#' f$x_seed
#' f$x
#' f$data
#' # Pure GRAS of a complete table
#' igras(c(13.75, -8.5), c(8.5, -5.25, 2), rbind(c(4, -1, 3), c(1, -5, -2)),
#'       impute=FALSE)$x
#' @export
igras <- function(b_row, b_col, ival=NULL, ..., i=1L, j=1L,
                  ibounds=NULL, bounds=NULL,
                  preestimation=NULL, postestimation=NULL, update=FALSE,
                  zero_diagonal=FALSE, gras_tolerance=1e-10,
                  gras_iterations=1000L, impute=TRUE) {
  .controls(b_row, b_col, gras_tolerance, gras_iterations)
  opts <- list(...)
  if (length(opts) && (is.null(names(opts)) || any(names(opts) == "")))
    stop("all additional arguments must be named")
  # TMPinvi forwards ... with do.call(). A partial name like sym or bou
  # could otherwise introduce a restriction only the first stage sees.
  if (length(opts) && any(vapply(names(opts), function(n)
      n != "symmetric" && (startsWith("symmetric", n) || startsWith("bounds", n)),
      logical(1L))))
    stop("spell out symmetric and bounds in full")
  if (!is.numeric(i) || !is.numeric(j) || !isTRUE(i == 1) || !isTRUE(j == 1))
    stop("grouped margins are unsupported")
  if (!is.null(opts[["Z"]]) || any(opts[["S"]] != 0) ||
      isTRUE(as.logical(opts[["symmetric"]])))
    stop("use equality margins without Z or symmetric")
  fields <- c("full", "model", "replaced", "sweeps", "converged", "check")
  if (!isTRUE(impute) && !isFALSE(impute)) stop("impute must be TRUE or FALSE")
  if (!impute) {
    if (length(opts) || !missing(i) || !missing(j) || !is.null(preestimation) || !is.null(postestimation) ||
        !isFALSE(update) || !(isFALSE(zero_diagonal) || identical(zero_diagonal, "exact")))
      stop("impute=FALSE accepts no solver options, hooks, update or soft zero_diagonal")
    seed <- if (is.data.frame(ival)) as.matrix(ival) else ival
    if (!is.matrix(seed) || !is.numeric(seed) || !all(is.finite(seed)))
      stop("with impute=FALSE, ival must be complete, real and finite")
    storage.mode(seed) <- "double"
    limits <- if (is.null(ibounds)) bounds else
              if (is.function(ibounds)) ibounds(seed) else ibounds
    g <- gras(seed, b_row, b_col, gras_tolerance, gras_iterations, limits, zero_diagonal)
    return(structure(c(list(call=match.call(), x_seed=seed, x=g$x, data=g$x,
                            fit=NULL, gras=g),
                       structure(vector("list", length(fields)), names=fields)),
                     class="igras"))
  }
  # TMPinvi invokes this hook once, after normalising and processing ival.
  prior <- limits <- NULL
  resolve <- function(v) {
    prior <<- v
    limits <<- if (is.null(ibounds)) bounds else
               if (is.function(ibounds)) ibounds(v) else ibounds
    limits
  }
  fit <- rtmpinvi::tmpinvi(b_row=b_row, b_col=b_col, ival=ival, ...,
                           ibounds=resolve, preestimation=preestimation,
                           postestimation=postestimation, update=update,
                           zero_diagonal=zero_diagonal)
  if (any(fit$replaced)) stop("cannot balance a fit with replaced cells")
  seed <- fit$x
  if (!is.null(dimnames(prior))) dimnames(seed) <- dimnames(prior)
  g <- gras(seed, b_row, b_col, gras_tolerance, gras_iterations, limits,
            if (identical(zero_diagonal, "exact")) "exact" else FALSE)
  data <- g$x
  if (isTRUE(as.logical(update)) && !is.null(prior)) {
    data <- prior
    data[is.na(prior)] <- g$x[is.na(prior)]
  }
  structure(c(list(call=match.call(), x_seed=seed, x=g$x, data=data,
                   fit=fit, gras=g), fit[fields]), class="igras")
}

#' @export
print.igras <- function(x, ...) {
  if (is.null(x$fit)) cat("iGRAS: supplied table (no imputation)\n")
  else cat("iGRAS: TMPinvi", if (x$full) "full" else "reduced", "seed\n")
  print(x$gras, ...)
  invisible(x)
}

#' @export
summary.igras <- function(object, i=NULL, ...) {
  structure(list(seed=if (!is.null(object$fit)) summary(object$fit, i=i, ...), gras=object$gras),
            class="summary.igras")
}

#' @export
print.summary.igras <- function(x, ...) {
  if (is.null(x$seed)) cat("Supplied table (no imputation)\n")
  else {
    cat("TMPinvi (before balancing)\n")
    print(x$seed, ...)
  }
  print(x$gras, ...)
  invisible(x)
}
