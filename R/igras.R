#' Impute missing cells with TMPinvi and balance the table by generalized
#' RAS (iGRAS)
#'
#' @description
#' \code{igras()} completes a signed table with known row and column totals
#' in two stages. First, \code{\link[rtmpinvi]{tmpinvi}()} is called once
#' to estimate the missing cells (and to adjust the observed ones, which it
#' treats as soft priors). Second, \code{\link{gras}()} is applied once to
#' the whole fitted table, so that the totals hold within the tolerance
#' while signs, zeros and fixed cells are kept. With \code{impute = FALSE}
#' the first stage is skipped and a complete table is balanced directly
#' (pure GRAS).
#'
#' @details
#' \strong{In plain terms.} Suppose some cells of a table are unknown and
#' others are rough guesses, while the row and column totals are known.
#' \enumerate{
#'   \item \strong{Imputation.} TMPinvi solves for a table that comes close
#'     to the totals and to the observed cells at once. Its result, the
#'     seed \code{x_seed}, has every cell filled in, but its totals are in
#'     general met only approximately.
#'   \item \strong{Balancing.} GRAS then stretches or shrinks each row and
#'     column of the seed (positive cells multiplied, negative cells
#'     divided by a common factor), sweep after sweep, until every total
#'     holds within the tolerance. The result is \code{x}.
#'   \item \strong{Completed data.} With \code{update = TRUE}, \code{data}
#'     is \code{x} with the observed cells put back; its totals then no
#'     longer hold exactly. Otherwise \code{data} equals \code{x}.
#' }
#' Three properties matter most in practice: the balanced table \code{x}
#' meets the totals; it keeps the signs and zeros of the seed and the
#' values of fixed cells; and the observed cells are priors, not
#' constraints, so they may move in both stages.
#'
#' \strong{A worked example.} In the table \code{rbind(c(2.59, -2.53,
#' 3.59), c(NA, -4.91, NA))} with row totals \code{c(8.9, -6.2)} and column
#' totals \code{c(5.4, -6, 3.3)}, two cells are unknown. TMPinvi with
#' \code{r = 1, alpha = 1} gives the seed \code{rbind(c(4, -1.21, 5),
#' c(1.1, -5, -2))}, whose first row adds up to 7.79 instead of 8.9. GRAS
#' balances it in 22 sweeps (at tolerance \code{1e-12}) to
#' \code{rbind(c(4.4, -1, 5.5), c(1, -5, -2.2))}, which meets all totals.
#'
#' \strong{One fit, one balancing.} TMPinvi is called exactly once and its
#' diagnostics and flags are kept unchanged in \code{fit}. For a reduced
#' (block) fit, GRAS is applied once to the whole table after the last
#' block sweep. A fit with replaced cells cannot be balanced and is an
#' error.
#'
#' \strong{Restrictions.} Balancing needs one equality total per row and
#' per column: grouped margins (\code{i} or \code{j} other than 1), slack
#' variables (\code{S}), \code{Z} and \code{symmetric = TRUE} are
#' rejected. Bounds apply to both stages; in GRAS, equal finite bounds fix
#' a cell and other limits are checked, never clipped. \code{zero_diagonal
#' = TRUE} adds a soft prior to the first stage only, while \code{"exact"}
#' fixes the diagonal at zero in both. The precision of the balancing is
#' set by \code{gras_tolerance}; see \strong{Precision} in
#' \code{\link{gras}}.
#'
#' Version 1.0.2 of \pkg{rigras} implements the methodology of version
#' 1.0.2 of the Python package \pkg{pyigras}; the ports return the same
#' tables up to rounding.
#'
#' \strong{Applications.} Typical applications are the updating of input-output
#' tables and social accounting matrices to new totals (pure GRAS with the
#' base-year table as the seed), the completion of partially observed supply and
#' use tables, regional tables and trade matrices, and the raking of contingency
#' tables. For a nonnegative seed GRAS is classical RAS, i.e. iterative
#' proportional fitting (Deming and Stephan, 1940).
#'
#' @inheritParams gras
#'
#' @param b_row,b_col numeric vectors.
#'   Row totals, then column totals, in table order. They are passed to
#'   both stages.
#'
#' @param ival numeric matrix or data frame, default = \code{NULL}.
#'   The prior table, with \code{NA} for unknown cells. With
#'   \code{impute = FALSE} it is the seed and must be complete.
#'
#' @param ... named arguments for \code{\link[rtmpinvi]{tmpinvi}()}, such
#'   as \code{alpha = 1} for an L2 fit, \code{r}, \code{reduced = c(3, 3)}
#'   or \code{sweep_limit}. Grouped margins, slack variables, \code{Z} and
#'   \code{symmetric = TRUE} are incompatible with balancing.
#'
#' @param i,j integer scalars, default = \code{1L}.
#'   Group sizes of the margins. Both must be 1 (one total per row and
#'   column).
#'
#' @param ibounds \code{NULL}, bounds as in \code{bounds}, or a function,
#'   default = \code{NULL}.
#'   Bounds that override \code{bounds}. A function receives the processed
#'   prior (after \code{preestimation}) and returns the bounds.
#'
#' @param preestimation,postestimation functions or \code{NULL}, default =
#'   \code{NULL}.
#'   TMPinvi hooks. The first may return a transformed prior. The second
#'   receives the seed model, or a model and its one-based index for each
#'   block of the final sweep.
#'
#' @param update logical scalar, default = \code{FALSE}.
#'   If \code{TRUE}, the observed prior cells are restored in \code{data}
#'   only. This can disturb its totals; \code{x} always holds the balanced
#'   table.
#'
#' @param zero_diagonal \code{FALSE}, \code{TRUE} or \code{"exact"},
#'   default = \code{FALSE}.
#'   \code{TRUE} adds a soft zero prior on the diagonal in the first stage;
#'   \code{"exact"} fixes the diagonal at zero in both stages.
#'
#' @param gras_tolerance,gras_iterations numeric scalar, default =
#'   \code{1e-10}, and integer scalar, default = \code{1000L}.
#'   Relative tolerance and sweep limit of \code{\link{gras}()}, separate
#'   from the options of the first stage. A small net total of large cells
#'   can be missed; see \strong{Precision} in \code{\link{gras}}.
#'
#' @param impute logical scalar, default = \code{TRUE}.
#'   If \code{FALSE}, skip TMPinvi and balance \code{ival} itself (pure
#'   GRAS). \code{ival} must then be complete, and its zeros are
#'   structural. Bounds and \code{zero_diagonal = "exact"} still apply.
#'   \code{i}, \code{j}, solver options, hooks, \code{update} and the soft
#'   \code{zero_diagonal = TRUE} belong to the first stage and are errors.
#'   \code{fit} and the fields taken from it are \code{NULL}.
#'
#' @param a_row,a_col numeric vectors or \code{NULL}, default =
#'   \code{NULL}.
#'   Row and column totals of the older table \code{ival}. They are needed
#'   if \code{ival} has unknown cells and \code{history} is given. A complete
#'   \code{ival} has its own totals.
#'
#' @param se_row,se_col numeric vectors, single numbers or \code{NULL},
#'   default = \code{NULL}.
#'   Standard errors of the new totals \code{b_row} and \code{b_col}, in the
#'   units of the table. \code{0} or \code{NULL} means exact.
#'
#' @param b_sub,se_sub numeric vectors or \code{NULL}, default =
#'   \code{NULL}.
#'   Known sums of some cells of the new table (subtotals) and their standard
#'   errors (one number for all is enough). \code{0} or \code{NULL} means
#'   exact.
#'
#' @param sub numeric or logical matrix or \code{NULL}, default =
#'   \code{NULL}.
#'   The cells of each subtotal: one row per subtotal and one column per
#'   cell, with 1 for the cells that belong to it. The cells are taken row by
#'   row, as in \code{bounds}.
#'
#' @param history list of matrices or \code{NULL}, default = \code{NULL}.
#'   Earlier complete tables with the same rows and columns, oldest first and
#'   equally spaced in time; the last one is one step before \code{ival}. The
#'   last three are used.
#'
#' @param reports \code{"huber"} (default) or \code{"gls"}.
#'   Weights of the uncertain subtotals. With \code{"huber"} a subtotal that
#'   is far from the rest of the information loses weight; with \code{"gls"}
#'   the stated standard errors are taken literally.
#'
#' @param conflict \code{"error"} (default) or \code{"rescale"}.
#'   What to do if all totals are exact but their two sums differ. With
#'   \code{"rescale"} both sums are moved to their mean.
#'
#' @param level numeric scalar in (0, 1), default = \code{0.95}.
#'   Level of the intervals \code{lower} and \code{upper}.
#'
#' @param object,x an \code{"igras"} (or \code{"summary.igras"}) object.
#'
#' @return
#' An object of class \code{"igras"}, a list with the elements
#' \describe{
#'   \item{\code{call}}{The matched call.}
#'   \item{\code{x_seed}}{The seed: the TMPinvi fit, or the supplied table
#'     when \code{impute = FALSE}.}
#'   \item{\code{x}}{The balanced table.}
#'   \item{\code{data}}{The completed data: \code{x}, or \code{x} with the
#'     observed cells restored when \code{update = TRUE}.}
#'   \item{\code{fit}}{The unmodified TMPinvi result (\code{NULL} without
#'     imputation).}
#'   \item{\code{gras}}{The \code{"gras"} result of the balancing stage
#'     (see \code{\link{gras}}).}
#'   \item{\code{full}, \code{model}, \code{replaced}, \code{sweeps},
#'     \code{converged}, \code{check}}{Copies of the fields of \code{fit}
#'     (\code{NULL} without imputation).}
#' }
#' If one of the arguments from \code{a_row} to \code{history} is used, or
#' \code{conflict = "rescale"}, the list also has
#' \describe{
#'   \item{\code{se}, \code{lower}, \code{upper}}{Standard errors and
#'     intervals of the cells; \code{NA} for a cell at a limit and without
#'     earlier tables.}
#'   \item{\code{reconcile}}{A list. \code{rows}, \code{cols} and
#'     \code{subtotals} are data frames with the given value, its stated
#'     standard error, the estimate, its change in stated standard errors,
#'     its new standard error and its interval; \code{subtotals} also has the
#'     final weight (1 = as stated). \code{g} is the common growth of the
#'     totals, \code{tau} the standard deviations of the growth of row and
#'     column totals, \code{phi} the size of the update errors, \code{a} and
#'     \code{b} the variance law \code{a|x| + b x^2} of a cell,
#'     \code{factor} the number by which the stated variances of the totals
#'     were multiplied, \code{updates} the number of earlier updates used,
#'     \code{held} the number of cells at a limit, \code{rounds} the number
#'     of rounds of the weights. \code{notes} lists every fallback.}
#' }
#' In this case \code{x_seed} is the completed older table, \code{gras} the
#' balancing to the reconciled totals and \code{x} the final table.
#' The seed and balanced tables inherit the dimension names of the
#' processed prior. \code{summary(f, i = 1)} reports block \code{i} of the
#' TMPinvi fit and the balancing; \code{print()} shows the balancing.
#' Errors of the first stage are passed on; errors and warnings of the
#' balancing are described in \code{\link{gras}}.
#'
#' @section Limitations:
#' \itemize{
#'   \item \strong{Totals, not accuracy.} Balanced totals do not establish
#'     that individual cells are right.
#'   \item \strong{Ungrouped equality totals.} One total per row and per
#'     column; no slack variables, \code{Z} or \code{symmetric}.
#'   \item \strong{Zeros stay zero.} A zero of the seed (including one
#'     produced by TMPinvi) cannot become nonzero in GRAS.
#'   \item \strong{Relative tolerance.} Small totals of large cells are met
#'     only to the precision of those cells.
#' }
#'
#' @references
#' Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular
#' Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems.
#' \emph{Mathematics}, \emph{13}(21), 3476. \doi{10.3390/math13213476}
#'
#' Temurshoev, U., Miller, R. E., & Bouwmeester, M. C. (2013). A Note on the
#' GRAS Method. \emph{Economic Systems Research}, \emph{25}(3), 361--367.
#' \doi{10.1080/09535314.2012.746645}
#'
#' @seealso \code{\link{gras}} for the balancing stage alone,
#'   \code{\link[rtmpinvi]{tmpinvi}} for the imputation stage.
#'
#' @examples
#' # A 2 x 3 table: two cells unknown (NA), the others observed
#' v     <- rbind(c(2.59, -2.53, 3.59), c(NA, -4.91, NA))
#' b_row <- c(8.9, -6.2)                    # row totals
#' b_col <- c(5.4, -6, 3.3)                 # column totals
#'
#' f <- igras(b_row, b_col, v, r = 1, alpha = 1, update = TRUE,
#'            gras_tolerance = 1e-12)
#' round(f$x_seed, 4)                       # seed from TMPinvi
#' round(f$x, 4)                            # balanced table
#' round(f$data, 4)                         # observed cells restored
#' rowSums(f$x)
#' colSums(f$x)
#' f                                        # balancing diagnostics
#'
#' # Pure GRAS of a complete table
#' seed <- rbind(c(4, -1, 3), c(1, -5, -2))
#' igras(c(13.75, -8.5), c(8.5, -5.25, 2), seed, impute = FALSE)$x
#' @export
igras <- function(b_row, b_col, ival=NULL, ..., i=1L, j=1L,
                  ibounds=NULL, bounds=NULL,
                  preestimation=NULL, postestimation=NULL, update=FALSE,
                  zero_diagonal=FALSE, gras_tolerance=1e-10,
                  gras_iterations=1000L, impute=TRUE,
                  a_row=NULL, a_col=NULL, se_row=NULL, se_col=NULL,
                  b_sub=NULL, se_sub=NULL, sub=NULL, history=NULL,
                  reports=c("huber", "gls"), conflict=c("error", "rescale"),
                  level=0.95) {
  reports <- match.arg(reports)
  conflict <- match.arg(conflict)
  # Without a new argument the code of version 1.0 runs unchanged.
  extended <- conflict == "rescale" ||
    !all(vapply(list(a_row, a_col, se_row, se_col, b_sub, se_sub, sub,
                     history), is.null, logical(1L)))
  if (!extended) .controls(b_row, b_col, gras_tolerance, gras_iterations)
  opts <- list(...)
  if (length(opts) && (is.null(names(opts)) || any(names(opts) == "")))
    stop("all additional arguments must be named")
  # TMPinvi forwards ... with do.call(). A partial name like sym or bou
  # could otherwise introduce a restriction only the first stage sees.
  if (length(opts) && any(vapply(names(opts), function(n)
      n != "symmetric" &&
        (startsWith("symmetric", n) || startsWith("bounds", n)),
      logical(1L))))
    stop("spell out symmetric and bounds in full")
  if (!is.numeric(i) || !is.numeric(j) || !isTRUE(i == 1) || !isTRUE(j == 1))
    stop("grouped margins are unsupported")
  if (!is.null(opts[["Z"]]) || any(opts[["S"]] != 0) ||
      isTRUE(as.logical(opts[["symmetric"]])))
    stop("use equality margins without Z or symmetric")
  fields <- c("full", "model", "replaced", "sweeps", "converged", "check")
  if (!isTRUE(impute) && !isFALSE(impute))
    stop("impute must be TRUE or FALSE")
  if (extended) {
    fit <- function(r, c, hook)
      rtmpinvi::tmpinvi(b_row=r, b_col=c, ival=ival, ..., ibounds=hook,
                        preestimation=preestimation,
                        postestimation=postestimation, update=update,
                        zero_diagonal=zero_diagonal)
    limits <- function(v) if (is.null(ibounds)) bounds else
                          if (is.function(ibounds)) ibounds(v) else ibounds
    solver <- length(opts) || !missing(i) || !missing(j) ||
      !is.null(preestimation) || !is.null(postestimation)
    return(.reconcile(match.call(), b_row, b_col, ival, fit, limits, solver,
                      !is.null(preestimation), impute, update, zero_diagonal,
                      gras_tolerance, gras_iterations, a_row, a_col, se_row,
                      se_col, b_sub, se_sub, sub, history, reports, conflict,
                      level))
  }
  if (!impute) {
    if (length(opts) || !missing(i) || !missing(j) ||
        !is.null(preestimation) || !is.null(postestimation) ||
        !isFALSE(update) ||
        !(isFALSE(zero_diagonal) || identical(zero_diagonal, "exact")))
      stop(paste("impute=FALSE accepts no solver options, hooks, update",
                 "or soft zero_diagonal"))
    seed <- if (is.data.frame(ival)) as.matrix(ival) else ival
    if (!is.matrix(seed) || !is.numeric(seed) || !all(is.finite(seed)))
      stop("with impute=FALSE, ival must be complete, real and finite")
    storage.mode(seed) <- "double"
    limits <- if (is.null(ibounds)) bounds else
              if (is.function(ibounds)) ibounds(seed) else ibounds
    g <- gras(seed, b_row, b_col, gras_tolerance, gras_iterations, limits,
              zero_diagonal)
    return(structure(c(list(call=match.call(), x_seed=seed, x=g$x, data=g$x,
                            fit=NULL, gras=g),
                       structure(vector("list", length(fields)), names=fields)),
                     class="igras"))
  }
  # TMPinvi invokes this hook once, after normalizing and processing ival.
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

#' @rdname igras
#' @export
print.igras <- function(x, ...) {
  if (!is.null(x$reconcile)) {
    .print_reconcile(x$reconcile)
    print(x$x, ...)
    return(invisible(x))
  }
  if (is.null(x$fit)) cat("iGRAS: supplied table (no imputation)\n")
  else cat("iGRAS: TMPinvi", if (x$full) "full" else "reduced", "seed\n")
  print(x$gras, ...)
  invisible(x)
}

#' @rdname igras
#' @export
summary.igras <- function(object, i=NULL, ...) {
  s <- list(seed=if (!is.null(object$fit)) summary(object$fit, i=i, ...),
            gras=object$gras)
  if (!is.null(object$reconcile)) s$reconcile <- object$reconcile
  structure(s, class="summary.igras")
}

#' @rdname igras
#' @export
print.summary.igras <- function(x, ...) {
  if (!is.null(x$reconcile)) {
    .print_reconcile(x$reconcile)
    for (part in c("rows", "cols", "subtotals"))
      if (nrow(x$reconcile[[part]])) {
        cat("\n", part, "\n", sep="")
        print(x$reconcile[[part]], ...)
      }
    return(invisible(x))
  }
  if (is.null(x$seed)) cat("Supplied table (no imputation)\n")
  else {
    cat("TMPinvi (before balancing)\n")
    print(x$seed, ...)
  }
  print(x$gras, ...)
  invisible(x)
}
