#' Generalized RAS for a complete signed table
#'
#' Balance rows then columns, preserving signs and zeros of free cells. Fixed
#' cells are removed from the controls and restored before every error check.
#' Checks include sweep zero. No model is fitted. Impossible signs, inconsistent
#' controls, nonfinite arithmetic, exhausted sweeps and final bound violations
#' are errors. No partial table is returned.
#'
#' A row or column is accepted when its absolute gap is at most `tolerance`
#' times its scale: the largest of 1, the absolute target and the largest
#' absolute free cell of that row or column (fixed cells do not count). The
#' tolerance is thus relative to the size of the cells, not of the total. A
#' small net total of large cells can be missed completely or have the
#' opposite sign, even when the seed is returned unchanged: with cells near
#' 1e6 and a target near 0, the gap can reach about 1e-4 at the default
#' `1e-10` and about 1 at `1e-6`. A warning is given when a nonzero target
#' is missed by at least its own size. Check `row_error` and `col_error`
#' against the precision needed in your units.
#'
#' A looser tolerance such as `1e-6` needs fewer sweeps and suits tables in
#' which such gaps are immaterial. Doubles hold 15 to 16 digits, so
#' tolerances below about `1e-14` may be unattainable. Slowly converging,
#' nearly decomposable tables may need a looser tolerance or more
#' `iterations`. The comparison uses unrounded gaps and cutoffs; the
#' reported diagnostics are rounded.
#'
#' An exactly balanced margin has multiplier one. A sole free nonzero cell
#' receives the residual target directly; two opposite cells at zero net
#' share one scaled geometric mean. Negative targets use the reciprocal
#' multiplier so opposite margins round symmetrically. For subnormal cells
#' or a stalled table, successive singletons may be resolved directly
#' only if every sign and both sets of margins match exactly.
#'
#' @param seed Complete finite numeric matrix. It is not modified.
#' @param b_row,b_col Finite row totals, then column totals, in table order.
#' @param tolerance Maximum margin gap relative to its scale (see Details),
#'   strictly between 0 and 1.
#' @param iterations Positive integer limit on complete sweeps.
#' @param bounds A lower/upper pair, a list of pairs or a two-column matrix
#'   in row-major cell order. Use `NA` for an open side. Equal finite bounds
#'   fix a cell; other limits are checked after balancing, never clipped.
#' @param zero_diagonal `FALSE` or `"exact"` to fix the diagonal at zero.
#' @return A `gras` list with `x`, `converged`, completed `iterations`,
#'   initial `seed_error` (for the supplied seed, before fixed values are
#'   installed) and final `error` (the maximum of the individually scaled
#'   gaps of both sets of margins), and the maximum final absolute gaps
#'   `row_error` and `col_error` in the units of the table.
#' @references Temurshoev, Miller and Bouwmeester (2013), A note on the
#'   GRAS method, \doi{10.1080/09535314.2012.746645}.
#' @examples
#' g <- gras(rbind(c(4,-1,3), c(1,-5,-2)), c(13.75,-8.5),
#'           c(8.5,-5.25,2), tolerance = 1e-12)
#' g$x
#' @export
gras <- function(seed, b_row, b_col, tolerance=1e-10, iterations=1000L,
                 bounds=NULL, zero_diagonal=FALSE) {
  .controls(b_row, b_col, tolerance, iterations)
  nr <- length(b_row)
  nc <- length(b_col)
  if (!is.numeric(seed) || !identical(dim(seed), c(nr, nc)) ||
      any(!is.finite(seed)))
    stop("seed must be a complete finite numeric matrix matching the margins")
  r <- as.double(b_row)
  c <- as.double(b_col)
  limits <- .limits(bounds, nr, nc, zero_diagonal)
  fixed <- limits$lo == limits$hi
  offset <- matrix(0, nr, nc)
  offset[fixed] <- limits$lo[fixed]
  u <- -.margins(offset, r)
  v <- -.margins(t(offset), c)
  # Tolerance is relative to the largest of one, the target and the
  # free cells of that margin: a zero-net row of large cells cannot be
  # resolved below their spacing. Fixed cells are constants, not scale.
  scales <- function(x) {
    z <- abs(x)
    z[fixed] <- 0
    list(r=pmax(1, abs(r), apply(z, 1, max)), c=pmax(1, abs(c), apply(z, 2, max)))
  }
  errors <- function(x) {
    dr <- abs(.margins(x, r))
    dc <- abs(.margins(t(x), c))
    if (any(!is.finite(c(dr, dc)))) stop("nonfinite margin error")
    s <- scales(x)
    rs <- s$r
    cs <- s$c
    within <- all(.within(dr, x, r, rs, tolerance)) &&
              all(.within(dc, t(x), c, cs, tolerance))
    list(within=within, dr=dr, error=max(dr / rs, dc / cs), row_error=max(dr), col_error=max(dc))
  }
  initial <- errors(seed)$error
  free <- seed
  storage.mode(free) <- "double"
  free[fixed] <- 0
  P <- pmax(free, 0)
  N <- pmax(-free, 0)
  # Count edges, not their magnitudes: sign support cannot overflow.
  nrp <- rowSums(P > 0)
  nrn <- rowSums(N > 0)
  ncp <- colSums(P > 0)
  ncn <- colSums(N > 0)
  # A row factor cancels if every edge ends in a singleton column.
  # Avoid rounding a transient subnormal to zero before that update.
  shared <- rowSums(free[, ncp + ncn > 1, drop=FALSE] != 0) > 0
  s <- scales(offset)
  .support(nrp, nrn, u, .within(u, offset, r, s$r, tolerance))
  .support(ncp, ncn, v, .within(v, t(offset), c, s$c, tolerance))
  leaves <- any(nrp + nrn == 1) || any(ncp + ncn == 1)
  tiny <- function(x) any(x != 0 & abs(x) < .Machine$double.xmin)
  subnormal <- leaves && (tiny(free) || tiny(u) || tiny(v))
  previous <- NULL
  k <- 0L
  repeat {
    x <- P - N + offset
    if (any(!is.finite(x)) || any(sign(P - N) != sign(free)))
      stop("nonfinite cell or lost free-cell sign")
    gaps <- errors(x)
    if (gaps$within) {
      if (any(x < limits$lo | x > limits$hi))
        stop("balanced table violates bounds")
      .warn_missed(x, r, c)
      gaps$within <- gaps$dr <- NULL
      return(structure(c(list(x=x, converged=TRUE, iterations=k,
                              seed_error=initial), gaps), class="gras"))
    }
    if (k >= iterations)
      stop(sprintf(paste("GRAS did not converge in %.0f sweeps at tolerance %g",
                         "(error %g); allow more sweeps or a looser tolerance"),
                   iterations, tolerance, gaps$error))
    if (leaves && (subnormal || identical(x, previous))) {
      leaves <- FALSE
      forced <- .forced_projection(free, offset, r, c)
      if (!is.null(forced)) {
        P <- pmax(forced, 0)
        N <- pmax(-forced, 0)
        k <- k + 1L
        next
      }
    }
    if (leaves) previous <- x
    row <- .project(P, N, u, shared & gaps$dr != 0, nrp + nrn)
    dc <- .margins(t(row$p - row$n + offset), c)
    col <- .project(t(row$p), t(row$n), v, dc != 0, ncp + ncn)
    P <- t(col$p)
    N <- t(col$n)
    k <- k + 1L
  }
}

# The table is accepted, but a nonzero target is missed by its own size.
.warn_missed <- function(x, r, c) {
  t <- c(r, c)
  gap <- abs(c(.margins(x, r), .margins(t(x), c)))
  missed <- which(t != 0 & gap >= abs(t))
  if (length(missed)) {
    i <- missed[1L]
    name <- if (i <= length(r)) paste("row", i) else paste("column", i - length(r))
    warning(sprintf(paste("GRAS: %s misses its target %g by %g (nonzero targets missed",
                          "by at least their own size: %d); tighten the tolerance if",
                          "such totals matter"), name, t[i], gap[i], length(missed)),
            call.=FALSE)
  }
}

# FastTwoSum expansion: retain the low part of every addition, even when
# several different scales cancel. Collapse from largest to smallest,
# accounting for a tail that breaks a half-way tie (as in math.fsum).
.fsum <- function(values, expand=FALSE) {
  parts <- numeric(length(values))
  n <- 0L
  # Near the exponent limit consume a term opposite to the current
  # leading part first. This cancels before an intermediate can overflow
  # and keeps the original units even for subnormal remainders.
  wide <- any(abs(values) > 2^900)
  if (wide) {
    values <- c(values[values > 0], values[values < 0])
    left <- 1L
    right <- length(values)
  }
  for (k in seq_along(values)) {
    if (!wide) {
      x <- values[k]
    } else if (n && parts[n] > 0) {
      x <- values[right]
      right <- right - 1L
    } else {
      x <- values[left]
      left <- left + 1L
    }
    if (x == 0) next
    j <- 0L
    for (i in seq_len(n)) {
      y <- parts[i]
      if (abs(x) < abs(y)) {
        tmp <- x
        x <- y
        y <- tmp
      }
      hi <- x + y
      if (!is.finite(hi)) stop("nonfinite GRAS sum")
      lo <- y - (hi - x)
      if (lo != 0) {
        j <- j + 1L
        parts[j] <- lo
      }
      x <- hi
    }
    n <- j
    if (x != 0) {
      n <- n + 1L
      parts[n] <- x
    }
  }
  if (expand) return(parts[seq_len(n)])
  if (!n) return(0)
  hi <- parts[n]
  while (n > 1L) {
    n <- n - 1L
    x <- hi
    hi <- x + parts[n]
    lo <- parts[n] - (hi - x)
    if (lo != 0) {
      if (n > 1L && sign(lo) == sign(parts[n-1L]) &&
          (hi + 2*lo) - hi == 2*lo) hi <- hi + 2*lo
      break
    }
  }
  hi
}

.margins <- function(x, targets=NULL) {
  # Include the target before rounding the sum, also for fixed cells.
  if (!is.null(targets)) x <- cbind(x, -targets)
  vapply(seq_len(nrow(x)), function(i) .fsum(x[i, ]), numeric(1L))
}

# Dekker's split gives the exact product as hi + lo. Scale by powers of
# two to keep the splitting operations and the low product in range.
.boundary <- function(parts, tol, scale) {
  if (scale == 1) return(c(parts, -tol))
  up <- tol * scale < 1
  a <- tol * (if (up) 2^256 else 2^128)
  b <- scale / (if (up) 2^128 else 2^256)
  t <- 134217729 * a
  ah <- t - (t - a)
  al <- a - ah
  t <- 134217729 * b
  bh <- t - (t - b)
  bl <- b - bh
  hi <- a * b
  lo <- (((ah * bh - hi) + ah * bl) + al * bh) + al * bl
  if (up) c(parts * 2^128, -hi, -lo) else c(parts, -hi * 2^128, -lo * 2^128)
}

.within <- function(gaps, rows, targets, scales, tol) {
  # Rounding preserves order except for ties. Resolve those by comparing
  # the unrounded margin expansion with the exact cutoff.
  cutoff <- tol * scales
  ok <- abs(gaps) <= cutoff
  for (i in which(abs(gaps) == cutoff)) {
    parts <- .fsum(c(as.double(rows[i, ]), -targets[i]), expand=TRUE)
    if (length(parts)) {
      parts <- sign(parts[length(parts)]) * parts
      ok[i] <- .fsum(.boundary(parts, tol, scales[i])) <= 0
    }
  }
  ok
}

.controls <- function(r, c, tol, it) {
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!scalar(tol) || tol <= 0 || tol >= 1)
    stop("tolerance must be in (0, 1)")
  if (!scalar(it) || it < 1 || it > .Machine$integer.max || it != floor(it))
    stop("iterations must be a positive integer")
  for (x in list(r, c))
    if (!is.numeric(x) || !length(x) || any(!is.finite(x)) ||
        (!is.null(dim(x)) && !(is.matrix(x) && min(dim(x)) == 1L)))
      stop("targets must be finite numeric vectors")
  totals <- matrix(c(as.double(r), -as.double(c)), nrow=1)
  if (!.within(.fsum(totals), totals, 0, max(1, abs(totals)), tol))
    stop("inconsistent grand totals")
}

.limits <- function(bounds, nr, nc, zero_diagonal) {
  side <- function(x) {
    if (is.null(x)) return(NA_real_)
    if (length(x) != 1L || !(is.numeric(x) || is.logical(x)))
      stop("invalid bound")
    as.double(x)
  }
  if (is.null(bounds)) bounds <- c(NA, NA)
  if (is.matrix(bounds) || is.data.frame(bounds)) {
    bounds <- as.matrix(bounds)
    if (!(is.numeric(bounds) || is.logical(bounds))) stop("invalid bounds")
  } else {
    if (!is.list(bounds) || (length(bounds) == 2L && all(lengths(bounds) <= 1L)))
      bounds <- list(bounds)
    bounds <- t(vapply(bounds, function(z) {
      if (length(z) != 2L) stop("expected a lower/upper pair")
      c(side(z[[1L]]), side(z[[2L]]))
    }, numeric(2L)))
  }
  if (ncol(bounds) != 2L || !nrow(bounds) %in% c(1L, nr*nc))
    stop("supply one lower/upper pair or one per cell")
  lo <- matrix(bounds[, 1L], nr, nc, byrow=TRUE)
  hi <- matrix(bounds[, 2L], nr, nc, byrow=TRUE)
  lo[is.na(lo)] <- -Inf
  hi[is.na(hi)] <- Inf
  if (any(lo > hi | lo == Inf | hi == -Inf)) stop("invalid bounds")
  if (identical(zero_diagonal, "exact")) {
    if (any(diag(lo) > 0 | diag(hi) < 0)) stop("diagonal bounds must admit zero")
    diag(lo) <- diag(hi) <- 0
  } else if (!identical(zero_diagonal, FALSE)) {
    stop("use FALSE or 'exact' for the standalone diagonal")
  }
  list(lo=lo, hi=hi)
}

.support <- function(p, n, b, within) {
  if (any(!is.finite(c(p, n, b)))) stop("nonfinite margin")
  if (any((p > 0 & n == 0 & b <= 0) | (p == 0 & n > 0 & b >= 0) |
          (p == 0 & n == 0 & !within)))
    stop("infeasible signs or empty support")
}

.mass <- function(x) {
  # sum(x) = total * unit^2. Scale the two signs independently so that
  # a large positive mass cannot erase a tiny negative one or vice versa.
  unit <- rep(1, nrow(x))
  if (any(x > 2^900)) {
    unit[rowSums(x > 2^900) > 0] <- 2^32
    x <- x / (unit * unit)
  }
  list(total=.margins(x), unit=unit)
}

# Compute a single square root. Scale extreme operands by even powers
# of two so neither the product nor an intermediate square root is lost.
.geomean <- function(p, n) {
  if (all(p >= 2^-450 & p <= 2^450 & n >= 2^-450 & n <= 2^450))
    return(sqrt(p*n))
  scale <- function(x) {
    k <- pmax(-2, pmin(2, round(log2(x)/512)))
    list(x=x * 2^(-256*k) * 2^(-256*k), k=k)
  }
  a <- scale(p)
  b <- scale(n)
  unit <- 2^(128*(a$k + b$k))
  sqrt(a$x * b$x) * unit * unit
}

.factors <- function(p, n, b) {
  if (any(!is.finite(c(p, n)))) stop("nonfinite margin")
  a <- b / p
  i <- n > 0
  g <- .geomean(p[i], n[i])
  s <- pmax(g, b[i])
  t <- b[i] / s
  q <- g / s
  h <- (sqrt(t*t + 4*(q*q)) + t) / 2
  a[i] <- ifelse(s > 2^900 | s < 2^-900, (s / p[i]) * h, (s*h) / p[i])
  a
}

.project <- function(p, n, b, active, count) {
  active <- active & count > 0
  # A singleton equals its residual target. At zero net the two opposite
  # cells share one geometric mean. Cancel the ratios before rounding.
  single <- active & count == 1
  if (any(single)) {
    p[single, ] <- (p[single, , drop=FALSE] > 0) * b[single]
    n[single, ] <- (n[single, , drop=FALSE] > 0) * -b[single]
  }
  pair <- active & count == 2 & b == 0
  if (any(pair)) {
    pp <- p[pair, , drop=FALSE]
    nn <- n[pair, , drop=FALSE]
    g <- .geomean(rowSums(pp), rowSums(nn))
    p[pair, ] <- (pp > 0) * g
    n[pair, ] <- (nn > 0) * g
  }
  i <- which(active & !single & !pair)
  # For negative targets solve the conjugate equation by exchanging
  # signs. A margin and its negative now round symmetrically.
  flip <- i[b[i] < 0]
  if (length(flip)) {
    tmp <- p[flip, , drop=FALSE]
    p[flip, ] <- n[flip, , drop=FALSE]
    n[flip, ] <- tmp
  }
  while (length(i)) {
    pp <- .mass(p[i, , drop=FALSE])
    nn <- .mass(n[i, , drop=FALSE])
    # Substitute a = z*v/u into the original equation.
    u <- pp$unit
    v <- nn$unit
    a <- .factors(pp$total, nn$total, abs(b[i]) / (u*v)) * (v/u)
    # Split an extreme multiplier into representable power-of-two steps.
    high <- a > 2^1000
    low <- a < 2^-1000
    a[high] <- 2^512
    a[low] <- 2^-512
    if (any(!is.finite(a) | a <= 0)) stop("invalid GRAS factor")
    p[i, ] <- p[i, , drop=FALSE] * a
    n[i, ] <- n[i, , drop=FALSE] / a
    i <- i[high | low]
    if (length(i) && any(rowSums((p[i, , drop=FALSE] + n[i, , drop=FALSE]) > 0) != count[i]))
      stop("GRAS lost a free-cell sign")
  }
  if (length(flip)) {
    tmp <- p[flip, , drop=FALSE]
    p[flip, ] <- n[flip, , drop=FALSE]
    n[flip, ] <- tmp
  }
  list(p=p, n=n)
}

# Eliminate terminal edges. Each has a forced value and a multiplier
# recoverable in reverse order. No cell on a cycle is adjusted.
.forced_projection <- function(free, offset, r, c) {
  left <- free != 0
  x <- offset
  repeat {
    changed <- FALSE
    for (target in list(r, c)) {
      i <- which(rowSums(left) == 1)
      if (length(i)) {
        ij <- cbind(i, max.col(left[i, , drop=FALSE], ties.method="first"))
        x[ij] <- -.margins(x[i, , drop=FALSE], target[i])
        left[ij] <- FALSE
        changed <- TRUE
      }
      x <- t(x)
      left <- t(left)
    }
    if (!changed) break
  }
  x[left] <- free[left]
  if (any(sign(x-offset) != sign(free)) ||
      any(.margins(x, r) != 0) || any(.margins(t(x), c) != 0)) return(NULL)
  x - offset
}

#' @export
print.gras <- function(x, ...) {
  cat(sprintf("GRAS: %d sweeps; scaled error %.6g -> %.6g; absolute row/column gaps %.6g, %.6g\n",
              x$iterations, x$seed_error, x$error, x$row_error, x$col_error))
  print(x$x, ...)
  invisible(x)
}
