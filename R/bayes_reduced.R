# The same partition is used in both stages. A row or column that crosses
# blocks has a single residual (completion) and a single multiplier (GRAS).
tile_plan <- function(d, size, offset) {
  step <- size-1
  axis <- function(n, b) {
    first <- if (offset) max(1, floor(min(n, b)/2)) else b
    starts <- c(1, if (first<n) seq(1+first, n, by=b))
    Map(seq.int, starts, c(starts[-1]-1, n))
  }
  rr <- axis(d[1], step[1])
  cc <- axis(d[2], step[2])
  list(r=rr, c=cc)
}

# Reduce the local row and column equations to shared margins. No cell
# selectors or dense pseudo-inverse are constructed.
tile_sums <- function(x, plan) {
  r <- numeric(nrow(x)); c <- numeric(ncol(x))
  for (i in plan$r) for (j in plan$c) {
    z <- x[i, j, drop=FALSE]
    r[i] <- r[i]+rowSums(z)
    c[j] <- c[j]+colSums(z)
  }
  list(r=r, c=c)
}

# Solve for corrections to the observed cells (zero at missing cells).
# This start and every CGLS update belong to range(A'), so in exact
# arithmetic the solution has minimum norm even with unidentified cells.
# Recompute the full residual after each sweep, including known cells.
tile_fill <- function(v, r, c, plan, zero) {
  if (!anyNA(v)) return(list(x=v, error=0))
  given <- !is.na(v)
  v[!given] <- 0
  u <- max(abs(v), abs(r)/ncol(v), abs(c)/nrow(v))
  if (!u) return(list(x=v, error=0))
  r <- (r-rowSums(v))/u; c <- (c-colSums(v))/u
  x <- p <- v*0
  old <- 1
  for (it in 0:4000) {
    t <- tile_sums(x, plan)
    g <- -given*x
    for (i in plan$r) for (j in plan$c)
      g[i, j] <- g[i, j, drop=FALSE]+outer(r[i]-t$r[i], c[j]-t$c[j], "+")
    if (zero) diag(g) <- 0
    err <- max(abs(g))/max(1, abs(x), abs(r), abs(c))
    if (err<=2e-14) break
    norm <- sum(g*g)
    p <- g+(norm/old)*p
    w <- tile_sums(p, plan)
    den <- sum(w$r^2)+sum(w$c^2)+sum(p[given]^2)
    check(is.finite(den) && den>0, "Reduced completion breakdown")
    x <- x+(norm/den)*p
    old <- norm
  }
  check(err<=2e-14, "Reduced completion did not converge")
  x <- v+x*u
  small <- abs(x)<=1e-12*max(abs(x))
  x[small] <- 0
  restore <- small & given & abs(v)<=1e-12*max(abs(x))
  x[restore] <- v[restore]
  list(x=x, error=err)
}

tile_factor <- function(p, n, b) {
  check(!any((p==0 & n==0 & b!=0) | (p==0 & n>0 & b>=0) |
       (n==0 & p>0 & b<=0)), "Reduced GRAS: incompatible signs")
  z <- rep(1, length(b))
  root <- abs(b)/2+sqrt((b/2)^2+p*n)
  a <- b>=0 & p>0
  z[a] <- root[a]/p[a]
  a <- b<0
  z[a] <- n[a]/root[a]
  check(all(is.finite(z) & z>0), "Reduced GRAS: invalid factor")
  z
}

tile_gras <- function(x, r, c, plan) {
  u <- max(abs(x), abs(r), abs(c))
  check(is.finite(u) && u>0, "Invalid reduced table")
  r <- r/u; c <- c/u
  z <- x/u
  mass <- function(z) list(p=tile_sums(pmax(z, 0), plan), n=tile_sums(pmax(-z,
    0), plan))
  for (k in 0:1000) {
    s <- mass(z)
    err <- max(abs(s$p$r-s$n$r-r), abs(s$p$c-s$n$c-c))
    if (err<=2e-14) break
    row <- tile_factor(s$p$r, s$n$r, r)
    for (i in plan$r) for (j in plan$c) {
      v <- z[i, j, drop=FALSE]
      z[i, j] <- pmax(v, 0)*row[i]+pmin(v, 0)/row[i]
    }
    s <- mass(z)
    col <- tile_factor(s$p$c, s$n$c, c)
    for (i in plan$r) for (j in plan$c) {
      v <- t(z[i, j, drop=FALSE])
      z[i, j] <- t(pmax(v, 0)*col[j]+pmin(v, 0)/col[j])
    }
  }
  check(err<=2e-14 && all(is.finite(z*u)) && all(sign(z*u)==sign(x)),
     "Reduced GRAS did not converge or lost a sign")
  list(x=z*u, error=err)
}

tile_fit <- function(v, r, c, ar, ac, size, zero, exact) {
  check(is.numeric(size) && length(size)==2 && all(is.finite(size) &
     size==floor(size) & size>=3), "Reduced size needs two integers >= 3")
  check(is.null(ar)==is.null(ac), "Supply both older totals")
  if (zero) {
    check(all(is.na(diag(v)) | diag(v)==0), "Reduced diagonal must be zero")
    diag(v) <- 0
  }
  if (!is.null(ar)) {
    ar <- .numbers(ar, nrow(v), "a_row")
    ac <- .numbers(ac, ncol(v), "a_col")
    if (!anyNA(v)) check(max(abs(rowSums(v)-ar), abs(colSums(v)-ac))<=
      1e-6*max(1, abs(ar), abs(ac)), "Older totals differ from the table")
  } else {ar <- r; ac <- c}
  if (exact) check(abs(sum(r)-sum(c))<=1e-12*max(abs(r), abs(c)),
          "Reduced margins have different sums")
  check(abs(sum(ar)-sum(ac))<=1e-12*max(abs(ar), abs(ac)),
     "Reduced margins have different sums")
  solve <- function(plan) {
    f <- tile_fill(v, ar, ac, plan, zero)
    g <- if (exact) tile_gras(f$x, r, c, plan) else list(x=f$x, error=0)
    list(x_seed=f$x, x=g$x, err=c(f$error, g$error))
  }
  plan <- tile_plan(dim(v), size, FALSE)
  a <- solve(plan)
  b <- solve(tile_plan(dim(v), size, TRUE))
  diff <- function(x, y) max(abs(x-y))/max(abs(x), abs(y), 1e-300)
  delta <- c(diff(a$x_seed, b$x_seed), diff(a$x, b$x))
  check(all(delta<=1e-9), "Reduced estimates depend on partition")
  list(x_seed=a$x_seed, x=a$x, reduction=c(rows=size[1], cols=size[2],
    row_blocks=length(plan$r), col_blocks=length(plan$c),
    completion_error=a$err[1], balance_error=a$err[2],
    seed_difference=delta[1], prediction_difference=delta[2]))
}

#' Complete and balance a table in blocks
#'
#' Both stages share global row and column equations. A second layout checks
#' the sensitivity of the result to the locations of block boundaries.
#' @param b_row,b_col Current row and column totals.
#' @param ival Numeric matrix of earlier cells, with missing entries coded
#'   \code{NA}.
#' @param reduced Two integers of at least three, giving the maximum numbers of
#'   rows and columns per block including its margin strips.
#' @param a_row,a_col Earlier row and column totals. If omitted, completion
#'   uses the current margins.
#' @param zero_diagonal Set to \code{"exact"} to impose a zero diagonal.
#' @details
#' \strong{Monte Carlo comparison of iGRAS 1.0 to 2.3.}
#' \strong{Which method to use.} Use Huber (the default) if the accuracy of the
#' subtotals is uncertain. Use GLS if their stated standard errors are
#' reliable, and bounded weights if large reporting errors are likely. Use the
#' Bayesian method for prior information or dependent reports. Use the dynamic
#' method to compare plausible changes over time or to select a further
#' measurement, given complete past tables and exact current totals.
#'
#' Mean weighted absolute percentage error (WAPE). On each draw, divide the sum
#' of the absolute cell errors by the sum of the absolute true cell values and
#' multiply by 100. Cases: (1) small errors as stated; (2) large errors as
#' stated; (3) threefold error scale for totals; (4) one total raised by 50%;
#' (5) threefold error scale for subtotals; (6) 30% of subtotals shifted by
#' 50%; (7) exact totals.
#'
#' |iGRAS|(1)|(2)|(3)|(4)|(5)|(6)|(7)|
#' |:--|--:|--:|--:|--:|--:|--:|--:|
#' |1.0|32.59|34.80|39.99|36.59|33.70|33.69|32.48|
#' |2.0 Huber|8.63|9.96|11.18|10.96|10.00|10.50|8.45|
#' |2.0 GLS|8.60|9.95|11.10|10.94|10.28|12.86|8.41|
#' |2.1 Huber|8.63|9.96|11.18|10.96|10.00|10.50|8.45|
#' |2.1 bounded|8.64|9.97|11.20|10.97|9.93|9.93|8.46|
#' |2.2 Bayes|9.75|12.51|11.97|12.72|11.73|13.53|8.54|
#' |2.3 dynamic|9.41|11.06|12.62|12.10|10.55|10.30|9.24|
#'
#' The same 10,240 simulated tables were used for all versions. The table for
#' 1.0 is obtained in one call (CLSP-PI + pure GRAS). Version 2.3 retains the
#' Huber (default), GLS and bounded options of igras. They differ in the
#' treatment of outlying subtotals. Bayes uses the stated standard errors and
#' one historical regime. The dynamic method takes the completed older table
#' and the working totals from steps 1 to 3 of iGRAS, then uses the reported
#' subtotals once. Mean WAPE is calculated on the draws solved by all the
#' methods in each case. The numbers of common draws in cases 1 to 7 are
#' 10,239, 10,239, 10,239, 10,230, 10,239, 10,234, 10,239. GLS gave the lowest
#' mean WAPE in cases 1 to 4 and 7. The bounded method gave the lowest mean in
#' cases 5 and 6, where the errors in the subtotals were larger than stated.
#' The nominal 95% intervals of the dynamic method covered 11.4% to 13.7% of
#' the nonzero true values. They describe uncertainty among the candidate
#' tables with the working totals held fixed. Of 112,640 Bayesian fits in
#' version 2.2, 26 stopped. A separate check of these 26 inputs in version 2.3
#' gave 20 estimates. In six cases the bounds left too little probability for
#' the approximation. The figures retain the original results. The study did
#' not compare block sizes. Each error refers to the whole table and includes
#' the effect of completing the older table.
#' @return A list containing the completed table \code{x_seed}, balanced
#'   prediction \code{x} and calculation diagnostics \code{reduction}.
#' @seealso \code{\link{igras_bayes}}
#' @examples
#' s <- c(100,100)
#' igras_reduced(s, s, matrix(c(NA,40,40,60), 2), c(3,3))$x
#' @export
igras_reduced <- function(b_row, b_col, ival, reduced, a_row=NULL, a_col=NULL,
                          zero_diagonal=FALSE) {
  check(is.matrix(ival) && is.numeric(ival) && length(ival)>0 &&
     !any(is.infinite(ival)) && !any(is.nan(ival)), "Invalid table")
  check(identical(zero_diagonal, FALSE)||identical(zero_diagonal, "exact"),
     "Invalid zero_diagonal")
  r <- .numbers(b_row, nrow(ival), "b_row")
  c <- .numbers(b_col, ncol(ival), "b_col")
  tile_fit(ival, r, c, a_row, a_col, reduced, identical(zero_diagonal, "exact"),
    TRUE)
}
