# iGRAS 2.0: older totals, uncertain new totals, subtotals, standard errors.
#
# igras() comes here only if one of the new arguments is used. The four
# steps are separate functions: .older(), .totals(), gras(), .subtotals().
# All of them work on the whole table, one vector entry per cell (column by
# column). The weight of a cell is its size w = |y|; zero and fixed cells
# have weight 0 and drop out, and the signs of the cells cancel.

# Row and column sums of a table and what is needed of their matrix B.
.sums <- function(nr, nc) {
  i <- rep(seq_len(nr), nc)
  j <- nr + rep(seq_len(nc), each=nr)
  list(
    rows=seq_len(nr),
    # B x for every column of x: row sums, then column sums
    of=function(x) {
      a <- array(x, c(nr, nc, length(x) / (nr*nc)))
      rbind(rowSums(aperm(a, c(1L, 3L, 2L)), dims=2L), colSums(a))
    },
    # B'm for every column of m: m[i] + m[nr+j] at cell (i, j)
    back=function(m) {
      m <- as.matrix(m)
      m[i, , drop=FALSE] + m[j, , drop=FALSE]
    },
    # B diag(v) B'
    gram=function(v) {
      v <- matrix(v, nr, nc)
      rbind(cbind(diag(rowSums(v), nr), v), cbind(t(v), diag(colSums(v), nc)))
    },
    # b'Mb, where b is the column of B that belongs to the cell
    quad=function(M) M[cbind(i, i)] + M[cbind(i, j)] +
                     M[cbind(j, i)] + M[cbind(j, j)])
}

# Generalized inverse of a symmetric matrix. It is scaled to a unit
# diagonal first, so that lines of very different size are treated alike.
.pinv <- function(G, tol) {
  d <- sqrt(pmax(diag(G), 0))
  d[d == 0] <- 1
  e <- eigen((G + t(G)) / (2 * outer(d, d)), symmetric=TRUE)
  k <- e$values > tol * max(e$values, 0)
  V <- e$vectors[, k, drop=FALSE] / d
  tcrossprod(V / rep(sqrt(e$values[k]), each=nrow(V)))
}

# ---- Step 1: complete the older table and learn from earlier ones --------

# GRAS update of an earlier table. A line of one sign whose new total is
# zero becomes zero, the limit of the GRAS factor.
.update <- function(x, r, c, tol, it) {
  none <- 1e-12 * max(abs(r), abs(c))
  repeat {
    one <- function(x) rowSums(x != 0) > 0 &
                       (rowSums(x > 0) == 0 | rowSums(x < 0) == 0)
    i <- abs(r) <= none & one(x)
    j <- abs(c) <= none & one(t(x))
    if (!any(i) && !any(j)) break
    x[i, ] <- 0
    x[, j] <- 0
  }
  suppressWarnings(gras(x, r, c, tol, it))$x
}

# min sum (z - q)^2 / (2u) subject to B(sg z) = d and z >= 0, by Newton
# steps on the multipliers of the row and column totals.
.nonnegative <- function(q, u, sg, d, B) {
  on <- u > 0
  at <- function(m) {
    z <- numeric(length(q))
    z[on] <- pmax(q + u * sg * drop(B$back(m)), 0)[on]
    list(m=m, z=z, f=sum(z[on]^2 / u[on]) / 2 - sum(d*m),
         g=drop(B$of(sg*z)) - d)
  }
  size <- max(abs(d), drop(B$of(q)))
  best <- a <- at(numeric(length(d)))
  for (k in seq_len(500L)) {
    if (max(abs(a$g)) <= 1e-15 * size) break
    # A cell at zero keeps a small weight, so that a line can leave zero.
    step <- -drop(.pinv(B$gram(u * ifelse(a$z > 0, 1, 1e-6)), 1e-14) %*% a$g)
    slope <- sum(a$g * step)
    s <- 1
    repeat {
      b <- at(a$m + s*step)
      if (b$f <= a$f + 1e-4*s*slope || max(abs(b$g)) < max(abs(a$g)) / 2 ||
          s < 1e-12) break
      s <- s / 2
    }
    a <- b
    if (max(abs(a$g)) < max(abs(best$g))) best <- a
    else if (k > 5L && max(abs(best$g)) <= 1e-11 * size) break
  }
  if (max(abs(best$g)) > 1e-8 * size)
    stop(paste("the missing cells cannot meet the totals a_row and a_col",
               "with the signs of the last earlier table; supply a cell",
               "that changed its sign"))
  best$z
}

# Missing cells of the older table A with totals r and c. G is the last
# earlier table, updated to these totals: it gives the signs and sizes.
.complete <- function(A, miss, G, r, c, B) {
  big <- max(abs(r), abs(c))
  least <- 1e-9 * sum(abs(G))
  sg <- ifelse(G < 0, -1, 1)
  # A cell that is zero in the earlier table starts from a small value.
  small <- 1e-4 * pmax(abs(outer(r, c)) / max(abs(sum(r)), 1e-9*sum(abs(r))),
                       least)
  q <- ifelse(G == 0, small, abs(G))
  A[miss] <- 0
  repeat {
    d <- c(r, c) - drop(B$of(A))
    d[abs(d) <= 1e-10*big] <- 0
    # A cell that is alone in its row or column is given by the total, and
    # so is its sign.
    ij <- which(miss, arr.ind=TRUE)
    n <- drop(B$of(miss))
    k <- which(n[ij[, 1L]] == 1 | n[nrow(A) + ij[, 2L]] == 1)[1L]
    if (!is.na(k)) {
      at <- ij[k, , drop=FALSE]
      A[at] <- if (n[at[1L]] == 1) d[at[1L]] else d[nrow(A) + at[2L]]
      miss[at] <- FALSE
      next
    }
    # Cells of one sign that must add up to zero are zero.
    plus <- drop(B$of(miss & sg > 0))
    minus <- drop(B$of(miss & sg < 0))
    zero <- d == 0 & (plus == 0) != (minus == 0)
    if (!any(zero)) break
    miss <- miss & drop(B$back(as.numeric(zero))) == 0
  }
  if (any(plus + minus == 0 & abs(d) > 1e-6*big))
    stop("a_row and a_col disagree with the known cells of ival")
  u <- ifelse(miss, pmax(q, least), 0)
  if (any(miss)) A <- A + sg * .nonnegative(ifelse(miss, q, 0), u, sg, d, B)
  list(Z=A, u=u, open=miss)
}

# Size-weighted variance of the log growth of the totals.
.growth <- function(u, v) {
  k <- u > 0 & v > 0
  w <- u[k] / sum(u[k])
  l <- log(v[k] / u[k])
  sum(w * (l - sum(w*l))^2)
}

# Errors of a GRAS update g of a table that is known (x): errors and sizes
# relative to the mean size, and leverages.
.update_errors <- function(g, x, skip, B) {
  w <- abs(as.vector(g))
  m <- mean(w[w > 0])
  h <- w * B$quad(.pinv(B$gram(w), 1e-10))
  k <- w > 0 & !skip & h < 1 - 1e-12
  cbind(u=((as.vector(g) - as.vector(x)) / m)[k], r=(w / m)[k], h=h[k])
}

# Variance law of these errors: a share c grows with the square of the
# size, the rest with the size. Most likely c on a grid.
.law <- function(d) {
  best <- Inf
  for (c in (0:20) / 20) {
    v <- ((1 - c)*d[, "r"] + c*d[, "r"]^2) * (1 - d[, "h"])
    s <- mean(d[, "u"]^2 / v)
    f <- length(v)*log(s) + sum(log(v))
    if (f < best) {
      best <- f
      law <- c(s*(1 - c), s*c)
    }
  }
  law
}

# tables: earlier tables, oldest first, then the older table A itself. G is
# the update of the last earlier table to the totals of A.
.learn <- function(tables, G, miss, B, tol, it) {
  n <- length(tables)
  A <- tables[[n]]
  O <- tables[[n-1L]]
  total <- function(x, side) if (side == 1L) rowSums(x) else colSums(x)
  known <- !miss & G != 0
  notes <- character()
  phi <- sum((A - G)[known]^2) / sum(abs(G)[known])
  least <- 1e-12 * mean(abs(G)[G != 0])
  if (!is.finite(phi) || phi < least) {
    phi <- least
    notes <- "the last earlier table predicts the older table without error"
  }
  d <- .update_errors(G, A, miss, B)
  updates <- as.integer(nrow(d) > 0)
  before <- c(n - 2L, n - 3L)
  for (k in before[before > 0L]) {
    x <- tables[[k+1L]]
    g <- tryCatch(.update(tables[[k]], rowSums(x), colSums(x), tol, it),
                  error=function(e) NULL)
    if (is.null(g)) {
      notes <- c(notes, sprintf(paste("earlier table %d could not be updated",
                                      "to the next one and was left out"), k))
      next
    }
    d <- rbind(d, .update_errors(g, x, FALSE, B))
    updates <- updates + 1L
  }
  law <- NULL
  if (nrow(d)) law <- .law(d)
  if (updates && updates < 3L)
    notes <- c(notes, sprintf(paste("standard errors rest on %d earlier",
                                    "update%s instead of 3"), updates,
                              if (updates > 1L) "s" else ""))
  if (is.null(law))
    notes <- c(notes, "no earlier update can be judged: no standard errors")
  list(tau2=c(.growth(total(O, 1L), total(A, 1L)),
              .growth(total(O, 2L), total(A, 2L))),
       phi=phi, law=law, updates=updates, size=mean(abs(G)[G != 0]),
       notes=notes)
}

# ---- Step 2: reconcile the new totals ------------------------------------

# Connected parts of the table: one column per part, 1 for its rows and -1
# for its columns. Within a part both sums of totals must agree.
.parts <- function(live) {
  a <- as.numeric(seq_len(nrow(live)))
  repeat {
    b <- vapply(seq_len(ncol(live)), function(j) min(a[live[, j]], Inf), 1)
    n <- a
    for (i in seq_along(a)) n[i] <- min(b[live[i, ]], a[i])
    if (all(n == a)) break
    a <- n
  }
  a[rowSums(live) == 0] <- Inf
  id <- unique(a[is.finite(a)])
  rbind(outer(a, id, "==") * 1, outer(b, id, "==") * -1)
}

.line <- function(k, nr) if (k <= nr) paste("row", k) else
  paste("column", k - nr)

# z: older table without its fixed cells; b, s: new totals and standard
# errors, net of fixed cells. Returns the estimate of the totals as
# gain %*% b, the variances S and grow (growth of the totals).
.totals <- function(z, b, s, tau2, phi, conflict, tol, B) {
  nr <- length(B$rows)
  n <- length(b)
  side <- rep(1:2, c(nr, n - nr))
  N <- .parts(matrix(z != 0, nr))
  notes <- character()
  empty <- rowSums(abs(N)) == 0
  gone <- which(empty & abs(b) > tol*max(1, abs(b)))
  if (length(gone)) {
    if (any(s[gone] == 0))
      stop(sprintf("%s has no free cell but a nonzero exact total",
                   .line(gone[s[gone] == 0][1L], nr)))
    notes <- sprintf("%s has no free cell; its total was not used",
                     vapply(gone, .line, "", nr))
  }
  b[empty] <- s[empty] <- 0
  gaps <- function(b) max(0, abs(crossprod(N, b))) > tol*max(1, abs(b))
  sums <- c(sum(b[side == 1]), sum(b[side == 2]))
  out <- list(gain=diag(n), S=s^2, grow=matrix(0, n, n), g=NA_real_,
              factor=1)
  if (all(s == 0)) {
    if (gaps(b)) {
      if (conflict == "error")
        stop(paste("inconsistent grand totals: state the standard errors of",
                   "the totals or use conflict=\"rescale\""))
      if (prod(sums) <= 0)
        stop("grand totals of different sign cannot be rescaled")
      b <- b * (mean(sums) / sums)[side]
      if (gaps(b))
        stop("the totals of a separate block of the table disagree")
      notes <- c(notes, "both grand totals were rescaled to their mean")
    }
    return(c(list(estimate=b), out, list(notes=notes)))
  }
  factor <- (sums[1L] - sums[2L])^2 / sum(s^2)
  if (factor > 3.84) {
    out$factor <- factor
    out$S <- factor * s^2
    notes <- c(notes, sprintf(paste(
      "the grand totals differ by %.3g of its standard errors: all stated",
      "standard errors of the totals were multiplied by %.3g"),
      sqrt(factor), sqrt(factor)))
  }
  S <- out$S
  # The remaining gap of a part is spread in proportion to the variances.
  v <- colSums(N^2 * S)
  if (any(v == 0 & abs(crossprod(N, b)) > tol*max(1, abs(b))))
    stop("the exact totals of a separate block of the table disagree")
  close <- diag(n) - (S*N) %*% (t(N) / ifelse(v > 0, v, Inf))
  if (is.null(tau2)) {
    out$gain <- close
    notes <- c(notes, paste("no earlier table: the growth of the totals is",
                            "taken as unknown"))
  } else {
    ratio <- mean(sums) / sum(z)
    if (!is.finite(ratio) || ratio <= 0)
      stop(paste("the grand totals of the older table and of the new totals",
                 "must have the same sign"))
    m <- drop(B$of(z)) * ratio
    H <- B$gram(abs(z) * ratio)
    out$grow <- H %*% (tau2[side] * H)
    Q <- .pinv(out$grow + phi*H + diag(S), 1e-13)
    q <- drop(Q %*% m)
    out$g <- sum(q*b) / sum(q*m)
    out$gain <- close %*% (diag(n) - S * (Q - tcrossprod(q) / sum(q*m)))
  }
  c(list(estimate=drop(close %*% (out$gain %*% b))), out, list(notes=notes))
}

# ---- Covariance of the error of the balanced table -----------------------

# Three sources: errors of the update (cell variances om), growth of the
# totals (grow) and errors of the new totals (S).
.covariance <- function(w, total, B) {
  P <- .pinv(B$gram(w), 1e-10)
  J <- P %*% total$gain
  rest <- diag(nrow(P)) - total$gain
  of <- total$gain %*% (total$S * t(total$gain)) +
    rest %*% total$grow %*% t(rest)
  R <- P %*% of %*% P
  list(P=P,
       diag=function(om) om - 2*w*om*B$quad(J) +
         w^2 * B$quad(J %*% B$gram(om) %*% t(J) + R),
       times=function(om, x) {
         bx <- B$of(w*x)
         z <- om * (x - B$back(crossprod(J, bx)))
         z + w * B$back(R %*% bx - J %*% B$of(z))
       },
       totals=function(om) of + rest %*% B$gram(om) %*% t(rest))
}

# Further errors from the completion of the older table. o: variances of
# the missing cells there, u: their weights, D: new over older size.
.imputation <- function(w, P, D, u, o, B) {
  Q <- .pinv(B$gram(u), 1e-10)
  A <- B$gram(D*u) %*% Q
  Go <- B$gram(o)
  Gd <- B$gram(D*o)
  N <- B$gram(D^2*o) - A %*% Gd - Gd %*% t(A) + A %*% Go %*% t(A)
  list(diag=w^2*B$quad(P %*% N %*% P) +
         D^2*(o - 2*u*o*B$quad(Q) + u^2*B$quad(Q %*% Go %*% Q)) -
         2*D*w*(o*(D*B$quad(P) - B$quad(P %*% A)) -
                u*B$quad(Q %*% (Gd - Go %*% t(A)) %*% P)),
       times=function(x) {
         a <- D * (x - B$back(P %*% B$of(w*x)))
         a <- o * (a - B$back(Q %*% B$of(u*a)))
         a <- D * (a - u*B$back(Q %*% B$of(a)))
         a - w*B$back(P %*% B$of(a))
       })
}

# ---- Step 4: subtotals and limits of the cells ---------------------------

# Point nearest to x with lo <= x <= hi in the metric of a covariance
# matrix, whose columns are column(p): dual active-set method of Goldfarb
# and Idnani (1983). The solution is unique.
.limited <- function(x, lo, hi, tol, column) {
  start <- x
  set <- integer()
  side <- nu <- numeric()
  A <- matrix(0, length(x), 0L)
  inverse <- function() .pinv(side * A[set, , drop=FALSE], 1e-14)
  for (k in seq_len(20L*length(x) + 100L)) {
    over <- pmax(lo - x, x - hi) - tol
    over[set] <- -Inf
    p <- which.max(over)
    if (over[p] <= 0) {
      at <- ifelse(side > 0, lo[set], hi[set])
      if (length(set))
        x <- start + drop(A %*% (inverse() %*% (side * (at - start[set]))))
      x <- pmin(pmax(x, lo), hi)
      x[set] <- at
      return(list(x=x, held=set))
    }
    s <- if (lo[p] > x[p]) 1 else -1
    a <- s * column(p)
    own <- 0
    repeat {
      r <- if (length(set)) drop(inverse() %*% (side * a[set])) else numeric()
      z <- a - drop(A %*% r)
      full <- if (s*z[p] > 1e-12 * s*a[p])
        (if (s > 0) lo[p] - x[p] else x[p] - hi[p]) / (s*z[p]) else Inf
      back <- ifelse(r > 0, nu / r, Inf)
      step <- min(full, back)
      if (!is.finite(step))
        stop("no table meets the exact totals, exact subtotals and bounds")
      if (is.finite(full)) x <- x + step*z
      nu <- nu - step*r
      own <- own + step
      if (step == full) break
      j <- which.min(back)
      set <- set[-j]
      side <- side[-j]
      nu <- nu[-j]
      A <- A[, -j, drop=FALSE]
    }
    set <- c(set, p)
    side <- c(side, s)
    nu <- c(nu, own)
    A <- cbind(A, a)
  }
  stop("the limits of the cells could not be met")
}

# Move the balanced table y to the subtotals b (standard errors s, cells
# L) and into its limits. om and times: cell variances and covariance.
# start: first variances of the subtotals; the result does not depend on it.
.subtotals <- function(y, om, times, L, b, s, lo, hi, reports,
                       start=s^2) {
  w <- abs(y)
  tol <- 1e-10 * pmax(w, 1e-4*max(w))
  gap <- b - drop(L %*% y)
  VL <- if (length(b)) times(t(L)) else matrix(0, length(y), 0L)
  G <- L %*% VL
  # A subtotal that the totals already determine cannot move the table.
  use <- diag(G) + s^2 > 1e-12 * drop(L %*% om)
  cache <- list()
  column <- function(p) {
    key <- as.character(p)
    if (is.null(cache[[key]]))
      cache[[key]] <<- drop(times(as.numeric(seq_along(y) == p)))
    cache[[key]]
  }
  solution <- function(s1) {
    K <- matrix(0, length(y), length(b))
    if (any(use))
      K[, use] <- VL[, use, drop=FALSE] %*%
        .pinv(G[use, use, drop=FALSE] + diag(s1[use], sum(use)), 1e-12)
    x <- y + drop(K %*% gap)
    z <- list(x=x, held=integer())
    if (any(x < lo - tol | x > hi + tol))
      z <- .limited(x, lo, hi, tol,
                    function(p) column(p) - drop(K %*% VL[p, ]))
    c(z, list(K=K, s1=s1))
  }
  own <- s > 0
  s1 <- start
  for (k in seq_len(300L)) {
    z <- solution(s1)
    if (reports == "gls" || !any(own)) break
    s2 <- pmax(s^2, s * abs(b - drop(L %*% z$x)) / 1.345)
    if (max(abs(s2 - s1)[own] / s[own]^2) <= 1e-6) break
    if (k == 300L) stop("the weights of the subtotals did not settle")
    s1 <- if (k > 60L) sqrt(s1*s2) else s2
  }
  left <- abs(b - drop(L %*% z$x))
  wrong <- which(!own & left > 1e-6 * pmax(abs(b), drop(L %*% abs(z$x))))
  if (length(wrong))
    stop(sprintf(paste("exact subtotal %d contradicts the totals, the other",
                       "exact subtotals or the bounds"), wrong[1L]))
  c(z, list(rounds=k))
}

# Limits of the free cells: signs are kept (at least 1e-4 of the size of a
# cell, or 1% of a tighter bound) and the bounds of the user hold.
.cell_limits <- function(y, lo, hi) {
  up <- y > 0
  down <- y < 0
  if (any((up & hi <= 0) | (down & lo >= 0) |
          (y == 0 & (lo > 0 | hi < 0))))
    stop("bounds contradict the sign of a cell")
  lo[up] <- pmax(lo, pmin(1e-4*y, 1e-2*hi))[up]
  hi[down] <- pmin(hi, pmax(1e-4*y, 1e-2*lo))[down]
  lo[y == 0] <- hi[y == 0] <- 0
  list(lo=lo, hi=hi)
}

# ---- Standard errors -----------------------------------------------------

# Standard errors of cells, totals and subtotals after step 4. K: gain of
# the subtotals, s1: their variances in the last round.
.standard_errors <- function(om, cov, extra, L, K, s1, S, B) {
  free <- om + if (is.null(extra)) 0 else extra$diag
  V <- cov$totals(om)
  cell <- cov$diag(om) + if (is.null(extra)) 0 else extra$diag
  line <- diag(V)
  group <- numeric(nrow(L))
  if (nrow(L)) {
    V1 <- cov$times(om, t(L))
    if (!is.null(extra)) V1 <- V1 + extra$times(t(L))
    KQ <- K %*% (L %*% V1 + diag(s1, length(s1)))
    after <- function(d, k, v, kq) d - 2*rowSums(k*v) + rowSums(kq*k)
    group <- after(diag(L %*% V1), L %*% K, L %*% V1, L %*% KQ)
    line <- after(line, B$of(K), B$of(V1), B$of(KQ))
    cell <- after(cell, K, V1, KQ)
  }
  root <- function(v, free) sqrt(ifelse(v > 1e-10*free, v, 0))
  list(cell=root(cell, free), line=root(line, diag(B$gram(om)) + S),
       group=root(group, drop(L %*% free)))
}

# Interval of a given level around the estimates.
.interval <- function(x, se, level) {
  z <- stats::qnorm((1 + level) / 2)
  list(lower=x - z*se, upper=x + z*se)
}

# ---- Inputs, order of the steps and result -------------------------------

.numbers <- function(x, n, name) {
  if (!is.numeric(x) || length(x) != n || any(!is.finite(x)))
    stop(sprintf("%s must hold %d finite numbers", name, n))
  as.double(x)
}

# Standard errors: none = exact, one number for all or one per entry.
.stated <- function(x, n, name) {
  if (is.null(x)) return(numeric(n))
  if (length(x) == 1L) x <- rep(x, n)
  x <- .numbers(x, n, name)
  if (any(x < 0)) stop(sprintf("%s must not be negative", name))
  x
}

.table <- function(x, nr, nc, name, complete=TRUE) {
  if (is.null(x) && !complete) x <- matrix(NA_real_, nr, nc)
  if (is.data.frame(x)) x <- as.matrix(x)
  if (is.matrix(x) && is.logical(x) && all(is.na(x))) x <- x + 0
  if (!is.matrix(x) || !is.numeric(x) || !identical(dim(x), c(nr, nc)) ||
      any(is.infinite(x)) || (complete && anyNA(x)))
    stop(sprintf("%s must be a%s finite numeric %d x %d matrix", name,
                 if (complete) " complete" else "", nr, nc))
  storage.mode(x) <- "double"
  x
}

# Cells of the subtotals, from row by row to column by column.
.selection <- function(sub, k, nr, nc) {
  if (!k) return(matrix(0, 0L, nr*nc))
  if (is.data.frame(sub)) sub <- as.matrix(sub)
  if (is.null(dim(sub))) sub <- matrix(sub, 1L)
  if (!(is.numeric(sub) || is.logical(sub)) ||
      !identical(dim(sub), c(k, nr*nc)) || !all(sub %in% 0:1) ||
      any(rowSums(sub) == 0))
    stop(sprintf(paste("sub must hold 0 and 1, with one row per subtotal",
                       "and one column per cell (%d x %d)"), k, nr*nc))
  sub[, as.vector(matrix(seq_len(nr*nc), nr, nc, byrow=TRUE)), drop=FALSE] + 0
}

# Step 1. seed_fit(r, c, hook) is the TMPinvi call of version 1.0.
.older <- function(ival, a_row, a_col, history, b, seed_fit, bounds_of,
                   solver, hooked, impute, update, zero_diagonal, tol, it, B) {
  nr <- length(B$rows)
  nc <- length(b) - nr
  row <- B$rows
  zero <- if (identical(zero_diagonal, "exact")) "exact" else FALSE
  prior <- .table(ival, nr, nc, "ival", complete=FALSE)
  if (!impute && anyNA(prior))
    stop("with impute=FALSE, ival must be complete, real and finite")
  limits <- NULL
  if (!hooked) {
    limits <- .limits(bounds_of(prior), nr, nc, zero)
    prior[is.na(prior) & limits$lo == 0 & limits$hi == 0] <- 0
  }
  miss <- is.na(prior)
  given <- !is.null(a_row) || !is.null(a_col)
  if (given)
    a <- c(.numbers(a_row, nr, "a_row"), .numbers(a_col, nc, "a_col"))
  if (!is.null(history)) {
    if (!is.list(history) || is.data.frame(history)) history <- list(history)
    history <- lapply(seq_along(history), function(k)
      .table(history[[k]], nr, nc, sprintf("history[[%d]]", k)))
  }
  route <- if (!any(miss)) "complete" else
           if (given && length(history)) "history" else "tmpinvi"
  out <- list(route=route, prior=prior, miss=miss, fit=NULL, notes=character())
  if (route == "tmpinvi") {
    r <- if (given) a else b
    if (!given) {
      sums <- c(sum(b[row]), sum(b[-row]))
      if (abs(diff(sums)) > tol*max(1, abs(b))) {
        if (prod(sums) <= 0)
          stop("grand totals of different sign cannot be rescaled")
        r <- b * rep(mean(sums) / sums, c(nr, nc))
      }
    } else if (abs(sum(a[row]) - sum(a[-row])) > tol*max(1, abs(a)))
      stop("a_row and a_col have different sums")
    out$fit <- seed_fit(r[row], r[-row], function(v) {
      out$prior <<- v
      pairs <- bounds_of(v)
      limits <<- .limits(pairs, nr, nc, zero)
      if (!given) return(pairs)
      # The bounds belong to the new table; only its zeros hold in both.
      x <- as.vector(t(ifelse(limits$lo == 0 & limits$hi == 0, 0, NA_real_)))
      cbind(x, x)
    })
    if (any(out$fit$replaced)) stop("cannot balance a fit with replaced cells")
    out$Z <- out$fit$x
    if (is.null(out$prior)) out$prior <- prior
    out$notes <- paste(
      "the missing cells were filled in by TMPinvi from the",
      if (given) "older totals" else "new totals",
      if (!given && !identical(r, b)) "(rescaled to their mean)" else "",
      "without an earlier table: no standard errors")
    out$notes <- gsub("  ", " ", out$notes)
    if (length(history))
      out$notes <- c(out$notes, paste("the earlier tables were not used:",
                                      "they need a_row and a_col"))
    return(c(out, list(limits=limits)))
  }
  if (solver || isTRUE(as.logical(zero_diagonal)))
    stop(paste("TMPinvi is not used here: remove its options, the hooks and",
               "zero_diagonal=TRUE"))
  if (!isFALSE(update) && route == "complete")
    stop("update=TRUE needs missing cells in ival")
  if (route == "complete") {
    sums <- c(rowSums(prior), colSums(prior))
    if (given && any(abs(a - sums) > 1e-6*max(1, abs(sums))))
      stop("ival is complete, but its sums differ from a_row and a_col")
    a <- sums
    out$Z <- prior
  }
  if (length(history)) {
    G <- tryCatch(.update(history[[length(history)]], a[row], a[-row], tol, it),
                  error=function(e)
                    stop(paste("the last earlier table cannot be updated to",
                               "the older totals:", conditionMessage(e)),
                         call.=FALSE))
    if (route == "history") {
      full <- .complete(prior, miss, G, a[row], a[-row], B)
      out$Z <- full$Z
      out$u <- full$u
      out$open <- full$open
    }
    out$learned <- .learn(c(history, list(out$Z)), G, miss, B, tol, it)
    out$notes <- c(out$notes, out$learned$notes)
  }
  c(out, list(limits=limits))
}

.reconcile <- function(call, b_row, b_col, ival, seed_fit, bounds_of, solver,
                       hooked, impute, update, zero_diagonal, tol, it,
                       a_row, a_col, se_row, se_col, b_sub, se_sub, sub,
                       history, reports, conflict, level) {
  .controls(0, 0, tol, it)
  if (!is.numeric(level) || !isTRUE(level > 0 && level < 1))
    stop("level must be a number between 0 and 1")
  nr <- length(b_row)
  nc <- length(b_col)
  B <- .sums(nr, nc)
  b <- c(.numbers(b_row, nr, "b_row"), .numbers(b_col, nc, "b_col"))
  s <- c(.stated(se_row, nr, "se_row"), .stated(se_col, nc, "se_col"))
  if (is.null(b_sub) != is.null(sub) || (is.null(b_sub) && !is.null(se_sub)))
    stop("subtotals need b_sub (values) and sub (cells)")
  k <- length(b_sub)
  if (k) b_sub <- .numbers(b_sub, k, "b_sub")
  s_sub <- .stated(se_sub, k, "se_sub")
  L <- .selection(sub, k, nr, nc)

  old <- .older(ival, a_row, a_col, history, b, seed_fit, bounds_of, solver,
                hooked, impute, update, zero_diagonal, tol, it, B)
  .newer(call, old, b, s, b_sub, s_sub, L, reports, conflict, level, update,
         tol, it, B)
}

# Steps 2 to 4 and the standard errors. old: result of .older().
.newer <- function(call, old, b, s, b_sub, s_sub, L, reports, conflict, level,
                   update, tol, it, B) {
  row <- B$rows
  nr <- length(row)
  nc <- length(b) - nr
  k <- length(b_sub)
  learned <- old$learned
  lo <- as.vector(old$limits$lo)
  hi <- as.vector(old$limits$hi)
  fixed <- lo == hi
  offset <- ifelse(fixed, lo, 0)
  Z <- old$Z
  z <- ifelse(fixed, 0, as.vector(Z))

  net <- b - drop(B$of(offset))
  total <- .totals(z, net, s, learned$tau2, learned$phi, conflict, tol, B)
  target <- b + (total$estimate - net)
  plus <- drop(B$of(z > 0)) > 0
  minus <- drop(B$of(z < 0)) > 0
  bad <- which((plus & !minus & total$estimate <= 0) |
               (minus & !plus & total$estimate >= 0))
  if (length(bad))
    stop(sprintf("%s cannot reach the total %g with cells of one sign",
                 .line(bad[1L], nr), target[bad[1L]]))
  target <- ifelse(plus | minus, target, drop(B$of(offset)))

  pairs <- matrix(ifelse(fixed, lo, NA_real_), nr, nc)
  pairs <- as.vector(t(pairs))
  g <- gras(Z, target[row], target[-row], tol, it, cbind(pairs, pairs))
  y <- ifelse(fixed, 0, as.vector(g$x))
  w <- abs(y)
  x <- y
  held <- if (is.null(old$open)) integer() else
          which(as.vector(old$open) & y == 0 & !fixed)
  limits <- .cell_limits(y, ifelse(fixed, 0, lo), ifelse(fixed, 0, hi))
  cov <- .covariance(w, total, B)
  K <- matrix(0, length(y), k)
  s1 <- s_sub^2
  rounds <- 0L
  if (k || any(y < limits$lo | y > limits$hi)) {
    phi <- learned$phi
    if (is.null(phi)) {
      if (any(s_sub > 0) || any(s > 0))
        stop(paste("subtotals with standard errors, and subtotals or bounds",
                   "together with uncertain totals, need at least one",
                   "earlier table in history: without it the size of the",
                   "update errors is unknown"))
      phi <- 1
    }
    om <- phi * w
    fine <- .subtotals(y, om, function(x) cov$times(om, x), L,
                       b_sub - drop(L %*% offset), s_sub, limits$lo,
                       limits$hi, reports)
    x <- fine$x
    K <- fine$K
    s1 <- fine$s1
    rounds <- fine$rounds
    held <- c(held, fine$held)
  }
  if (length(held))
    old$notes <- c(old$notes, sprintf(paste(
      "%d cell%s at a limit: no standard error there"), length(held),
      if (length(held) > 1L) "s are" else " is"))

  size <- if (any(w > 0)) mean(w[w > 0]) else 0
  se <- NULL
  if (!is.null(learned$law)) {
    law <- function(w, size) learned$law[1L]*size*w + learned$law[2L]*w^2
    extra <- NULL
    if (any(old$u > 0)) {
      u <- as.vector(old$u)
      D <- ifelse(u > 0 & z != 0, w / abs(z), 0)
      extra <- .imputation(w, cov$P, D, u, law(u, learned$size), B)
    }
    se <- .standard_errors(law(w, size), cov, extra, L, K, s1, total$S, B)
    se$cell[held] <- NA
  } else se <- list(cell=rep(NA_real_, nr*nc), line=rep(NA_real_, nr + nc),
                    group=rep(NA_real_, k))

  shape <- function(v) matrix(v, nr, nc, dimnames=dimnames(old$prior))
  if (is.null(dimnames(Z))) dimnames(Z) <- dimnames(old$prior)
  if (is.null(dimnames(g$x))) dimnames(g$x) <- dimnames(old$prior)
  x <- shape(x + offset)
  data <- x
  if (isTRUE(as.logical(update))) {
    data <- old$prior
    data[is.na(data)] <- x[is.na(data)]
  }
  ci <- .interval(x, shape(se$cell), level)
  lines <- function(given, s, estimate, se, names) {
    i <- .interval(estimate, se, level)
    data.frame(given=given, se_given=s, estimate=estimate,
               change=ifelse(s > 0, (estimate - given) / s, NA_real_),
               se=se, lower=i$lower, upper=i$upper,
               row.names=if (!is.null(names)) make.unique(names))
  }
  sums <- c(rowSums(x), colSums(x))
  rows <- lines(b[row], s[row], sums[row], se$line[row], rownames(x))
  cols <- lines(b[-row], s[-row], sums[-row], se$line[-row], colnames(x))
  groups <- lines(as.double(b_sub), s_sub, drop(L %*% as.vector(x)), se$group,
                  names(b_sub))
  groups$weight <- ifelse(s_sub > 0, s_sub^2 / s1, 1)
  fields <- c("full", "model", "replaced", "sweeps", "converged", "check")
  copies <- if (!is.null(old$fit)) old$fit[fields] else
            structure(vector("list", length(fields)), names=fields)
  coef <- if (is.null(learned$law)) c(NA_real_, NA_real_) else
          learned$law * c(size, 1)
  structure(c(
    list(call=call, x_seed=Z, x=x, data=data, fit=old$fit, gras=g), copies,
    list(se=shape(se$cell), lower=ci$lower, upper=ci$upper,
         reconcile=list(
           rows=rows, cols=cols, subtotals=groups, g=total$g,
           tau=if (is.null(learned)) c(NA_real_, NA_real_) else
               sqrt(learned$tau2),
           phi=if (is.null(learned)) NA_real_ else learned$phi,
           a=coef[1L], b=coef[2L], factor=total$factor,
           updates=if (is.null(learned)) 0L else learned$updates,
           held=length(held), rounds=rounds, reports=reports, level=level,
           route=old$route, notes=c(old$notes, total$notes)))),
    class="igras")
}

.print_reconcile <- function(r) {
  f <- function(v) paste(format(signif(v, 3), trim=TRUE), collapse=", ")
  most <- function(v) if (all(is.na(v))) 0 else max(abs(v), na.rm=TRUE)
  cat("iGRAS:", switch(r$route, complete="complete older table",
                       history="older table completed with an earlier table",
                       tmpinvi="older table filled in by TMPinvi"), "\n")
  change <- c(r$rows$change, r$cols$change)
  cat("Totals:", if (all(is.na(change))) "exact" else
      paste("reconciled, largest change", f(most(change)),
            "stated standard errors"), "\n")
  if (nrow(r$subtotals))
    cat(sprintf(paste("Subtotals: %d (%s), largest change %s stated standard",
                      "errors, smallest weight %s\n"), nrow(r$subtotals),
                r$reports, f(most(r$subtotals$change)),
                f(min(r$subtotals$weight))))
  if (r$updates)
    cat(sprintf(paste("Learned from %d earlier update%s: tau %s; phi %s;",
                      "variance %s|x| + %s x^2\n"), r$updates,
                if (r$updates > 1L) "s" else "", f(r$tau), f(r$phi), f(r$a),
                f(r$b)))
  for (note in r$notes) cat(strwrap(paste("Note:", note), exdent=2), sep="\n")
}
