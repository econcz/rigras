# iGRAS 2.0: older totals, uncertain new totals, subtotals, standard errors.
#
# igras() comes here only if one of the new arguments is used. The four
# steps are separate functions: .older(), .totals(), gras(), .subtotals().
# The argument doubt has its own file, doubt.R.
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

# Generalized inverse V V' of a symmetric matrix: .root() is V, .pinv() the
# product. The matrix is scaled to a unit diagonal first, so that lines of
# very different size are treated alike. svd() and not eigen(): the LAPACK
# routine of eigen(symmetric=TRUE), dsyevr, loses accuracy in some builds of
# LAPACK.
.root <- function(G, tol) {
  d <- sqrt(pmax(diag(G), 0))
  d[d == 0] <- 1
  e <- svd((G + t(G)) / (2 * outer(d, d)), nu=0L)
  k <- e$d > tol * max(e$d, 0)
  V <- e$v[, k, drop=FALSE] / d
  V / rep(sqrt(e$d[k]), each=nrow(V))
}

.pinv <- function(G, tol) tcrossprod(.root(G, tol))

# Variances v, computed as the difference of variances of a given size: what
# is below 1e-10 of this size is rounding noise.
.clean <- function(v, size) ifelse(size > 0 & v > 1e-10*size, v, 0)

# This size for b'P N P b (N: variances, not negative) at every cell. If it
# is itself zero but for rounding, the sum without signs gives the limit.
.size <- function(P, N, B) pmax(B$quad(P %*% N %*% P),
                                1e-4 * B$quad(abs(P) %*% N %*% abs(P)))

# ---- Step 1: complete the older table and learn from earlier ones --------

# GRAS update of an earlier table. A line of one sign whose new total is
# zero becomes zero, the limit of the GRAS factor. Zero but for rounding is
# judged within the line: by its cells in x and by the known cells behind the
# new total (size: their sizes, added up by row and by column). A total of the
# other sign can only be rounding: there the largest total counts, too.
.update <- function(x, r, c, tol, it, size=0) {
  row <- seq_along(r)
  total <- c(r, c)
  most <- max(abs(total))
  repeat {
    lines <- function(f) c(rowSums(f(x)), colSums(f(x)))
    plus <- lines(function(x) x > 0) > 0
    minus <- lines(function(x) x < 0) > 0
    other <- ifelse(total * (plus - minus) > 0, 0, most)
    zero <- plus != minus &
            abs(total) <= 1e-12 * pmax(size, lines(abs), other)
    if (!any(zero)) break
    x[zero[row], ] <- 0
    x[, zero[-row]] <- 0
    total[zero] <- 0
  }
  suppressWarnings(gras(x, total[row], total[-row], tol, it))$x
}

# min sum (z - q)^2 / (2u) subject to B(sg z) = d and z >= 0. The cells are
# z = max(y, 0) with y - q = u sg (m[i] + m[j]), one multiplier m per line, and
# the function of m to be minimized consists of quadratic pieces: Newton steps,
# each to the exact minimum along its direction, end after a few steps. Kept
# is y and not m, which can be larger by many orders. N: separate blocks of
# missing cells, see .parts(); in each of them the totals d of the rows and of
# the columns agree. The gap of a line is compared with its size: a small line
# must not be lost beside a large one. whole: size of the lines with their
# known cells; a line may miss 1e-6 of it, because its total or its known cells
# are rounded.
.nonnegative <- function(q, u, sg, d, N, B, whole=0) {
  line <- rowSums(abs(N)) > 0
  size <- pmax(abs(d), drop(B$of(q)))
  limit <- pmax(1e-8 * max(size), 1e-6 * whole)
  # Takes the difference between the rows and the columns of each part (the
  # columns of M) out of v, most of it from the large lines.
  even <- function(v, M) {
    share <- drop(crossprod(M, v)) / drop(crossprod(abs(M), size))
    v - size * drop(M %*% share)
  }
  # Parts of a block that are connected by free cells; a line without a free
  # cell is a part of its own.
  parts <- function(free) {
    M <- .parts(matrix(free, length(B$rows)))
    cbind(M, diag(length(d))[, line & rowSums(abs(M)) == 0, drop=FALSE])
  }
  y <- terms <- q
  total <- d
  least <- Inf
  idle <- 0L
  for (k in seq_len(500L)) {
    z <- pmax(y, 0)
    sums <- drop(B$of(z))
    # Gaps of the lines, without the rounding noise in the sums of a block and
    # of a part. Free cells cannot close a gap between parts (apart).
    M <- parts(z > 0)
    g <- even(drop(B$of(sg*z)) - total, N)
    e <- drop(crossprod(M, g))
    apart <- any(abs(e) > 1e-14 * drop(crossprod(abs(M), pmax(size, sums))))
    if (!apart) g <- even(g, M)
    gap <- max((abs(g) / pmax(size, 1e-4*sums))[line])
    if (gap < least) {
      least <- gap
      best <- z
      idle <- 0L
    } else idle <- idle + 1L
    if (least <= 1e-15 || (idle >= 5L && least <= 1e-10)) break
    # Newton step with the free cells, or the parts move against each other
    # until cells at zero open.
    use <- (z > 0) != apart
    G <- B$gram(u * use)
    p <- if (apart) M %*% (.pinv(crossprod(M, G %*% M), 1e-14) %*% e) else
         .pinv(G, 1e-14) %*% g
    p <- -drop(p)
    v <- u * sg * drop(B$back(p))
    most <- u * drop(B$back(abs(p)))
    v[abs(v) <= 1e-14*most] <- 0
    # The slope along p rises with the curvature sum(v^2/u) of the free cells.
    w <- ifelse(v == 0, 0, v^2 / u)
    slope <- -sum(w[use])
    if (slope == 0) break
    turn <- which(v != 0 & (y > 0) == (v < 0))
    at <- -y[turn] / v[turn]
    turn <- turn[order(at)]
    at <- c(0, sort(at))
    opens <- ifelse(v[turn] > 0, w[turn], 0)
    curve <- sum(w[y > 0 & v > 0]) + cumsum(c(0, opens)) +
             rev(cumsum(rev(c(w[turn] - opens, 0))))
    slope <- slope + c(0, cumsum(curve[-length(curve)] * diff(at)))
    n <- max(which(slope < 0))
    if (curve[n] > 0) s <- at[n] - slope[n] / curve[n] else {
      # No cells with these signs have the totals: p proves it. If only
      # rounding is the cause, the smallest change of the totals helps.
      if (sum(p*d) > sum(abs(p)*limit)) break
      s <- at[n]
      change <- even(size*p, N)
      total <- total + slope[n] * change / sum(change*p)
    }
    y <- y + s*v
    terms <- pmax(terms, abs(y), s*most)
  }
  if (any(abs(drop(B$of(sg*best)) - d) > limit))
    stop(paste("the missing cells cannot meet the totals a_row and a_col",
               "with the signs of the last earlier table; supply a cell",
               "that changed its sign"))
  # Rounding noise in cells that are zero: small beside both of their lines
  # (with the known cells) and beside the start value of the cell or the values
  # that it has passed through.
  whole <- pmax(whole, size)
  none <- pmin(pmax(1e-10*terms, 1e-6*q),
               1e-12 * as.vector(outer(whole[B$rows], whole[-B$rows], pmin)))
  ifelse(best > none, best, 0)
}

# Missing cells of the older table A with totals r and c. G is the last
# earlier table, updated to these totals: it gives the signs and sizes.
.complete <- function(A, miss, G, r, c, B) {
  big <- max(abs(r), abs(c))
  least <- 1e-9 * sum(abs(G))
  sg <- ifelse(G < 0, -1, 1)
  # A cell that is zero in the earlier table starts from a small value.
  whole <- max(abs(sum(r)), 1e-9*sum(abs(r)))
  small <- 1e-4 * pmax(abs(outer(r, c)) / if (whole > 0) whole else 1, least)
  q <- ifelse(G == 0, small, abs(G))
  A[miss] <- 0
  repeat {
    # What the known cells leave of the totals. Zero but for rounding is
    # judged by the total and the known cells of the line.
    size <- pmax(abs(c(r, c)), drop(B$of(abs(A))))
    d <- c(r, c) - drop(B$of(A))
    d[abs(d) <= 1e-10*size] <- 0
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
  # The totals may be rounded: a line without missing cells may miss its
  # total, and so the rests of a separate block of missing cells may disagree.
  # Their difference is spread in proportion to them; no sign changes.
  full <- plus + minus == 0
  N <- .parts(miss)
  q <- ifelse(miss, q, 0)
  u <- ifelse(miss, pmax(q, least), 0)
  gap <- drop(crossprod(N, d))
  rest <- drop(crossprod(abs(N), abs(d)))
  open <- pmax(abs(d), drop(B$of(q)))[!full]
  if (any(full & abs(d) > 1e-6*big) ||
      any(abs(gap) > pmax(pmin(1e-6*big, 1e-2*rest), 1e-8*max(open, 0))))
    stop("a_row and a_col disagree with the known cells of ival")
  if (any(miss)) {
    d <- d - abs(d) * drop(N %*% (gap / ifelse(rest > 0, rest, 1)))
    A <- A + sg * .nonnegative(q, u, sg, ifelse(full, 0, d), N, B, size)
  }
  list(Z=A, u=u, open=miss)
}

# Size-weighted variance of the log growth of the totals; below 1e-24 it is
# rounding noise.
.growth <- function(u, v) {
  k <- u > 0 & v > 0
  w <- u[k] / sum(u[k])
  l <- log(v[k] / u[k])
  tau2 <- sum(w * (l - sum(w*l))^2)
  if (tau2 > 1e-24) tau2 else 0
}

# Errors of a GRAS update g of a table that is known (x): errors and sizes
# relative to the mean size, and leverages. A cell that fills its row and its
# column almost alone follows from their totals (leverage 1 but for rounding):
# it says nothing about the errors.
.update_errors <- function(g, x, skip, B) {
  w <- abs(as.vector(g))
  m <- mean(w[w > 0])
  h <- w * B$quad(.pinv(B$gram(w), 1e-10))
  k <- w > 0 & !skip & h < 1 - 1e-8
  u <- as.vector(g) - as.vector(x)
  u[abs(u) <= 1e-12*w] <- 0
  cbind(u=(u / m)[k], r=(w / m)[k], h=h[k])
}

# Variance law of these errors: a share c grows with the square of the
# size, the rest with the size. Most likely c on a grid; the smallest one if
# several are equally likely.
.law <- function(d) {
  if (all(d[, "u"] == 0)) return(c(0, 0))
  best <- Inf
  for (c in (0:20) / 20) {
    v <- ((1 - c)*d[, "r"] + c*d[, "r"]^2) * (1 - d[, "h"])
    s <- mean(d[, "u"]^2 / v)
    f <- length(v)*log(s) + sum(log(v))
    if (f < best - 1e-6) {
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
  # Size of the errors, NaN if no cell of the older table is known. Then the
  # latest update of an earlier table tells it.
  share <- function(g, x, on) sum((x - g)[on]^2) / sum(abs(g)[on])
  phi <- if (any(G != 0)) share(G, A, known) else 0
  size <- if (any(G != 0)) mean(abs(G)[G != 0]) else 0
  d <- .update_errors(G, A, miss, B)
  updates <- as.integer(nrow(d) > 0)
  before <- c(n - 2L, n - 3L)
  for (k in before[before > 0L]) {
    x <- tables[[k+1L]]
    g <- tryCatch(.update(tables[[k]], rowSums(x), colSums(x), tol, it,
                          drop(B$of(abs(x)))),
                  error=function(e) NULL)
    if (is.null(g)) {
      notes <- c(notes, sprintf(paste("earlier table %d could not be updated",
                                      "to the next one and was left out"), k))
      next
    }
    if (is.nan(phi)) phi <- share(g, x, g != 0)
    e <- .update_errors(g, x, FALSE, B)
    d <- rbind(d, e)
    updates <- updates + as.integer(nrow(e) > 0)
  }
  # Errors below 0.01% of a mean cell: a smaller phi would make step 4 almost
  # singular, so that rounding decides.
  if (is.nan(phi)) {
    phi <- NA_real_
    notes <- c(paste("no known older cell and no earlier update tells the",
                     "size of the update errors: phi is unknown"), notes)
  } else if (phi < 1e-8*size) {
    phi <- 1e-8*size
    notes <- c(paste(if (any(known))
                       "the last earlier table predicts the older table" else
                       "an earlier table predicts the next one",
                     "without error: phi was set to its lower limit"), notes)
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
       phi=phi, law=law, updates=updates, size=size, notes=notes)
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
# errors, net of fixed cells; size: sizes of the totals with fixed cells.
# Returns the estimate of the totals as gain %*% b, the variances S and grow
# (grow grow' is the covariance of the growth of the totals). rest is the share
# of the prior estimate: I - gain before the gaps of the totals are closed.
.totals <- function(z, b, s, tau2, phi, conflict, tol, B,
                    size=pmax(1, abs(b))) {
  nr <- length(B$rows)
  n <- length(b)
  side <- rep(1:2, c(nr, n - nr))
  N <- .parts(matrix(z != 0, nr))
  notes <- character()
  empty <- rowSums(abs(N)) == 0
  gone <- which(empty & abs(b) > pmax(tol*size, 1e-14*max(abs(b))))
  if (length(gone)) {
    if (any(s[gone] == 0))
      stop(sprintf("%s has no free cell but a nonzero exact total",
                   .line(gone[s[gone] == 0][1L], nr)))
    notes <- sprintf("%s has no free cell; its total was not used",
                     vapply(gone, .line, "", nr))
  }
  b[empty] <- s[empty] <- 0
  gaps <- function(b) max(0, abs(crossprod(N, b))) > tol*max(1, abs(b))
  # Sums of cells of both signs can be zero but for rounding.
  whole <- function(x) if (abs(sum(x)) > 1e-12*sum(abs(x))) sum(x) else 0
  sums <- c(whole(b[side == 1]), whole(b[side == 2]))
  out <- list(gain=diag(n), rest=matrix(0, n, n), S=s^2,
              grow=matrix(0, n, n), g=NA_real_, factor=1)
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
  # A difference that is only rounding says nothing about the errors.
  gap <- sums[1L] - sums[2L]
  if (abs(gap) <= 1e-14*sum(abs(b))) gap <- 0
  factor <- gap^2 / sum(s^2)
  if (factor > 3.84) {
    out$factor <- factor
    out$S <- factor * s^2
    notes <- c(notes, sprintf(paste(
      "the grand totals differ by %.3g standard errors of their difference:",
      "all stated standard errors of the totals were multiplied by %.3g"),
      sqrt(factor), sqrt(factor)))
  }
  S <- out$S
  # The remaining gap of a part is spread in proportion to the variances.
  v <- colSums(N^2 * S)
  if (any(v == 0 & abs(crossprod(N, b)) > tol*max(1, abs(b))))
    stop("the exact totals of a separate block of the table disagree")
  # x/x and not x * (1/x): what exact totals determine has exactly no share.
  close <- diag(n) - (S*N / rep(ifelse(v > 0, v, Inf), each=n)) %*% t(N)
  if (is.null(tau2)) {
    out$gain <- close
    notes <- c(notes, paste("no earlier table: the growth of the totals is",
                            "taken as unknown"))
  } else {
    if (mean(sums) * whole(z) <= 0)
      stop(paste("the grand totals of the older table and of the new totals",
                 "must have the same sign"))
    ratio <- mean(sums) / whole(z)
    m <- drop(B$of(z)) * ratio
    H <- B$gram(abs(z) * ratio)
    out$grow <- H * rep(sqrt(tau2[side]), each=n)
    # The gap says nothing about the growth and is closed first: with it Q
    # is almost singular if the errors of the totals are small. The errors
    # that are left have the covariance S. Its diagonal is the sum of the
    # other entries: a difference of variances would lose digits.
    S <- close * rep(S, each=n)
    diag(S) <- 0
    diag(S) <- rowSums(abs(S))
    C <- tcrossprod(out$grow) + phi*H
    Q <- .pinv(C + S, 1e-13)
    q <- drop(Q %*% m)
    out$g <- sum(q * drop(close %*% b)) / sum(q*m)
    # Estimate: g m + C M b or, the same in exact arithmetic, b - S M b. A line
    # takes the form with the smaller variance: with a stated error that is
    # larger by many orders (an unknown total) the other one has no digits.
    M <- Q - outer(q, q / sum(q*m))
    gain <- outer(m, q / sum(q*m)) + C %*% M
    rest <- diag(n) - gain
    own <- diag(S) <= diag(C)
    rest[own, ] <- (S %*% M)[own, ]
    gain[own, ] <- (diag(n) - rest)[own, ]
    out$gain <- gain %*% close
    out$rest <- rest
  }
  estimate <- drop(close %*% (out$gain %*% b))
  # Zero but for rounding is judged by the terms of this total: others may be
  # larger by many orders.
  terms <- drop(abs(close) %*% (abs(out$gain) %*% abs(b)))
  none <- s > 0 & abs(estimate) <= 1e-14*terms
  lost <- which(none & abs(b) > pmax(s, 1e-10*drop(B$of(abs(z)))))
  if (length(lost))
    stop(sprintf(paste("the total of %s is lost in the rounding of much larger",
                       "totals: state a smaller standard error for it"),
                 .line(lost[1L], nr)))
  estimate[none] <- 0
  c(list(estimate=estimate), out, list(notes=notes))
}

# ---- Covariance of the error of the balanced table -----------------------

# The errors have up to three independent sources: the update of the table
# (cell variances om), the new totals (errors S, growth of the totals grow)
# and the completion of the older table. Every source is a list with the
# variances of the cells and of the totals (line), the product of its
# covariance matrix with a matrix x, and the size that the variances of the
# sums f of cells have before their errors cancel. Rounding noise is removed
# source by source: an error that is known and small, such as that of a
# rounded total, must not vanish beside a large one.
.covariance <- function(w, total, B) {
  square <- function(M, G) rowSums((M %*% G) * M)
  P <- .pinv(B$gram(w), 1e-10)
  # The inverse is block diagonal. Rounding between two independent parts
  # can otherwise move the smaller one by more than its own size.
  N <- .parts(matrix(w > 0, length(B$rows)))
  if (ncol(N) > 1L) P[tcrossprod(N) == 0] <- 0
  gain <- total$gain
  J <- P %*% gain
  rest <- total$rest
  grow <- .trim(rest %*% total$grow, abs(rest) %*% abs(total$grow))
  of <- gain %*% (total$S * t(gain)) + tcrossprod(grow)
  R <- P %*% of %*% P
  size <- w^2 * .size(P, diag(diag(of)), B)
  list(P=P,
       totals=list(cell=.clean(w^2 * B$quad(R), size), line=diag(of),
                   times=function(x) w * B$back(R %*% B$of(w*x)),
                   size=function(f) drop(f(sqrt(size)))^2),
       update=function(om) {
         G <- B$gram(om)
         list(cell=.clean(om - 2*w*om*B$quad(J) +
                          w^2 * B$quad(J %*% G %*% t(J)), om),
              line=.clean(square(rest, G), square(abs(rest), G)),
              times=function(x) {
                z <- om * (x - B$back(crossprod(J, B$of(w*x))))
                z - w * B$back(J %*% B$of(z))
              },
              size=function(f) drop(f(om)))
       },
       # The same errors as sums of independent ones of variance 1: u of the
       # update, t of the totals. into(x): the sums x of cells as x + B'm, one
       # column (x, m) each, where x is 0 in the cells of the tree; of(a): what
       # these sums have of (u, t); size: size of the errors that an entry of a
       # brings; out(e): change of the cells by e = (u, t). noise(a, size):
       # rounding of the values of these sums, whose terms have this size. What
       # the table misses of its totals (miss) belongs to it, because sums that
       # the totals tie together differ by that much without reason.
       errors=function(om, miss) {
         root <- sqrt(om)
         H <- cbind(gain * rep(sqrt(total$S), each=nrow(P)), grow)
         # The totals of a part depend on each other: its least precise line
         # follows from the others, so that small errors stay apart.
         line <- rowSums(H^2) + square(rest, B$gram(om))
         last <- apply(N != 0, 2L, function(on) which.max(ifelse(on, line, -1)))
         side <- N[cbind(last, seq_along(last))]
         cells <- seq_along(w)
         tree <- .tree(w, length(B$rows), last)
         into <- function(x) {
           m <- matrix(0, nrow(P), ncol(x))
           for (k in seq_along(tree$order))
             m[tree$order[k], ] <- x[tree$cell[k], ] - m[tree$from[k], ]
           rbind((x - B$back(m)) * (w > 0), m)
         }
         of <- function(a) {
           x <- a[cells, , drop=FALSE]
           m <- P %*% B$of(w*x)
           m <- m + P %*% B$of(w*(x - B$back(m)))
           x <- x - B$back(m)
           m <- a[-cells, , drop=FALSE] + m -
               N %*% (side * m[last, , drop=FALSE])
           rbind(root * (x + B$back(crossprod(rest, m))), crossprod(H, m))
         }
         # Cells that can move: not those that exact totals determine
         free <- w > 0
         alone <- which(free & 1 - w*B$quad(P) <= 1e-8)
         free[alone] <- colSums(of(into(outer(cells, alone, "==") * 1))^2) > 0
         list(number=length(w) + ncol(H), size=c(root, sqrt(line)), free=free,
              into=into, of=of,
              noise=function(a, size) 1e-13*size +
                drop(crossprod(abs(a[-cells, , drop=FALSE]), miss)),
              out=function(e) {
                z <- root * e[cells, , drop=FALSE]
                sums <- B$of(z)
                more <- rest %*% sums + H %*% e[-cells, , drop=FALSE]
                more[last, ] <- more[last, , drop=FALSE] -
                  side * crossprod(N, more)
                for (twice in 1:2) {
                  z <- z + w * B$back(P %*% (more - sums))
                  sums <- B$of(z)
                }
                z
              })
       })
}

# Errors from the completion of the older table. o: variances of the missing
# cells there, u: their weights, D: new over older size.
.imputation <- function(w, P, D, u, o, B) {
  Q <- .pinv(B$gram(u), 1e-10)
  A <- B$gram(D*u) %*% Q
  Go <- B$gram(o)
  Gd <- B$gram(D*o)
  N <- B$gram(D^2*o)
  size <- D^2*o + w^2*.size(P, N, B)
  N <- N - A %*% Gd - Gd %*% t(A) + A %*% Go %*% t(A)
  cell <- .clean(w^2*B$quad(P %*% N %*% P) +
                 D^2*(o - 2*u*o*B$quad(Q) + u^2*B$quad(Q %*% Go %*% Q)) -
                 2*D*w*(o*(D*B$quad(P) - B$quad(P %*% A)) -
                        u*B$quad(Q %*% (Gd - Go %*% t(A)) %*% P)), size)
  list(cell=cell, line=numeric(nrow(P)),
       times=function(x) {
         a <- D * (x - B$back(P %*% B$of(w*x)))
         a <- o * (a - B$back(Q %*% B$of(u*a)))
         a <- D * (a - u*B$back(Q %*% B$of(a)))
         a - w*B$back(P %*% B$of(a))
       },
       size=function(f) drop(f(sqrt(size)))^2)
}

# The same sources with their covariances of cells and subtotals (V = V L'),
# and of the subtotals (G = L V L', variances: group).
.sources <- function(parts, L) lapply(parts, function(p) {
  V <- if (nrow(L)) p$times(t(L)) else matrix(0, ncol(L), 0L)
  G <- L %*% V
  c(p, list(V=V, G=G, group=.clean(diag(G), p$size(function(x) L %*% x))))
})

# ---- Step 4: subtotals and limits of the cells ---------------------------

# Step 4 changes the table by conditions: its subtotals, whose own errors have
# the standard deviations s, and cells that are held at a limit (s = 0).
# Conditions can depend on each other but for errors that are smaller by many
# orders, such as those of precise subtotals and totals. These errors decide
# then, and must not be lost in the rounding of the larger ones. Which
# conditions depend on each other is therefore found with the sums of cells
# themselves: they consist of whole numbers, so that zero is easy to see. Every
# sum is written as x + B'm: m is the part that the totals determine.

# Tree of the largest cells of every connected part of the table, from the
# lines roots: the line order[k] is joined to the line from by the cell.
.tree <- function(w, nr, roots) {
  w <- matrix(w, nr)
  n <- nr + ncol(w)
  most <- numeric(n)
  from <- order <- integer()
  near <- integer(n)
  inside <- logical(n)
  for (l in roots) repeat {
    inside[l] <- TRUE
    v <- if (l <= nr) c(numeric(nr), w[l, ]) else
      c(w[, l - nr], numeric(n - nr))
    more <- v > most
    near[more] <- l
    most <- pmax(most, v)
    most[inside] <- 0
    l <- which.max(most)
    if (most[l] == 0) break
    order <- c(order, l)
    from <- c(from, near[l])
  }
  list(order=order, from=from,
       cell=pmin(order, from) + (pmax(order, from) - nr - 1L)*nr)
}

# x without the entries that are only rounding noise of their terms (size)
.trim <- function(x, size, tol=1e-10) {
  x[abs(x) <= tol*size] <- 0
  x
}

# Independent combinations Y of the conditions a (one column (x, m) each); the
# first ones have the own errors s. The combinations are uncorrelated errors of
# variance 1, with the coefficients Q on the independent errors of the table
# and on the own ones. So Y Y' is the inverse of the covariance matrix of the
# conditions. First elimination from the largest error down (steps S with
# the largest error in row): it keeps apart what differs by many orders.
# Then the combinations are made orthogonal from the smallest up.
.settle <- function(a, s, errors) {
  k <- ncol(a)
  part <- seq_len(nrow(a))
  of <- function(x) rbind(errors$of(x[part, , drop=FALSE]),
                          s * x[length(part) + seq_along(s), , drop=FALSE])
  size <- c(errors$size, s, numeric(k - length(s)))
  A <- rbind(a, diag(k))
  S <- A[, 0L, drop=FALSE]
  row <- integer()
  while (ncol(A)) {
    top <- which.max(abs(A) * size) - 1L
    i <- top %% nrow(A) + 1L
    j <- top %/% nrow(A) + 1L
    if (A[i, j] * size[i] == 0) break
    v <- A[, j]
    S <- cbind(S, v, deparse.level=0L)
    row <- c(row, i)
    A <- A[, -j, drop=FALSE]
    f <- A[i, ] / v[i]
    A <- .trim(A - v %o% f, abs(A) + abs(v) %o% abs(f))
    A[i, ] <- 0
  }
  E <- of(S)
  Q <- E[, 0L, drop=FALSE]
  Y <- matrix(0, k, 0L)
  for (j in rev(seq_along(row))) {
    q <- E[, j]
    y <- S[-part, j]
    for (twice in 1:2) {
      g <- crossprod(Q, q)
      q <- q - drop(Q %*% g)
      y <- y - drop(Y %*% g)
    }
    Q <- cbind(Q, q / sqrt(sum(q^2)))
    Y <- cbind(Y, y / sqrt(sum(q^2)))
  }
  if (ncol(A)) {
    # Exact conditions that depend on each other: contradictions are only
    # rounding and are averaged.
    d <- sqrt(colSums(of(rbind(a, diag(k)))^2))
    D <- A[-part, , drop=FALSE]
    # The projection below removes every multiple of a column of D. Take
    # out large multiples first, so that a small exact sum keeps its digits
    # beside a much larger sum and their total.
    for (j in seq_len(ncol(D))) {
      i <- which.max(abs(D[, j]) * d)
      v <- D[, j] / D[i, j]
      Z <- Y - v %o% Y[i, ]
      take <- apply(abs(Z) * d, 2L, max) < 0.5 * apply(abs(Y) * d, 2L, max)
      Y[, take] <- Z[, take, drop=FALSE]
      if (j < ncol(D)) {
        r <- (j + 1L):ncol(D)
        D[, r] <- D[, r, drop=FALSE] - v %o% D[i, r]
      }
    }
    # As for Q above, start at the last column and orthogonalize twice.
    O <- matrix(0, k, 0L)
    for (j in rev(seq_len(ncol(D)))) {
      q <- D[, j] * d
      for (twice in 1:2) q <- q - drop(O %*% crossprod(O, q))
      O <- cbind(O, q / sqrt(sum(q^2)))
    }
    Y <- Y - O %*% crossprod(O, Y * d) / d
  }
  list(of=of, size=size, S=S, row=row, Q=Q, Y=Y)
}

# Forces of 1 that pull at the sums a of cells: change e of the errors, and what
# the conditions lose of their own forces (share). First what the conditions
# leave of the sums (a), then the conditions give way by their own errors. With
# force, the sums are added up in between, the largest force first: forces that
# hold each other must leave nothing, because the forces of precise subtotals
# are so large that their rounding alone would move the table. each: share of
# every single force.
.pulled <- function(W, a, force=NULL) {
  A <- rbind(a, matrix(0, nrow(W$Y), ncol(a)))
  R <- W$S[W$row, , drop=FALSE]
  f <- A[W$row, , drop=FALSE]
  for (j in seq_along(W$row)) {
    f[j, ] <- f[j, ] / R[j, j]
    on <- seq_along(W$row) > j
    f[on, ] <- .trim(f[on, , drop=FALSE] - R[on, j] %o% f[j, ],
                     abs(f[on, , drop=FALSE]) + abs(R[on, j]) %o% abs(f[j, ]))
  }
  A <- .trim(A - W$S %*% f, abs(A) + abs(W$S) %*% abs(f))
  A[W$row, ] <- 0
  given <- function(A) {
    E <- W$of(A)
    g <- crossprod(W$Q, E)
    loss <- A[-seq_len(nrow(a)), , drop=FALSE]
    list(a=A, e=E - W$Q %*% g,
         share=.trim(W$Y %*% g - loss, abs(W$Y) %*% abs(g) + abs(loss), 1e-12))
  }
  if (is.null(force)) return(given(A))
  all <- matrix(0, nrow(A), 1L)
  for (j in order(-abs(force))) {
    v <- A[, j] * force[j]
    all <- .trim(all + v, abs(all) + abs(v), 1e-12)
  }
  list(e=given(all)$e, each=given(A)$share * rep(force, each=nrow(W$Y)))
}

# Sums of the rows of v, the largest numbers first: numbers that cancel leave
# nothing, so that the small ones after them count.
.total <- function(v) {
  all <- numeric(nrow(v))
  if (!length(all)) return(all)
  at <- matrix(apply(-abs(v), 1L, order), ncol(v))
  for (j in seq_len(ncol(v))) {
    x <- v[cbind(seq_along(all), at[j, ])]
    all <- .trim(all + x, abs(all) + abs(x), 1e-12)
  }
  all
}

# W with one more condition, for which r is the result of .pulled()
.add <- function(W, r) {
  size <- sqrt(sum(r$e^2))
  W$row <- c(W$row, which.max(abs(r$a) * W$size))
  W$size <- c(W$size, 0)
  none <- matrix(0, 1L, ncol(W$S))
  W$S <- cbind(rbind(W$S, none), rbind(r$a, 1))
  W$Q <- cbind(W$Q, r$e / size)
  W$Y <- cbind(rbind(W$Y, none), rbind(-r$share, 1) / size)
  W
}

# Move the balanced table y to the subtotals b (standard errors s, cells
# L) and into its limits. lines: variances of the totals, errors: errors of
# the table as independent ones. A limit that is missed by at most tol counts
# as met; a cell that exact information determines may miss it by slack.
# size: size of the values in the gaps of the subtotals. A gap that is only
# their rounding is none, however precise the subtotals are.
# Returns also the gain K of the subtotals, their variances s1, the number of
# rounds, what exact information determines (exact), and the subtotal that fits
# least (worst; 0 if the table and the subtotals agree within their errors).
.subtotals <- function(y, lines, errors, L, b, s, lo, hi, reports, tol,
                       slack, size) {
  none <- "no table meets the exact totals, exact subtotals and bounds"
  w <- abs(y)
  k <- length(b)
  A <- errors$into(t(L))
  # Subtotals and cells without errors are determined by exact information:
  # they cannot move the table and cannot move.
  g <- colSums(errors$of(A)^2)
  use <- g > 0
  change <- function(e)
    errors$out(e[seq_len(errors$number), , drop=FALSE]) * errors$free
  gap <- b - drop(L %*% y)
  noise <- errors$noise(A, size)
  absurd <- s > 0 & use & abs(gap) * g / (g + s^2) > 1e6 * max(w)
  # Such a near subtotal leaves no digits for all the others.
  fail <- function(text, far) {
    p <- which(absurd & far == 0)
    if (length(p))
      text <- sprintf(paste("subtotal %d is too far from the table to be",
                            "used: check its value and its unit"), p[1L])
    stop(text)
  }
  missed <- function(x) which(s == 0 & abs(b - drop(L %*% x)) >
                              1e-6 * pmax(abs(b), drop(L %*% w)))[1L]
  # Table for subtotals with the standard errors v. Those that are far pull it
  # up (far 1) or down (-1) with the constant force limit/s instead. The limits
  # follow by the dual active-set method of Goldfarb and Idnani (1983): the
  # cell that misses its limit most is pulled there; a cell at a limit that
  # loses its force on the way is let go.
  # W: .settle() of the near subtotals, if it is known already.
  solution <- function(v, far, W=NULL) {
    near <- which(use & far == 0)
    pulls <- which(use & far != 0)
    f <- (far * limit / s)[pulls]
    held <- integer()
    side <- nu <- numeric()
    H <- A[, held, drop=FALSE]
    settled <- function() .settle(cbind(A[, near, drop=FALSE], H), v[near],
                                  errors)
    ends <- function() ifelse(side > 0, lo[held], hi[held])
    # Table and forces from all conditions; parts: forces that hold the gaps,
    # and what every far one adds to them
    state <- function(W=settled()) {
      end <- ends()
      rough <- c(noise[near], errors$noise(H, abs(end) + w[held]))
      h <- .trim(crossprod(W$Y, c(gap[near], end - y[held])),
                 crossprod(abs(W$Y), rough), 1)
      e <- W$Q %*% h
      parts <- W$Y %*% h
      if (length(pulls)) {
        a <- .pulled(W, A[, pulls, drop=FALSE], f)
        e <- e + a$e
        parts <- cbind(parts, -a$each)
      }
      list(W=W, x=y + drop(change(e)), force=.total(parts), parts=parts)
    }
    first <- z <- if (is.null(W)) state() else state(W)
    # Whether exact information contradicts itself does not depend on the pulls,
    # which can move the table very far before they are settled.
    judge <- !length(pulls)
    if (judge && !is.na(missed(z$x)))
      fail(sprintf(paste("exact subtotal %d contradicts the totals or the",
                         "other exact subtotals"), missed(z$x)), far)
    W <- z$W
    x <- z$x
    # On the way table, forces and W are changed step by step (sure FALSE).
    # Nothing is concluded from them before they are calculated anew.
    sure <- TRUE
    again <- function() {
      repeat {
        z <<- state()
        on <- length(near) + seq_along(held)
        nu <<- side * z$force[on]
        # A cell that is pulled away from its limit is let go.
        off <- -nu / rowSums(z$W$Y[on, , drop=FALSE]^2) - tol[held]
        j <- which.max(off)
        if (!length(j) || off[j] <= 0) break
        leave(j)
      }
      nu <<- pmax(nu, 0)
      W <<- z$W
      x <<- z$x
      sure <<- TRUE
    }
    leave <- function(j) {
      held <<- held[-j]
      side <<- side[-j]
      nu <<- nu[-j]
      H <<- H[, -j, drop=FALSE]
    }
    steps <- 20L*length(y) + 100L
    repeat {
      # Absurd values can leave the range of the computer.
      if (any(!is.finite(x))) fail(none, far)
      over <- pmax(lo - x, x - hi) - tol
      over[held] <- -Inf
      wide <- max(abs(x)) > 1e4*max(w)
      p <- which.max(over)
      if (over[p] <= 0) {
        if (sure) break
        again()
        next
      }
      steps <- steps - 1L
      if (!steps) fail(none, far)
      up <- if (lo[p] > x[p]) 1 else -1
      cell <- errors$into(matrix(as.numeric(seq_along(y) == p)))
      force <- 0
      a <- .pulled(W, cell)
      # If the held cells determine this one, use their limits directly.
      # Subtracting two large pulls can otherwise exchange the same limits.
      if (sure && wide && !length(near) && length(held) && all(a$e == 0)) {
        at <- y[p] + sum(a$share * (ends() - y[held]))
        if (is.finite(at) && max(lo[p] - at, at - hi[p]) <= tol[p]) {
          x[p] <- at
          next
        }
      }
      repeat {
        way <- up * drop(change(a$e))
        r <- up * side * a$share[length(near) + seq_along(held)]
        full <- if (up*way[p] > 0)
          max(lo[p] - x[p], x[p] - hi[p]) / (up*way[p]) else Inf
        back <- ifelse(r > 0, nu / r, Inf)
        step <- min(full, back)
        if (step == Inf) break
        if (full < Inf) x <- x + step*way
        nu <- nu - step*r
        force <- force + step
        if (step == full) break
        leave(which.min(back))
        W <- settled()
        sure <- FALSE
        a <- .pulled(W, cell)
      }
      if (step == Inf) {
        if (!sure) {
          again()
          next
        }
        # Exact information determines this cell: it can only miss its limit
        # by rounding.
        if (judge && over[p] > slack[p]) fail(none, far)
        tol[p] <- Inf
        next
      }
      W <- .add(W, a)
      held <- c(held, p)
      side <- c(side, up)
      nu <- c(nu, force)
      H <- cbind(H, cell)
      sure <- FALSE
      # Cells that come back from very far away have lost their digits.
      if (wide) again()
    }
    x <- pmin(pmax(x, lo), hi)
    x[held] <- ends()
    if (judge && !is.na(missed(x))) fail(none, far)
    # A precise subtotal is missed by less than the rounding of its value.
    r <- b - drop(L %*% x)
    on <- seq_along(near)
    r[near] <- v[near]^2 * z$force[on]
    # What the near ones would miss if they pulled with the constant force: what
    # is left of their force beside it decides, also if they hold a far one with
    # the same large force.
    free <- abs(r)
    if (length(near)) {
      most <- ifelse(s > 0, limit/s, 0)[near]
      rest <- .total(cbind(-most, sign(z$force[on]) *
                                    z$parts[on, , drop=FALSE]))
      free[near] <- (limit*s)[near] +
        rest / rowSums(z$W$Y[on, , drop=FALSE]^2)
    }
    list(x=x, r=r, free=free, near=near, W=first$W, s1=v^2)
  }
  # Y Y' is the inverse of the covariance matrix of the gaps. Do the subtotals
  # fit the table? The squares of their m independent combinations have the sum
  # Q, with the mean m. fit: gap of a subtotal, given all others, in standard
  # errors.
  near <- which(use)
  W <- .settle(A[, near, drop=FALSE], s[near], errors)
  Y <- W$Y
  own <- sqrt(rowSums(Y^2))
  part <- drop(.trim(crossprod(Y, gap[near]),
                     crossprod(abs(Y), noise[near]), 1))
  alone <- s > 0 & !use
  fit <- ifelse(alone, .trim(gap, noise, 1) / s, 0)
  Q <- sum(part^2) + sum(fit^2)
  m <- ncol(Y) + sum(alone)
  # Divided first: the product with a very precise Y could be too large.
  fit[near] <- drop((Y / pmax(own, 1e-300)) %*% part)
  worst <- if (Q > 3.84*m) .first(abs(fit), 1e-9*max(abs(fit))) else 0L
  limit <- rep(1.345, k)
  if (reports == "bounded") {
    # The pull of a subtotal is at most that of a gap of 1.96 standard errors.
    limit[near] <- pmin(1.345, 1.96*s[near]*own)
    limit[s == 0] <- 1.345
  }
  # A subtotal that would move the table absurdly far starts as a far one.
  far <- if (reports == "gls") numeric(k) else sign(gap) * absurd
  z <- if (any(far != 0)) solution(s, far) else solution(s, far, W)
  rounds <- 1L
  if (reports != "gls" && any(s > 0)) {
    # A subtotal further than limit standard errors from the table is far. The
    # right ones are found by exchange: all wrong ones at once as long as
    # their number falls (with three more tries), otherwise only the last
    # one, which always ends. At the edge a subtotal counts as far first. A
    # miss that is only rounding does not count.
    edge <- limit * s
    enter <- edge * (1 - 1e-9)
    fewest <- Inf
    seen <- matrix(0, 0L, k)
    repeat {
      r <- z$r
      wrong <- which(ifelse(far == 0, s > 0 & z$free > pmax(enter, noise),
                            far * r < pmax(edge, noise) * (1 - 1e-9)))
      if (!length(wrong)) break
      if (rounds == 1000L)
        stop("the weights of the subtotals did not settle")
      if (length(wrong) < fewest) {
        fewest <- length(wrong)
        tries <- 3L
      } else if (tries > 0L) tries <- tries - 1L else {
        wrong <- max(wrong)
        # A state can only come again if rounding decides at the edge: then the
        # table is the same on both sides of it.
        if (any(colSums(t(seen) != far) == 0))
          edge[wrong] <- 2*edge[wrong] + noise[wrong]
        seen <- rbind(seen, far)
      }
      back <- wrong[far[wrong] != 0]
      far[wrong] <- sign(r[wrong])
      far[back] <- 0
      enter[back] <- edge[back] * (1 + 1e-9) + noise[back]
      z <- solution(s, far)
      rounds <- rounds + 1L
    }
    # Their variances give the same table and the standard errors.
    if (any(far != 0))
      z <- solution(sqrt(pmax(s^2, abs(far)*s*abs(r)/limit)), 0*far)
  }
  K <- matrix(0, length(y), k)
  if (length(z$near)) K[, z$near] <- tcrossprod(change(z$W$Q), z$W$Y)
  list(x=z$x, K=K, s1=z$s1, rounds=rounds, worst=worst,
       exact=list(cell=!errors$free, line=lines == 0, group=!use | s == 0))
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

# Standard errors of cells, totals and subtotals after step 4. parts: result of
# .sources(), K: gain of the subtotals, s1: their variances in the last round.
# exact: what exact information determines, it has no error.
.standard_errors <- function(parts, L, K, s1, B, exact) {
  one <- function(name, f) {
    k <- f(K)
    v <- drop(k^2 %*% s1)
    for (p in parts)
      v <- v + if (!nrow(L)) p[[name]] else
        .clean(p[[name]] + rowSums(k * (k %*% p$G - 2*f(p$V))), p$size(f))
    v[exact[[name]]] <- 0
    sqrt(v)
  }
  list(cell=one("cell", identity), line=one("line", B$of),
       group=one("group", function(x) L %*% x))
}

# Interval of a given level around the estimates.
.interval <- function(x, se, level) {
  # Not (1 + level) / 2, which can be 1 but for rounding
  z <- stats::qnorm((1 - level) / 2, lower.tail=FALSE)
  list(lower=x - z*se, upper=x + z*se)
}

# ---- Inputs, order of the steps and result -------------------------------

# A setting: the first of the choices is the default. Only full words count, as
# in the other languages.
.choice <- function(x, choices, name) {
  if (is.null(x) || identical(x, choices)) return(choices[1L])
  if (!is.character(x) || length(x) != 1L || !x %in% choices) {
    n <- length(choices)
    stop(sprintf("%s must be %s or \"%s\"", name,
                 paste0("\"", choices[-n], "\"", collapse=", "), choices[n]))
  }
  x
}

# The first-stage fit without rounding noise: a cell of at most 1e-12 of the
# largest one gets its known value (prior), if the fit has not changed it, and
# is zero otherwise.
.denoised <- function(x, prior) {
  none <- 1e-12 * max(abs(x))
  noise <- abs(x) <= none
  if (is.null(prior)) prior <- 0 * x
  known <- noise & !is.na(prior) & abs(x - prior) <= none
  x[noise] <- 0
  x[known] <- prior[known]
  x
}

.numbers <- function(x, n, name) {
  # In a matrix with several rows and columns the order would decide.
  if (sum(dim(x) > 1L) > 1L)
    stop(sprintf("%s must be a vector, not a matrix", name))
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
  # Their squares have to be numbers.
  if (any(x > 0 & (x < 1e-100 | x > 1e100)))
    stop(sprintf("%s must be 0 or between 1e-100 and 1e+100", name))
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
  # The same values as in version 1.0: a number counts, 0 is FALSE.
  flag <- is.logical(zero_diagonal) || is.numeric(zero_diagonal)
  if (isFALSE(zero) && !(flag && length(zero_diagonal) == 1L &&
                         !is.na(zero_diagonal)))
    stop("zero_diagonal must be TRUE, FALSE or \"exact\"")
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
    if (is.null(out$prior)) out$prior <- prior
    out$Z <- .denoised(out$fit$x, out$prior)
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
    known <- drop(B$of(abs(ifelse(miss, 0, prior))))
    G <- tryCatch(.update(history[[length(history)]], a[row], a[-row], tol, it,
                          known),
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
                       history, reports, conflict, level, doubt) {
  .controls(0, 0, tol, it)
  if (!length(b_row) || !length(b_col))
    stop("b_row and b_col must not be empty")
  # The same values as in the first stage: 1 and 0 count, too.
  if (!((is.logical(update) || is.numeric(update)) && length(update) == 1L &&
        update %in% c(0, 1)))
    stop("update must be TRUE or FALSE")
  update <- as.logical(update)
  nr <- length(b_row)
  nc <- length(b_col)
  B <- .sums(nr, nc)
  b <- c(.numbers(b_row, nr, "b_row"), .numbers(b_col, nc, "b_col"))
  s <- c(.stated(se_row, nr, "se_row"), .stated(se_col, nc, "se_col"))
  if (is.null(b_sub) != is.null(sub) || (is.null(b_sub) && !is.null(se_sub)))
    stop("subtotals need b_sub (values) and sub (cells)")
  k <- length(b_sub)
  if (k) b_sub <- .numbers(b_sub, k, "b_sub")
  # Also their distances in standard errors have to be numbers.
  if (k && any(abs(b_sub) > 1e200))
    stop("b_sub must be between -1e+200 and 1e+200")
  s_sub <- .stated(se_sub, k, "se_sub")
  L <- .selection(sub, k, nr, nc)

  old <- .older(ival, a_row, a_col, history, b, seed_fit, bounds_of, solver,
                hooked, impute, update, zero_diagonal, tol, it, B)
  .newer(call, old, b, s, b_sub, s_sub, L, reports, conflict, level, doubt,
         update, tol, it, B)
}

# Steps 2 to 4 and the standard errors. old: result of .older().
.newer <- function(call, old, b, s, b_sub, s_sub, L, reports, conflict, level,
                   doubt, update, tol, it, B) {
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
  phi <- learned$phi
  if (isTRUE(is.na(phi))) phi <- 1e-8*learned$size
  total <- .totals(z, net, s, learned$tau2, phi, conflict, tol, B,
                   pmax(1, abs(b), drop(B$of(abs(offset)))))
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
  limits <- .cell_limits(y, ifelse(fixed, 0, lo), ifelse(fixed, 0, hi))
  x <- pmin(pmax(y, limits$lo), limits$hi)
  # Smaller misses of a limit are cut off: 1e-10 of the cell or 1e-14 of the
  # largest cell in its row and in its column, the smaller one.
  most <- c(apply(matrix(w, nr), 1L, max), apply(matrix(w, nr), 2L, max))
  both <- function(v) as.vector(outer(v[row], v[-row], pmin))
  small <- 1e-10 * pmax(w, 1e-4*both(most))
  off <- abs(y - x)
  fine <- k > 0L || any(off > small)
  cov <- if (fine || !is.null(learned$law)) .covariance(w, total, B)
  K <- matrix(0, length(y), k)
  s1 <- s_sub^2
  exact <- NULL
  rounds <- 0L
  notes <- character()
  if (fine) {
    phi <- learned$phi
    judged <- !is.null(phi) && !is.na(phi)
    if (!judged) {
      if (any(s_sub > 0) || (any(s > 0) && (k || any(off > 1e4*small))))
        stop(sprintf(paste("subtotals with standard errors, and subtotals or",
                           "bounds together with uncertain totals, need %s:",
                           "without it the size of the update errors is",
                           "unknown"),
                     if (is.null(phi))
                       "at least one earlier table in history" else
                       "a known older cell or one more earlier table"))
      phi <- 1
    }
    # In a line with an exact total a cell that exact information determines
    # may miss its limit only as far as GRAS may miss the total.
    slack <- ifelse(s > 0, Inf,
                    10 * max(tol, 1e-10) * pmax(1, abs(target), most))
    line <- cov$totals$line + cov$update(phi*w)$line
    # GRAS misses the totals by its tolerance, which is absolute for sums below
    # 1: with cells far below 1 such a miss is no rounding.
    whole <- drop(B$of(abs(offset) + w))
    miss <- pmin(pmax(abs(target - drop(B$of(offset + y))), 1e-15*whole),
                 1e-6*whole)
    errors <- cov$errors(phi*w, miss)
    given <- b_sub - drop(L %*% offset)
    large <- abs(given) + drop(L %*% (abs(offset) + w))
    step4 <- function(y, b, s, reports)
      .subtotals(y, line, errors, L, b, s, limits$lo, limits$hi, reports,
                 small, pmin(1e4*small, both(slack)), large)
    fine <- step4(y, given, s_sub, reports)
    if (judged && fine$worst)
      notes <- sprintf(paste(
        "subtotals and updated table disagree more than the standard errors",
        "allow, most of all for subtotal %d: a subtotal or a total may be",
        "wrong, standard errors may be too small, or the cells have really",
        "changed"), fine$worst)
    x <- fine$x
    K <- fine$K
    s1 <- fine$s1
    exact <- fine$exact
    rounds <- fine$rounds
  }
  # Cells at a limit, also those that the older table or the update put there.
  held <- which(w > 0 & (x <= limits$lo + 1e-6*w | x >= limits$hi - 1e-6*w))
  if (!is.null(old$open))
    held <- c(which(as.vector(old$open) & y == 0 & !fixed), held)
  if (length(held))
    old$notes <- c(old$notes, sprintf(paste(
      "%d cell%s at a limit: no standard error there"), length(held),
      if (length(held) > 1L) "s are" else " is"))

  size <- if (any(w > 0)) mean(w[w > 0]) else 0
  parts <- list()
  if (!is.null(learned$law)) {
    law <- function(w, size) learned$law[1L]*size*w + learned$law[2L]*w^2
    parts <- list(cov$update(law(w, size)), cov$totals)
    if (any(old$u > 0)) {
      u <- as.vector(old$u)
      D <- ifelse(u > 0 & z != 0, w / abs(z), 0)
      parts[[3L]] <- .imputation(w, cov$P, D, u, law(u, learned$size), B)
    }
    parts <- .sources(parts, L)
  }
  wrong <- NULL
  if (any(doubt > 0) && any(s_sub > 0)) {
    # A table that fits the subtotals: the cells beyond a limit are moved there,
    # the others follow as in step 4. A table very far away leaves no digits for
    # the totals. But if x moves away from y in one direction, its result moves
    # along a straight line in the end, and two points of this line are enough.
    within <- function(x, s) {
      into <- function(x) pmin(pmax(x, limits$lo), limits$hi)
      moved <- function(x) {
        if (any(pmax(limits$lo - x, x - limits$hi) > small))
          x <- step4(x, drop(L %*% x), s, "gls")$x
        into(x)
      }
      if (max(abs(x - y)) <= 2e4*max(w)) return(moved(x))
      far <- max(abs(x - y)) / (1e4*max(w))
      one <- moved(y + (x - y)/far)
      two <- moved(y + 2*(x - y)/far)
      into(one + (far - 1)*.trim(two - one, 2e4*w + abs(x - y)/far +
                                              abs(one) + abs(two)))
    }
    wrong <- .doubt(y, errors, L, given, s_sub, doubt, parts, large, within)
    if (wrong$near)
      notes <- c(notes, paste("doubt: too many subtotals depend on each other",
                              "to add up all patterns of wrong figures, the",
                              "probabilities are approximate"))
    p <- which(wrong$report + wrong$table > 0.5)
    if (length(p))
      notes <- c(notes, paste("doubtful subtotals (report or table wrong with",
                              "a probability above 50%):",
                              paste(p, collapse=", ")))
  } else if (any(doubt > 0))
    notes <- c(notes, paste("doubt: there is no subtotal with a standard",
                            "error, nothing was changed"))
  if (length(parts)) {
    se <- if (is.null(wrong)) .standard_errors(parts, L, K, s1, B, exact) else
      .doubt_errors(parts, L, wrong, s_sub, x, w, B, exact)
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
  # The sign of a cell is known, and so are the bounds of the user.
  ci$lower <- pmax(ci$lower, ifelse(x > 0, pmax(lo, 0), lo))
  ci$upper <- pmin(ci$upper, ifelse(x < 0, pmin(hi, 0), hi))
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
  if (any(doubt > 0)) {
    groups$p_report <- if (is.null(wrong)) numeric(k) else wrong$report
    groups$p_table <- if (is.null(wrong)) numeric(k) else wrong$table
  }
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
           held=length(held), rounds=rounds, reports=reports,
           doubt=if (any(doubt > 0)) doubt, level=level, route=old$route,
           notes=c(old$notes, total$notes, notes)))),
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
  if (!is.null(r$doubt))
    cat(sprintf(paste("Doubt: prior shares %s; largest probability of a wrong",
                      "report %s, of a wrong sum of the table %s\n"),
                f(r$doubt), f(most(r$subtotals$p_report)),
                f(most(r$subtotals$p_table))))
  if (r$updates)
    cat(sprintf(paste("Learned from %d earlier update%s: tau %s; phi %s;",
                      "variance %s|x| + %s x^2\n"), r$updates,
                if (r$updates > 1L) "s" else "", f(r$tau), f(r$phi), f(r$a),
                f(r$b)))
  for (note in r$notes) cat(strwrap(paste("Note:", note), exdent=2), sep="\n")
}
