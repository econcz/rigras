# Argument doubt of igras(): which figure is wrong if a subtotal and the table
# disagree?
#
# A sum of cells with uncertain subtotals has several figures: its reports and
# the value of the table after step 3 (given the exact subtotals). Each of them
# can be wrong, with a small prior probability. A wrong figure has one more
# error; its variance is 99 times that of the difference between report and
# table, g + s^2. Each figure has a flag, 1 if it is wrong. Reports of the same
# sum share the flag of the table. A report and the value of the table are not
# wrong at the same time, so a sum with one report has three states. A pattern
# is a state for every sum. It leads to a table as in step 4, and the result is
# the mean of these tables, weighted by the probabilities of the patterns.
#
# Y Y' is the inverse of the covariance matrix of the gaps of the subtotals if
# all figures are right, and K the gain. C shows what the errors of the flags
# (variance 1) add to the gaps. With M = C'Y Y'C and v = C'Y Y'gap, rows and
# columns of the flags that are set, these errors have the covariance matrix
# O = (I + M)^-1 and the mean a = O v. The log weight of the pattern is
#   sum(log odds) - log|I + M| / 2 + v'a / 2,
# and the gaps change by coef * a: coef is minus the additional standard error
# for a report, and this standard error times s^2/g for the value of the table.

# Prior probabilities of a wrong report and of a wrong value of the table
.shares <- function(x) {
  if (is.null(x) || isFALSE(x)) return(c(0, 0))
  if (isTRUE(x)) return(c(0.02, 0.02))
  if (!is.numeric(x) || !length(x) %in% 1:2 ||
      !isTRUE(all(x >= 0 & x <= 0.5)))
    stop("doubt must be TRUE, FALSE, or one or two numbers from 0 to 0.5")
  rep_len(as.double(x), 2L)
}

# The first one of the largest: equal values that differ only by rounding must
# not lead to different results in different programs.
.first <- function(x, step) which(x >= max(x) - step)[1L]

.logs <- function(x) vapply(x, `[[`, 0, "l")

# Probabilities of some patterns
.chance <- function(x) {
  l <- .logs(x)
  w <- exp(l - max(l))
  w / sum(w)
}

# Flags and states. G: covariance matrix of the sums, s: standard errors of the
# reports, Y: their rows of Y, h = Y'gap.
.doubt_model <- function(G, s, Y, h, share) {
  m <- length(s)
  g <- diag(G)
  # The same sum, or sums that exact information ties together
  same <- abs(G) > (1 - 1e-9)*sqrt(outer(g, g))
  first <- max.col(same * 1, "first")
  sums <- sort(unique(first))
  sum <- match(first, sums)
  if (max(tabulate(sum)) > 10L)
    stop("doubt: more than 10 subtotals report the same sum of cells")
  # Additional standard error of a wrong figure: the same for the reports of a
  # sum and for its value in the table
  more <- sqrt(99*g*(1 + 1/stats::ave(g/s^2, sum)))
  reports <- if (share[1L] > 0) m else 0L
  tables <- if (share[2L] > 0) length(sums) else 0L
  own <- seq_len(reports)
  its <- sums[seq_len(tables)]
  at <- c(own, its)
  coef <- c(-more[own], (s^2*more/g)[its])
  X <- crossprod(Y, cbind(diag(more, m)[, own, drop=FALSE],
                          G[, its, drop=FALSE]*rep((more/g)[its], each=m)))
  hat <- G %*% tcrossprod(Y)
  flags <- lapply(seq_along(sums), function(j)
    c(if (reports) which(sum == j), if (tables) reports + j))
  states <- lapply(flags, function(i) {
    r <- length(i) - (tables > 0)
    x <- outer(seq_len(2^r) - 1, 2^(seq_len(r) - 1),
               function(a, b) a %/% b %% 2)
    if (tables) rbind(cbind(x, 0), c(numeric(r), 1)) else x
  })
  member <- matrix(0, length(at), length(sums))
  for (j in seq_along(flags)) member[flags[[j]], j] <- 1
  # effect: change of the sums by the errors of the flags, rest: variances of
  # the sums if all figures are right
  list(M=crossprod(X), v=drop(crossprod(X, h)),
       odds=stats::qlogis(rep(share, c(reports, tables))), flags=flags,
       states=states, size=vapply(states, nrow, 1L), member=member,
       effect=hat[, at, drop=FALSE]*rep(coef, each=m), rest=s^2*diag(hat),
       X=X, at=at, coef=coef, more=more, sum=sum, reports=reports,
       tables=tables)
}

# One pattern as the base (state at[j] of the sum j). The others are described
# by the flags U that they change. With O and a of the base, J is I + M - M O M
# for flags that are not set there, -O for those that are and O M between the
# two kinds, and w is v - M a or a: see .changed(). sets: the flags that every
# state of a sum changes; effect, rest: as in D, for changes of the base.
.base <- function(D, at) {
  n <- length(D$v)
  z <- numeric(n)
  for (j in seq_along(at)) z[D$flags[[j]]] <- D$states[[j]][at[j], ]
  on <- which(z == 1)
  off <- which(z == 0)
  J <- D$M + diag(n)
  w <- D$v
  a <- numeric(n)
  O <- matrix(0, n, n)
  back <- diag(n)
  l <- 0
  if (length(on)) {
    R <- chol(J[on, on, drop=FALSE])
    P <- chol2inv(R)
    part <- J[on, off, drop=FALSE]
    X <- P %*% part
    a[on] <- P %*% w[on]
    l <- sum(D$odds[on]) - sum(log(diag(R))) + sum(a*w)/2
    J[off, off] <- J[off, off] - crossprod(part, X)
    J[on, off] <- X
    J[off, on] <- t(X)
    J[on, on] <- -P
    w[off] <- w[off] - crossprod(part, a[on])
    w[on] <- a[on]
    O[on, on] <- back[on, on] <- P
    back[on, off] <- -X
  }
  sets <- unlist(lapply(seq_along(at), function(j) {
    i <- D$flags[[j]]
    lapply(seq_len(D$size[j]), function(k) i[D$states[[j]][k, ] != z[i]])
  }), recursive=FALSE)
  list(at=at, z=z, l=l, a=a, O=O, J=J, w=w,
       cost=ifelse(z == 1, -D$odds, D$odds), back=back, sets=sets,
       effect=D$effect %*% back,
       rest=D$rest + rowSums((D$effect %*% O)*D$effect))
}

# The pattern that changes the flags U of the base: log weight l against the
# base; the errors of all flags change by back N w (mean, b = N w) and by
# back N back' (covariance matrix).
.changed <- function(base, U) {
  J <- base$J[U, U, drop=FALSE]
  w <- base$w[U]
  if (length(U) == 1L) {
    N <- 1/J
    size <- log(abs(J[1L]))
  } else if (length(U) == 2L) {
    d <- J[1L]*J[4L] - J[2L]*J[3L]
    N <- matrix(c(J[4L], -J[2L], -J[3L], J[1L]), 2L)/d
    size <- log(abs(d))
  } else if (length(U)) {
    q <- 1/sqrt(abs(diag(J)))
    J <- J*outer(q, q)
    N <- solve(J, tol=0)*outer(q, q)
    size <- as.vector(determinant(J)$modulus) - 2*sum(log(q))
  } else {
    N <- J
    size <- 0
  }
  b <- drop(N %*% w)
  list(l=sum(base$cost[U]) - size/2 + sum(b*w)/2, U=U, b=b, N=N)
}

# Which sums are not independent of each other? The log weight of two flags that
# change together differs from the sum of the two by more than 0.001.
.coupled <- function(D, base) {
  m <- diag(base$J)
  a <- base$w/m
  q <- base$J^2/outer(m, m)
  r <- pmax(1 - q, 0)
  more <- (outer(base$w*a, base$w*a, "+")*q - 2*outer(a, a)*base$J)/r - log(r)
  far <- !(abs(more) <= 0.002)
  far[is.na(far)] <- TRUE
  crossprod(D$member, far %*% D$member) > 0
}

# Some patterns with the probabilities p: change of the mean of every sum and of
# its variance against the base
.moved <- function(base, x, p) {
  mean <- square <- numeric(nrow(base$effect))
  for (i in seq_along(x)) if (length(x[[i]]$U)) {
    W <- base$effect[, x[[i]]$U, drop=FALSE]
    e <- drop(W %*% x[[i]]$b)
    mean <- mean + p[i]*e
    square <- square + p[i]*(rowSums((W %*% x[[i]]$N)*W) + e^2)
  }
  cbind(mean, square - mean^2)
}

# Search for the most probable pattern, the base. The sum that gains most goes
# to its best state. If no single sum gains, two sums change together; if no two
# sums gain, every sum is put into each of its other states and the others
# follow it, one by one. The patterns where this ends are kept (ends). one, two:
# patterns that change one sum (all states of all sums) and two sums (pairs ij,
# the state of the first one runs faster).
.search <- function(D) {
  of <- rep(seq_along(D$size), D$size)
  no <- sequence(D$size)
  from <- cumsum(D$size) - D$size
  pattern <- function(to)
    .changed(base, as.integer(unlist(base$sets[from + to])))
  climb <- function(to, stay) {
    l <- pattern(to)$l
    repeat {
      moved <- to != base$at
      near <- moved | rowSums(linked[, moved, drop=FALSE]) > 0
      new <- rep(-Inf, length(of))
      for (i in which(near[of] & of != stay & no != to[of]))
        new[i] <- pattern(replace(to, of[i], no[i]))$l
      i <- .first(new, step)
      if (new[i] <= l + step) return(list(at=to, l=l))
      to[of[i]] <- no[i]
      l <- new[i]
    }
  }
  base <- .base(D, rep(1L, length(D$size)))
  repeat {
    step <- 1e-9*max(1, abs(base$l))
    one <- lapply(base$sets, .changed, base=base)
    l1 <- .logs(one)
    i <- .first(l1, step)
    if (l1[i] > step) {
      base <- .base(D, replace(base$at, of[i], no[i]))
      next
    }
    linked <- .coupled(D, base)
    ij <- which(linked & lower.tri(linked), arr.ind=TRUE)[, 2:1, drop=FALSE]
    two <- lapply(seq_len(nrow(ij)), function(q) {
      j <- from[ij[q, 2L]] + seq_len(D$size[ij[q, 2L]])
      i <- from[ij[q, 1L]] + seq_len(D$size[ij[q, 1L]])
      lapply(seq_len(length(i)*length(j)) - 1L, function(r) {
        a <- i[r %% length(i) + 1L]
        b <- j[r %/% length(i) + 1L]
        if (!length(base$sets[[a]])) one[[b]] else
          if (!length(base$sets[[b]])) one[[a]] else
            .changed(base, c(base$sets[[a]], base$sets[[b]]))
      })
    })
    ends <- list()
    if (!length(two)) break
    top <- vapply(two, function(x) max(.logs(x)), 0)
    q <- .first(top, step)
    if (top[q] > step) {
      r <- .first(.logs(two[[q]]), step) - 1L
      size <- D$size[ij[q, 1L]]
      base <- .base(D, replace(base$at, ij[q, ],
                               c(r %% size, r %/% size) + 1L))
      next
    }
    # Three or more sums. pair: log weights of all changes of two sums
    pair <- matrix(-Inf, length(of), length(of))
    for (q in seq_along(two)) {
      i <- from[ij[q, 1L]] + seq_len(D$size[ij[q, 1L]])
      j <- from[ij[q, 2L]] + seq_len(D$size[ij[q, 2L]])
      pair[i, j] <- .logs(two[[q]])
      pair[j, i] <- t(pair[i, j])
    }
    seen <- character()
    higher <- NULL
    for (i in which(no != base$at[of])) {
      # Does another sum follow?
      if (max(pair[i, ]) <= l1[i] + step) next
      j <- .first(pair[i, ], step)
      to <- replace(base$at, of[c(i, j)], no[c(i, j)])
      key <- paste(to, collapse=" ")
      if (key %in% seen) next
      seen <- c(seen, key)
      end <- climb(to, of[i])
      if (end$l > step) {
        higher <- end$at
        break
      }
      if (sum(end$at != base$at) > 2L) ends <- c(ends, list(end$at))
    }
    if (is.null(higher)) break
    base <- .base(D, climb(higher, 0L)$at)
  }
  list(base=base, one=one, two=two, ij=ij, ends=ends)
}

# Patterns of the sums on that count, the other sums as in the base. From the
# known ones all changes of one sum are looked at, first from patterns with at
# least 1/10 of the largest weight, then 1/100 and so on, until there are 4096.
.window <- function(D, found, on) {
  base <- found$base
  from <- (cumsum(D$size) - D$size)[on]
  look <- function(to) .changed(base, as.integer(unlist(base$sets[from + to])))
  K <- list(base$at[on])
  for (to in found$ends) if (all(which(to != base$at) %in% on))
    K <- c(K, list(to[on]))
  for (q in which(found$ij[, 1L] %in% on & found$ij[, 2L] %in% on)) {
    size <- D$size[found$ij[q, 1L]]
    for (r in which(.logs(found$two[[q]]) >= log(1e-8)) - 1L)
      K <- c(K, list(replace(base$at[on], match(found$ij[q, ], on),
                             c(r %% size, r %/% size) + 1L)))
  }
  keys <- function(K) vapply(K, paste, "", collapse=" ")
  K <- K[!duplicated(keys(K))]
  key <- keys(K)
  x <- lapply(K, look)
  l <- .logs(x)
  open <- rep(TRUE, length(l))
  for (cut in 10^-(1:8)) repeat {
    i <- which(open & l >= max(l) + log(cut))
    if (!length(i)) break
    open[i] <- FALSE
    more <- unlist(lapply(K[i], function(to)
      unlist(lapply(seq_along(on), function(j)
        lapply(seq_len(D$size[on[j]]), function(k) replace(to, j, k))),
        recursive=FALSE)), recursive=FALSE)
    new <- keys(more)
    keep <- !duplicated(new) & !new %in% key
    if (length(l) + sum(keep) > 4096L) return(x)
    more <- more[keep]
    y <- lapply(more, look)
    K <- c(K, more)
    key <- c(key, new[keep])
    x <- c(x, y)
    l <- c(l, .logs(y))
    open <- c(open, rep(TRUE, length(y)))
  }
  x
}

# Averages over the patterns: probability p and mean error a of every flag,
# mean O of the covariance matrices, and for every matrix h of H the mean A of
# O h O, to the last one of which the covariance matrix of a between the
# patterns is added.
#
# Up to 4096 patterns are all added up. Otherwise the sums are divided into
# groups. The link of two sums is the largest difference between their joint
# result, the others as in the base, and that of the two one by one:
# probability, mean of a sum (in standard errors), standard error (relative).
# Links above 0.01 lead to one group. Within a group the patterns are added up,
# all of them (up to 256) or those that count. The changes that the groups
# bring are added; two sums of different groups add what they change together
# beyond the two one by one.
.average <- function(D, H) {
  n <- length(D$v)
  from <- cumsum(D$size) - D$size
  every <- function(on) {
    k <- as.matrix(expand.grid(lapply(D$size[on], seq_len)))
    lapply(seq_len(nrow(k)), function(r)
      .changed(base, as.integer(unlist(base$sets[from[on] + k[r, ]]))))
  }
  # Patterns x with the probabilities p, counted several times
  used <- function(x, p=.chance(x), times=1) list(list(x=x, p=p, times=times))
  if (sum(log(D$size)) <= log(4096) + 1e-9) {
    base <- .base(D, rep(1L, length(D$size)))
    use <- used(every(seq_along(D$size)))
  } else {
    found <- .search(D)
    base <- found$base
    ij <- found$ij
    one <- lapply(seq_along(D$size), function(j)
      found$one[from[j] + seq_len(D$size[j])])
    p1 <- lapply(one, .chance)
    p2 <- lapply(found$two, .chance)
    e1 <- Map(function(x, p) .moved(base, x, p), one, p1)
    # Largest change e of a sum: v is its variance
    most <- function(e, v)
      max(abs(e[, 1L])/sqrt(v), abs(e[, 2L])/(2*v))
    link <- vapply(seq_along(p2), function(q) {
      i <- ij[q, 1L]
      j <- ij[q, 2L]
      e <- .moved(base, found$two[[q]], p2[[q]])
      max(sum(abs(p2[[q]] - as.vector(outer(p1[[i]], p1[[j]]))))/2,
          most(e - e1[[i]] - e1[[j]], base$rest + e[, 2L]))
    }, 0)
    for (to in found$ends) {
      x <- .changed(base, as.integer(unlist(base$sets[from + to])))
      p <- stats::plogis(x$l)
      e <- .moved(base, list(x), p)
      on <- to != base$at
      q <- on[ij[, 1L]] & on[ij[, 2L]]
      link[q] <- pmax(link[q], p, most(e, base$rest + e[, 2L]))
    }
    group <- seq_along(one)
    room <- log(D$size)
    for (q in which(link > 0.01)) {
      k <- sort(group[ij[q, ]])
      if (k[1L] == k[2L]) next
      group[group == k[2L]] <- k[1L]
      room[k[1L]] <- room[k[1L]] + room[k[2L]]
    }
    use <- list()
    for (k in unique(group)) {
      on <- which(group == k)
      use <- c(use, used(if (length(on) == 1L) one[[on]] else
                         if (room[k] <= log(256) + 1e-9) every(on) else
                           .window(D, found, on)))
    }
    left <- which(link > 1e-6 & group[ij[, 1L]] != group[ij[, 2L]])
    for (q in left) use <- c(use, used(found$two[[q]], p2[[q]]))
    times <- tabulate(ij[left, ], length(one))
    for (j in which(times > 0L))
      use <- c(use, used(one[[j]], p1[[j]], -times[j]))
  }
  p <- mean <- numeric(n)
  N <- between <- matrix(0, n, n)
  for (u in use) {
    first <- numeric(n)
    for (r in which(u$p > 1e-12)) {
      x <- u$x[[r]]
      U <- x$U
      if (!length(U)) next
      w <- u$times*u$p[r]
      p[U] <- p[U] + w
      mean[U] <- mean[U] + w*x$b
      first[U] <- first[U] + u$p[r]*x$b
      N[U, U] <- N[U, U] + w*x$N
      between[U, U] <- between[U, U] + w*tcrossprod(x$b)
    }
    U <- which(first != 0)
    between[U, U] <- between[U, U] - u$times*tcrossprod(first[U])
  }
  back <- base$back
  A <- lapply(H, function(h) {
    near <- crossprod(back, h %*% back)
    A <- matrix(0, n, n)
    for (u in use) for (r in which(u$p > 1e-12)) {
      x <- u$x[[r]]
      U <- x$U
      if (length(U)) A[U, U] <- A[U, U] +
        u$times*u$p[r]*(x$N %*% near[U, U, drop=FALSE] %*% x$N)
    }
    side <- base$O %*% h %*% back %*% tcrossprod(N, back)
    base$O %*% h %*% base$O + side + t(side) + back %*% tcrossprod(A, back)
  })
  last <- length(H)
  A[[last]] <- A[[last]] + back %*% tcrossprod(between, back)
  list(p=pmin(pmax(ifelse(base$z == 1, 1 - p, p), 0), 1),
       a=base$a + drop(back %*% mean), O=base$O + back %*% tcrossprod(N, back),
       A=A)
}

# The subtotals b (standard errors s, cells L) and the balanced table y with its
# errors (as independent ones). sources: result of .sources(), step4: step 4 for
# other subtotals. Returns the probabilities that a report or the value of the
# table is wrong, the mean x of all patterns within the limits of the cells, and
# what .doubt_errors() needs.
.doubt <- function(y, errors, L, b, s, share, sources, step4) {
  k <- length(b)
  A <- errors$into(t(L))
  use <- colSums(errors$of(A)^2) > 0
  part <- seq_len(errors$number)
  change <- function(e) drop(errors$out(e[part, , drop=FALSE]) * errors$free)
  gap <- b - drop(L %*% y)
  sure <- which(use & s == 0)
  open <- which(use & s > 0)
  # What the exact subtotals leave: gaps d of the others, errors E and
  # variances g of their sums
  W <- .settle(A[, sure, drop=FALSE], s[sure], errors)
  E <- .pulled(W, A[, open, drop=FALSE])$e[part, , drop=FALSE]
  x <- y + change(W$Q %*% crossprod(W$Y, gap[sure]))
  d <- (b - drop(L %*% x))[open]
  g <- colSums(E^2)
  # Smaller standard errors of the reports would only cost digits.
  f <- s
  f[open] <- pmax(s[open], 1e-4*sqrt(g), 1e-4*abs(d)*(g > 0))
  both <- c(sure, open)
  W <- .settle(A[, both, drop=FALSE], f[both], errors)
  Y <- matrix(0, k, ncol(W$Y))
  Y[both, ] <- W$Y
  h <- drop(crossprod(Y, gap))
  report <- table <- shift <- numeric(k)
  # A sum that exact information determines: only its reports can be wrong.
  known <- s > 0 & !use
  known[open[g == 0]] <- TRUE
  z <- ifelse(use, drop(Y %*% h)*s, gap/s)[known]
  if (share[1L] > 0)
    report[known] <- stats::plogis(stats::qlogis(share[1L]) - log(10) +
                                     0.495*z^2)
  on <- open[g > 0]
  v <- s
  R <- matrix(0, 0L, k)
  row <- integer()
  coef <- numeric()
  none <- matrix(0, 0L, 0L)
  q <- list(O=none, A=rep(list(none), length(sources) + 1L))
  if (length(on)) {
    D <- .doubt_model(crossprod(E[, g > 0, drop=FALSE]), f[on],
                      Y[on, , drop=FALSE], h, share)
    R <- t(Y %*% D$X)
    H <- lapply(sources, function(p) R %*% p$G %*% t(R))
    q <- .average(D, c(H, list(R %*% (s^2*t(R)) + diag(nrow(R)))))
    if (D$reports) report[on] <- q$p[seq_along(on)]
    if (D$tables) table[on] <- q$p[D$reports + D$sum]
    row <- on[D$at]
    coef <- D$coef
    for (j in seq_along(row))
      shift[row[j]] <- shift[row[j]] + coef[j]*q$a[j]
    v[on] <- 1/sqrt((1 - report[on])/f[on]^2 +
                      report[on]/(f[on]^2 + D$more^2))
  }
  # Reports and standard errors that lead to the mean of all patterns, if no
  # cell misses its limit
  e <- h + drop(crossprod(Y, shift))
  x <- y + change(W$Q %*% e)
  b[on] <- (drop(L %*% x) + v^2*drop(Y %*% e))[on]
  list(report=report, table=table, x=step4(b, v, "gls")$x,
       K=tcrossprod(errors$out(W$Q[part, , drop=FALSE]) * errors$free, Y),
       R=R, row=row, coef=coef, O=q$O, A=q$A)
}

# Standard errors with doubt: variance of the mean of all patterns (sources of
# the errors, errors of the subtotals and of wrong figures, differences between
# the patterns) and the square of its distance from the final table x. q: result
# of .doubt(); the other arguments as in .standard_errors().
.doubt_errors <- function(parts, L, q, s, x, w, B, exact) {
  one <- function(name, f) {
    k <- f(q$K)
    t <- k[, q$row, drop=FALSE] * rep(q$coef, each=nrow(k))
    u <- t %*% q$O
    mean <- k + u %*% q$R
    # Variance that errors of the gaps with the covariance matrix N bring
    brought <- function(N, A) {
      N <- k %*% N
      rowSums(N*k) + 2*rowSums((N %*% t(q$R))*u) + rowSums((t %*% A)*t)
    }
    v <- pmax(brought(diag(s^2, length(s)), q$A[[length(parts) + 1L]]), 0)
    for (i in seq_along(parts)) {
      p <- parts[[i]]
      v <- v + .clean(p[[name]] + brought(p$G, q$A[[i]]) -
                        2*rowSums(mean*f(p$V)), p$size(f))
    }
    d <- drop(f(cbind(q$x - x)))
    v <- v + ifelse(abs(d) > 1e-12*drop(f(cbind(w))), d^2, 0)
    v[exact[[name]]] <- 0
    sqrt(v)
  }
  list(cell=one("cell", identity), line=one("line", B$of),
       group=one("group", function(x) L %*% x))
}
