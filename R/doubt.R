# Argument doubt of igras(): which figure is wrong if a subtotal and the table
# disagree?
#
# A sum of cells with uncertain subtotals has several figures: its reports and
# the value of the table after step 3 (given the exact subtotals). Each of them
# can be wrong, with a small prior probability. A wrong figure has one more
# error. Its variance is 99 times that of the difference between report and
# table, g + s^2, so that a difference of ten standard errors is a usual one. If
# the difference is even larger, the error has its size.
#
# A report that says little cannot show that the table is wrong. If the standard
# error of the reports is more than ten times that of the table, sqrt(g), the
# prior odds of a wrong value of the table fall with the fourth power of this
# ratio. For several reports of a sum we use the harmonic mean of their
# variances, so even a very imprecise report can affect the ratio.
#
# Each figure has a flag, 1 if it is wrong. Reports of the same sum share the
# flag of the table. A report and the value of the table are not wrong at the
# same time, so a sum with one report has three states. A pattern is a state for
# every sum. It leads to a table as in step 4, and the result is the mean of
# these tables, weighted by the probabilities of the patterns.
#
# Y Y' is the inverse of the covariance matrix of the gaps of the subtotals if
# all figures are right, and K the gain. C shows what the errors of the flags
# (variance 1) add to the gaps. With h = Y'gap and the columns X of Y'C for the
# flags that are set, these errors have the covariance matrix
# O = (I + X'X)^-1 and the mean a = O X'h. The log weight of the pattern is
#   sum(log odds) - log|I + X'X| / 2 - h'(I + X X')^-1 h / 2,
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

# Flags and states. G: covariance matrix of the sums, f: standard errors of the
# reports in this calculation, Y: their rows of Y, d: their distances from the
# table, s: their stated standard errors.
.doubt_model <- function(G, f, Y, share, d, s) {
  m <- length(f)
  g <- diag(G)
  # The same sum, or sums that exact information ties together
  same <- abs(G) > (1 - 1e-9)*outer(sqrt(g), sqrt(g))
  first <- max.col(same * 1, "first")
  sums <- sort(unique(first))
  sum <- match(first, sums)
  if (max(tabulate(sum)) > 10L)
    stop(paste("doubt: more than 10 subtotals report the same sum of cells,",
               "or sums that exact totals and subtotals tie together"))
  # Additional standard errors of a wrong report (more) and of a wrong value of
  # the table (jump). h: mean variance of the reports of a sum, far: what a
  # distance of more than ten standard errors adds
  h <- 1/stats::ave(1/f^2, sum)
  far <- pmax(0, d^2 - 100*(g + f^2))
  more <- sqrt(99*(g + h) + far)
  jump <- sqrt(99*(g + h) + stats::ave(far, sum, FUN=max))
  # Logs of the factors of the prior odds for reports that say little
  less <- 2*pmin(0, pmax(-500, log(100*g*stats::ave(1/s^2, sum))))
  reports <- if (share[1L] > 0) m else 0L
  tables <- if (share[2L] > 0) length(sums) else 0L
  own <- seq_len(reports)
  its <- sums[seq_len(tables)]
  C <- cbind(diag(more, m)[, own, drop=FALSE],
             G[, its, drop=FALSE]/rep(g[its], each=m)*rep(jump[its], each=m))
  flags <- lapply(seq_along(sums), function(j)
    c(if (reports) which(sum == j), if (tables) reports + j))
  states <- lapply(flags, function(i) {
    r <- length(i) - (tables > 0)
    x <- outer(seq_len(2^r) - 1, 2^(seq_len(r) - 1),
               function(a, b) a %/% b %% 2)
    if (tables) rbind(cbind(x, 0), c(numeric(r), 1)) else x
  })
  list(X=.trim(crossprod(Y, C), crossprod(abs(Y), abs(C)), 1e-12), C=C,
       odds=stats::qlogis(rep(share, c(reports, tables))) +
         c(numeric(reports), less[its]), flags=flags,
       states=states, size=vapply(states, nrow, 1L), at=c(own, its),
       coef=c(-more[own], (f^2*jump/g)[its]), more=more, jump=jump, sum=sum,
       reports=reports, tables=tables)
}

# Averages over the patterns of the states (one matrix for every sum): the
# probability p of every flag, its mean error a, the mean gains T of the errors
# for the combinations h, and for every covariance matrix N of h the mean A of
# T N T'. The last one of N is that of the own errors of the reports; its A also
# holds the errors of the flags themselves and the covariances of their errors a
# between the patterns. lost: see .patterns().
#
# The flags are set one by one, first those that are always set (of sums with
# one state). The vectors of gaps (one row for every combination) are the
# columns of the later flags, h, and the units, which give the gains.
.weigh <- function(D, h, N, states) {
  flags <- length(D$odds)
  p <- a <- numeric(flags)
  T <- matrix(0, flags, length(h))
  last <- length(N)
  A <- rep(list(matrix(0, flags, flags)), last)
  size <- vapply(states, nrow, 1L)
  open <- which(size > 1L)
  fixed <- unlist(lapply(which(size == 1L), function(j)
    D$flags[[j]][states[[j]][1L, ] == 1]))
  # Those that can change: sum by sum, the last flag of a sum first
  other <- unlist(lapply(D$flags[open], rev))
  all <- c(fixed, other)
  if (!length(all)) return(list(p=p, a=a, T=T, A=A, lost=0))
  k <- length(h)
  V <- cbind(D$X[, all, drop=FALSE], h, diag(k), deparse.level=0L)
  V <- lapply(seq_len(k), function(i) V[i, , drop=FALSE])
  N[[last]] <- N[[last]] - diag(k)
  set <- list()
  for (j in seq_along(fixed)) {
    set[[j]] <- .set(V, 2:ncol(V[[1L]]))
    V <- set[[j]]$V
  }
  x <- if (length(other))
    .patterns(do.call(rbind, V), N, D$odds[other], size[open],
              lengths(D$flags[open])) else
    list(p=numeric(), M=array(0, c(1L, k + 1L, 0L)),
         A=array(0, c(1L, last, 0L, 0L)), lost=0)
  M <- x$M
  B <- x$A
  for (j in rev(seq_along(fixed))) {
    y <- .behind(set[[j]], M, B, N)
    f <- dim(M)[3L]
    M <- array(c(y$new, M), c(1L, k + 1L, f + 1L))
    C <- array(0, c(1L, last, f + 1L, f + 1L))
    C[, , -1L, -1L] <- B
    C[, , 1L, -1L] <- C[, , -1L, 1L] <- y$cross
    C[, , 1L, 1L] <- y$own
    B <- C
  }
  p[all] <- c(rep(1, length(fixed)), x$p)
  a[all] <- M[1L, 1L, ]
  T[all, ] <- t(matrix(M[1L, -1L, ], k))
  for (q in seq_len(last)) A[[q]][all, all] <- B[1L, q, , ]
  list(p=p, a=a, T=T, A=A, lost=x$lost)
}

# Sets the flag of the first column. V: for every combination a matrix nodes x
# vectors. The flag with the column x has d = 1 + |x|^2. It finds the error
# a = x'v/d in every vector v. Then the vectors keep are multiplied by
# (I + x x')^(-1/2): this is what the flag leaves of them. The gaps of precise
# subtotals are so large that differences of squares would lose all digits. So v
# is divided into the multiple r of x that meets the largest element of x, and
# the rest, which is exactly 0 there.
.set <- function(V, keep) {
  x <- matrix(unlist(lapply(V, function(v) v[, 1L])), ncol=length(V))
  i <- max.col(abs(x), "first")
  r <- q <- 0*V[[1L]]
  for (k in seq_along(V)) {
    on <- i == k
    r[on, ] <- V[[k]][on, ] / x[on, k]
  }
  r[x[cbind(seq_along(i), i)] == 0, ] <- 0
  for (k in seq_along(V)) {
    u <- V[[k]] - x[, k]*r
    u[i == k, ] <- 0
    q <- q + x[, k]*u
    V[[k]] <- u[, keep, drop=FALSE]
  }
  size <- rowSums(x^2)
  d <- 1 + size
  f <- r[, keep, drop=FALSE]/sqrt(d) - q[, keep, drop=FALSE]/(d + sqrt(d))
  list(a=(q + size*r)/d, d=d,
       V=lapply(seq_along(V), function(k) V[[k]] + x[, k]*f))
}

# A flag that is set (y: result of .set for some nodes) with the averages M and
# A of the f later ones: its error and its gains (new), the products of its
# gains with each other (own) and with those of the later flags (cross) for
# every matrix of N
.behind <- function(y, M, A, N) {
  nodes <- length(y$d)
  last <- length(N)
  m <- ncol(N[[1L]])
  f <- dim(M)[3L]
  later <- seq_len(f)
  g <- y$a[, 1L + later, drop=FALSE]
  b <- y$a[, 1L + f + seq_len(m + 1L), drop=FALSE]
  bN <- lapply(N, function(N) b[, -1L, drop=FALSE] %*% N)
  times <- function(b) matrix(unlist(lapply(bN, function(y)
    rowSums(y * b[, -1L, drop=FALSE]))), nodes, last)
  new <- b
  own <- times(b)
  own[, last] <- own[, last] + 1/y$d
  cross <- array(0, c(nodes, last, f))
  for (v in later) {
    z <- matrix(M[, , v], nodes, m + 1L)
    new <- new - g[, v]*z
    cross[, , v] <- times(z)
    own <- own - g[, v]*matrix(cross[, , v], nodes, last)
  }
  for (v in later) cross <- cross - g[, v]*as.vector(A[, , v, ])
  for (v in later) own <- own - g[, v]*matrix(cross[, , v], nodes, last)
  list(new=new, own=own, cross=cross)
}

# The averages for the flags of the first columns of V. odds: their log odds,
# size: number of states of the sums, bits: number of their flags, N: covariance
# matrices of the units. The log weight of a pattern is the sum of
# odds - log(d)/2 over its flags minus |v|^2/2 for what they leave of the gaps
# h. The patterns form a tree with one level for every flag: a node has one way
# without the flag and one with it. All nodes of a level are calculated at the
# same time, and the averages on the way back. The number of a pattern has one
# binary digit for each flag.
#
# Up to 3^13 patterns are all weighed, of more only the probable ones: see
# .probable(). At most the 3^11 patterns with the largest weights are averaged
# (more only if all of them are as good as the best one), and none with a log
# weight of 20 less than the best one. lost: share of the weight that is not
# averaged or not followed.
.patterns <- function(V, N, odds, size, bits) {
  n <- length(odds)
  k <- ncol(N[[1L]])
  last <- length(N)
  # What no flag can change is the same in all patterns
  V <- .compact(V, n)
  turn <- V[, n + 1L + seq_len(k), drop=FALSE]
  N <- lapply(N, function(N) turn %*% N %*% t(turn))
  m <- nrow(V)
  V <- lapply(seq_len(m), function(i)
    matrix(c(V[i, seq_len(n + 1L)], seq_len(m) == i), 1L))
  rows <- function(V, i, j=seq_len(ncol(V[[1L]])))
    lapply(V, function(v) v[i, j, drop=FALSE])
  parts <- function(i, V) split(i, (seq_along(i) - 1L) %/%
                                  max(1, 2^18 %/% (m * ncol(V[[1L]]))))
  # The tree of the patterns no (in ascending order): for every flag a matrix
  # with a row for every node. It holds the node to which the way without the
  # flag leads, and the one with it, or 0 if no pattern takes this way.
  tree <- function(no) {
    way <- list()
    for (j in rev(seq_len(n))) {
      up <- no %/% 2
      new <- c(TRUE, diff(up) > 0)
      way[[j]] <- matrix(0, sum(new), 2L)
      way[[j]][cbind(cumsum(new), no %% 2 + 1)] <- seq_along(no)
      no <- up[new]
    }
    way
  }
  # Log weights of the patterns of a tree after the nodes i of the flag j, which
  # have the log weights s before it: a row (pattern, log weight) for each
  scan <- function(way, V, j, i, s) {
    if (j > n)
      return(cbind(i, s - Reduce(`+`, lapply(V, function(v) v[, 1L]^2))/2))
    on <- parts(seq_along(i), V)
    if (length(on) > 1L)
      return(do.call(rbind, lapply(on, function(on)
        scan(way, rows(V, on), j, i[on], s[on]))))
    to <- way[[j]][i, , drop=FALSE]
    off <- which(to[, 1L] > 0)
    on <- which(to[, 2L] > 0)
    keep <- 2:ncol(V[[1L]])
    y <- .set(rows(V, on), keep)
    scan(way, Map(rbind, rows(V, off, keep), y$V), j + 1L,
         c(to[off, 1L], to[on, 2L]), c(s[off], s[on] + odds[j] - log(y$d)/2))
  }
  weights <- function(no) {
    x <- scan(tree(no), rows(V, 1L, seq_len(n + 1L)), 1L, 1, 0)
    x[order(x[, 1L]), 2L]
  }
  unit <- 2^(sum(bits) - cumsum(bits))
  total <- prod(size)
  lost <- 0
  if (total <= 3^13 + 0.5) {
    no <- 0
    for (j in seq_along(size))
      no <- as.vector(outer((seq_len(size[j]) - 1)*unit[j], no, `+`))
  }
  if (total > 3^11 + 0.5) {
    x <- if (total <= 3^13 + 0.5) list(no=no, logs=weights(no), done=TRUE) else
      .probable(size, bits, unit, weights)
    least <- max(x$logs) - 20
    if (sum(x$logs >= least) > 3^11)
      least <- min(max(x$logs) - 1e-6,
                   sort(x$logs, decreasing=TRUE)[3^11 + 1] + 1e-6)
    w <- exp(x$logs - max(x$logs))
    lost <- sum(w[x$logs < least | !x$done])/sum(w)
    no <- sort(x$no[x$logs >= least])
  }
  way <- tree(no)
  # Averages over the patterns after the nodes i of the flag j
  walk <- function(V, j, i) {
    nodes <- length(i)
    if (j > n)
      return(list(l=-Reduce(`+`, lapply(V, function(v) v[, 1L]^2))/2,
                  p=matrix(0, nodes, 0L), M=array(0, c(nodes, m + 1L, 0L)),
                  A=array(0, c(nodes, last, 0L, 0L))))
    on <- parts(seq_len(nodes), V)
    if (length(on) > 1L) {
      x <- lapply(on, function(on) walk(rows(V, on), j, i[on]))
      join <- function(name) {
        y <- lapply(x, `[[`, name)
        array(do.call(rbind, lapply(y, function(z) matrix(z, nrow(z)))),
              c(nodes, dim(y[[1L]])[-1L]))
      }
      return(list(l=unlist(lapply(x, `[[`, "l")), p=join("p"), M=join("M"),
                  A=join("A")))
    }
    to <- way[[j]][i, , drop=FALSE]
    off <- which(to[, 1L] > 0)
    on <- which(to[, 2L] > 0)
    # Behind the flag stand the f later ones, h and the units.
    f <- n - j
    keep <- if (f) 2:ncol(V[[1L]]) else 2L
    y <- .set(rows(V, on), keep)
    x <- walk(Map(rbind, rows(V, off, keep), y$V), j + 1L,
              c(to[off, 1L], to[on, 2L]))
    # Weights of the two ways
    l <- matrix(-Inf, nodes, 2L)
    without <- seq_along(off)
    with <- length(off) + seq_along(on)
    l[off, 1L] <- x$l[without]
    l[on, 2L] <- x$l[with] + odds[j] - log(y$d)/2
    top <- pmax(l[, 1L], l[, 2L])
    w <- exp(l - top)
    total <- w[, 1L] + w[, 2L]
    w <- w/total
    # Averages of both ways
    flag <- .behind(y, x$M[with, , , drop=FALSE],
                    x$A[with, , , , drop=FALSE], N)
    later <- seq_len(f)
    p <- matrix(0, nodes, f + 1L)
    M <- array(0, c(nodes, m + 1L, f + 1L))
    A <- array(0, c(nodes, last, f + 1L, f + 1L))
    p[off, 1L + later] <- w[off, 1L]*x$p[without, ]
    p[on, 1L + later] <- p[on, 1L + later] + w[on, 2L]*x$p[with, ]
    p[, 1L] <- w[, 2L]
    M[off, , 1L + later] <- w[off, 1L]*x$M[without, , ]
    M[on, , 1L + later] <- M[on, , 1L + later] + w[on, 2L]*x$M[with, , ]
    M[on, , 1L] <- w[on, 2L]*flag$new
    A[off, , 1L + later, 1L + later] <- w[off, 1L]*x$A[without, , , ]
    A[on, , 1L + later, 1L + later] <- A[on, , 1L + later, 1L + later] +
      w[on, 2L]*x$A[with, , , ]
    A[on, , 1L, 1L + later] <- A[on, , 1L + later, 1L] <- w[on, 2L]*flag$cross
    A[on, , 1L, 1L] <- w[on, 2L]*flag$own
    # Difference between the errors of the two ways
    e <- matrix(0, nodes, f + 1L)
    e[off, 1L + later] <- -x$M[without, 1L, ]
    e[on, 1L + later] <- e[on, 1L + later] + x$M[with, 1L, ]
    e[on, 1L] <- flag$new[, 1L]
    e[w[, 1L] == 0 | w[, 2L] == 0, ] <- 0
    for (v in seq_len(f + 1L))
      A[, last, , v] <- A[, last, , v] + w[, 1L]*w[, 2L]*e[, v]*e
    list(l=top + log(total), p=p, M=M, A=A)
  }
  x <- walk(V, 1L, 1)
  M <- array(0, c(1L, k + 1L, n))
  M[1L, 1L, ] <- x$M[1L, 1L, ]
  M[1L, -1L, ] <- crossprod(turn, matrix(x$M[1L, -1L, ], m))
  list(p=as.vector(x$p), M=M, A=x$A, lost=lost)
}

# States that are near to a state of a sum with n states, a row for each state
# (see .doubt_model for their order). Up to five: all other states. More: those
# that change the flag of one report, and the one in which the table is wrong,
# which has no reports wrong or all of them as near states.
.near <- function(n) {
  k <- seq_len(n)
  if (n <= 5L) return((outer(k, seq_len(n - 1L), `+`) - 1L) %% n + 1L)
  r <- floor(log2(n))
  bit <- 2^(seq_len(r) - 1)
  x <- outer(k - 1, bit, function(a, b) a + b - 2*b*(a %/% b %% 2)) + 1
  if (n == 2^r) return(x)
  x <- cbind(x, n)
  x[n, ] <- c(1, rep(n - 1, r))
  x
}

# The probable ones of too many patterns. size: number of states of the sums,
# bits: number of their flags, unit: what a state adds to the number of a
# pattern, weights: function with the log weights of patterns.
#
# A near pattern changes one sum to a near state. The search starts from the
# pattern without a wrong figure and follows good patterns: it weighs all that
# are near to them, first those of the best pattern, then of all patterns
# within 5, 10, 15 and 20 of the best one. A pattern that is better than all
# near ones is a peak. Other peaks can differ in many sums, and all patterns in
# between can be improbable. So the search also takes all states of one sum in
# every peak, and climbs: it changes one sum, and then others, as long as this
# makes the pattern better. At most 3^13 patterns are weighed, the best ones are
# followed first, and patterns with equal weights together: their order would
# depend on rounding. Returns the numbers of the patterns, their log weights,
# and which ones have been followed (done).
.probable <- function(size, bits, unit, weights) {
  most <- 3^13
  near <- lapply(size, .near)
  of <- rep(seq_along(size), vapply(near, ncol, 1L))
  state <- function(no, j) no %/% unit[j] %% 2^bits[j]
  around <- function(no) do.call(cbind, lapply(seq_along(size), function(j) {
    k <- state(no, j)
    no + (near[[j]][k + 1, , drop=FALSE] - 1 - k)*unit[j]
  }))
  step <- function(l) 1e-9*pmax(1, abs(l))
  no <- numeric()
  logs <- numeric()
  done <- peak <- logical()
  # Weighs new patterns if there is room for them
  add <- function(new) {
    new <- sort(unique(new[!new %in% no]))
    n <- length(new)
    if (length(no) + n > most) return(FALSE)
    if (n) {
      no <<- c(no, new)
      logs <<- c(logs, weights(new))
      done <<- c(done, logical(n))
      peak <<- c(peak, logical(n))
    }
    TRUE
  }
  # From the peaks at: FALSE if there is no room
  climb <- function(at) {
    all <- unlist(lapply(which(size > 5L), function(j)
      outer(at - state(at, j)*unit[j], (seq_len(size[j]) - 1)*unit[j], `+`)))
    x <- around(at)
    if (!add(c(all, x))) return(FALSE)
    fixed <- rep(of, each=length(at))
    at <- as.vector(x)
    l <- logs[match(at, no)]
    while (length(at)) {
      x <- around(at)
      stay <- outer(fixed, of, `==`)
      x[stay] <- at[row(x)[stay]]
      if (!add(x)) return(FALSE)
      y <- matrix(logs[match(x, no)], length(at))
      i <- max.col(y, "first")
      top <- y[cbind(seq_along(at), i)]
      on <- which(top > l + step(l))
      i <- max.col(y >= top - step(top), "first")
      at <- x[cbind(on, i[on])]
      l <- top[on]
      fixed <- fixed[on]
    }
    TRUE
  }
  add(0)
  for (window in c(1e-6, 5, 10, 15, 20)) repeat {
    good <- logs >= max(logs) - window
    now <- which(good & !done)
    if (length(now)) {
      room <- (most - length(no)) %/% length(of)
      if (length(now) > room) {
        if (room < most/1000)
          return(list(no=no, logs=logs, done=done))
        least <- sort(logs[now], decreasing=TRUE)[room + 1]
        now <- now[logs[now] > least + 1e-6]
        if (!length(now)) return(list(no=no, logs=logs, done=done))
      }
      x <- around(no[now])
      add(x)
      done[now] <- TRUE
      y <- matrix(logs[match(x, no)], length(now))
      l <- logs[now]
      peak[now] <- y[cbind(seq_along(now), max.col(y, "first"))] <= l + step(l)
      next
    }
    now <- which(good & peak)
    if (!length(now)) break
    portion <- max(1, most %/% length(of)^2)
    if (length(now) > portion)
      now <- now[order(-round(1e6*logs[now]), no[now])][seq_len(portion)]
    peak[now] <- FALSE
    if (!climb(no[now])) {
      done[now] <- FALSE
      return(list(no=no, logs=logs, done=done))
    }
  }
  list(no=no, logs=logs, done=done)
}

# Orthogonal steps (Householder) after which only the rows that are returned
# have values in the first n columns of V. With the largest column and the
# largest element of it first, rows of very different size keep their digits.
# A power of two, which changes no digit, keeps the squares within the range
# of the computer.
.compact <- function(V, n) {
  open <- seq_len(nrow(V))
  left <- seq_len(n)
  done <- integer()
  while (length(open) && length(left)) {
    now <- V[open, , drop=FALSE]
    size <- max(abs(now[, left]))
    if (size == 0) break
    part <- now[, left, drop=FALSE]/2^floor(log2(size))
    j <- which.max(colSums(part^2))
    x <- part[, j]
    i <- which.max(abs(x))
    x[i] <- x[i] + sign(x[i])*sqrt(sum(x^2))
    size <- 2/sum(x^2)
    whole <- abs(now) + abs(x) %o% drop(crossprod(abs(x), abs(now)))*size
    V[open, ] <- .trim(now - x %o% drop(crossprod(x, now))*size, whole)
    V[open[-i], left[j]] <- 0
    done <- c(done, open[i])
    open <- open[-i]
    left <- left[-j]
  }
  V[done, , drop=FALSE]
}

# ---- More patterns than can be added up ----------------------------------

# The search for the most probable pattern and the comparison of the sums with
# each other use M = X'X and v = X'h, which are quick to change but lose digits
# if subtotals are very precise. So here (f, Y, h) their standard errors are at
# least 1/100 of that of the table. on: rows of the reports in Y, effect: change
# of the sums by the errors of the flags, rest: variances of the sums if all
# figures are right
.rough <- function(D, G, f, Y, on, h) {
  m <- length(f)
  g <- diag(G)
  X <- crossprod(Y[on, , drop=FALSE], D$C)
  hat <- G %*% tcrossprod(Y[on, , drop=FALSE])
  tables <- D$reports + seq_len(D$tables)
  coef <- D$coef
  coef[tables] <- (f^2*D$jump/g)[D$at[tables]]
  member <- matrix(0, length(D$at), length(D$flags))
  for (j in seq_along(D$flags)) member[D$flags[[j]], j] <- 1
  c(list(M=crossprod(X), v=drop(crossprod(X, h)), member=member,
         effect=hat[, D$at, drop=FALSE]*rep(coef, each=m), rest=f^2*diag(hat),
         R=crossprod(X, t(Y))),
    D[c("odds", "flags", "states", "size")])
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

# Averages over the patterns as in .weigh(), which does all of it for up to 3^13
# patterns. With at most 50 flags (the number of a pattern has a binary digit
# for each) it takes the probable patterns if they hold all but 0.001 of the
# weight. Otherwise the sums are divided into groups. The link of two sums is
# the largest difference between their joint result, the others as in the base,
# and that of the two one by one: probability, mean of a sum (in standard
# errors), standard error (relative). Some patterns with two or more changed
# sums are more probable than their parts: their sums are linked by the
# probability of the pattern, and with every other sum by what the pattern
# changes for it. Links above 0.001 lead to one group, the largest ones first
# and equal ones together, as long as the group has at most 3^13 patterns. All
# patterns of a group are added up, the other sums as in the base. The changes
# that the groups bring are added; two sums of different groups add what they
# change together beyond the two one by one. The groups are not used if one of
# their probabilities differs from that of the probable patterns by more than
# twice the weight that these have lost. rough: function with the result of
# .rough(), S: covariance matrices of the gaps. Returns also the change (more)
# of the gains by the pairs of sums, and near: the averages are only
# approximate. More than 0.001 of the weight is lost then, or two groups have a
# link above 0.001 or sums that change the weights of each other (.coupled).
.average <- function(D, h, N, rough, S) {
  most <- 13*log(3) + 1e-9
  whole <- if (length(D$odds) <= 50L) .weigh(D, h, N, D$states)
  if (!is.null(whole) &&
      (whole$lost <= 0.001 || sum(log(D$size)) <= most))
    return(c(whole, near=whole$lost > 0.001))
  rough <- rough()
  found <- .search(rough)
  base <- found$base
  ij <- found$ij
  from <- cumsum(D$size) - D$size
  no <- sequence(D$size)
  one <- lapply(seq_along(D$size), function(j)
    found$one[from[j] + seq_len(D$size[j])])
  p1 <- lapply(one, .chance)
  p2 <- lapply(found$two, .chance)
  e1 <- Map(function(x, p) .moved(base, x, p), one, p1)
  # Largest change e of a sum: v is its variance
  far <- function(e, v)
    max(abs(e[, 1L])/sqrt(v), abs(e[, 2L])/(2*v))
  link <- matrix(0, length(one), length(one))
  l1 <- .logs(found$one)
  step <- 1e-9*max(1, abs(base$l))
  joint <- found$ends
  for (q in seq_along(p2)) {
    i <- ij[q, 1L]
    j <- ij[q, 2L]
    e <- .moved(base, found$two[[q]], p2[[q]])
    link[i, j] <- max(
      sum(abs(p2[[q]] - as.vector(outer(p1[[i]], p1[[j]]))))/2,
      far(e - e1[[i]] - e1[[j]], base$rest + e[, 2L]))
    l2 <- .logs(found$two[[q]])
    for (r in which(l2 > log(0.001))) {
      at <- c(from[i] + (r - 1L) %% D$size[i],
              from[j] + (r - 1L) %/% D$size[i]) + 1L
      if (l2[r] > max(l1[at]) + step)
        joint <- c(joint, list(replace(base$at, c(i, j), no[at])))
    }
  }
  for (to in joint) {
    x <- list(.changed(base, as.integer(unlist(base$sets[from + to]))))
    p <- stats::plogis(x[[1L]]$l)
    if (p <= 0.001) next
    on <- to != base$at
    e <- .moved(base, x, p)
    link[on, on] <- pmax(link[on, on], p, far(e, base$rest + e[, 2L]))
    there <- .base(rough, to)
    for (k in which(!on)) {
      x <- lapply(there$sets[from[k] + seq_len(D$size[k])], .changed,
                  base=there)
      q <- .chance(x)
      e <- .moved(there, x, q) - e1[[k]]
      link[k, on] <- pmax(link[k, on], p*max(sum(abs(q - p1[[k]]))/2,
                                             far(e, base$rest + e1[[k]][, 2L])))
    }
  }
  link <- pmax(link, t(link))
  group <- seq_along(one)
  open <- which(link > 0.001 & lower.tri(link), arr.ind=TRUE)
  size <- link[open]
  while (length(size)) {
    now <- size >= max(size)*(1 - 1e-6)
    new <- group
    for (q in which(now)) {
      k <- sort(new[open[q, ]])
      new[new == k[2L]] <- k[1L]
    }
    for (k in unique(new)) {
      on <- new == k
      if (sum(log(D$size[on])) <= most) group[on] <- k
    }
    open <- open[!now, , drop=FALSE]
    size <- size[!now]
  }
  # The base, and what every group changes
  still <- Map(function(x, i) x[i, , drop=FALSE], D$states, base$at)
  start <- all <- .weigh(D, h, N, still)
  lost <- max(link * outer(group, group, "!="))
  for (k in unique(group)) {
    states <- still
    states[group == k] <- D$states[group == k]
    x <- .weigh(D, h, N, states)
    lost <- max(lost, x$lost)
    all <- list(p=all$p + x$p - start$p, a=all$a + x$a - start$a,
                T=all$T + x$T - start$T,
                A=Map(function(a, b, c) a + b - c, all$A, x$A, start$A))
  }
  left <- which(link[ij] > 1e-6 & group[ij[, 1L]] != group[ij[, 2L]])
  used <- function(x, p, times=1) list(list(x=x, p=p, times=times))
  use <- list()
  for (q in left) use <- c(use, used(found$two[[q]], p2[[q]]))
  times <- tabulate(ij[left, ], length(one))
  for (j in which(times > 0L))
    use <- c(use, used(one[[j]], p1[[j]], -times[j]))
  n <- length(D$odds)
  p <- mean <- numeric(n)
  O <- between <- matrix(0, n, n)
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
      O[U, U] <- O[U, U] + w*x$N
      between[U, U] <- between[U, U] + w*tcrossprod(x$b)
    }
    U <- which(first != 0)
    between[U, U] <- between[U, U] - u$times*tcrossprod(first[U])
  }
  back <- base$back
  last <- length(N)
  A <- lapply(seq_len(last), function(q) {
    H <- rough$R %*% S[[q]] %*% t(rough$R)
    if (q == last) H <- H + diag(n)
    near <- crossprod(back, H %*% back)
    A <- if (q == last) between else matrix(0, n, n)
    for (u in use) for (r in which(u$p > 1e-12)) {
      x <- u$x[[r]]
      U <- x$U
      if (length(U)) A[U, U] <- A[U, U] +
        u$times*u$p[r]*(x$N %*% near[U, U, drop=FALSE] %*% x$N)
    }
    side <- base$O %*% H %*% back %*% tcrossprod(O, back)
    side + t(side) + back %*% tcrossprod(A, back)
  })
  p <- pmin(pmax(all$p + ifelse(base$z == 1, -p, p), 0), 1)
  if (!is.null(whole) && max(abs(whole$p - p)) > 2*whole$lost)
    return(c(whole, near=TRUE))
  list(p=p, a=all$a + drop(back %*% mean), T=all$T,
       more=back %*% tcrossprod(O, back) %*% rough$R, A=Map(`+`, all$A, A),
       near=lost > 0.001 ||
         any(.coupled(rough, base) & outer(group, group, "!=")))
}

# The subtotals b (standard errors s, cells L, size of the values size) and the
# balanced table y with its errors (as independent ones). sources: result of
# .sources(), within: moves a table into the limits of the cells, given the
# standard errors of the subtotals. Returns the probabilities that a report or
# the value of the table is wrong, the mean x of all patterns, and what
# .doubt_errors() needs.
.doubt <- function(y, errors, L, b, s, share, sources, size, within) {
  k <- length(b)
  A <- errors$into(t(L))
  use <- colSums(errors$of(A)^2) > 0
  part <- seq_len(errors$number)
  gap <- b - drop(L %*% y)
  p <- which(s > 0 & abs(gap) > 1e100)
  if (length(p))
    stop(sprintf(paste("doubt: subtotal %d is too far from the table, check",
                       "its value and its unit"), p[1L]))
  noise <- errors$noise(A, size)
  sure <- which(use & s == 0)
  open <- which(use & s > 0)
  # Rounding of what cancels would be multiplied by the size of a wrong figure.
  change <- function(W) {
    e <- errors$out(W$Q[part, , drop=FALSE]) * errors$free
    .trim(tcrossprod(e, W$Y), tcrossprod(abs(e), abs(W$Y)), 1e-12)
  }
  # What the exact subtotals leave of the others: errors E, variances g, gaps d
  W <- .settle(A[, sure, drop=FALSE], s[sure], errors)
  E <- .pulled(W, A[, open, drop=FALSE])$e[part, , drop=FALSE]
  g <- colSums(E^2)
  pull <- change(W)
  d <- (gap - drop(L %*% (pull %*% gap[sure])))[open]
  # Beyond this the numbers would leave the range of the computer.
  p <- which(g > 0 & pmax(abs(d), s[open])^3 > 1e300*g)[1L]
  if (!is.na(p))
    stop(sprintf(paste(if (abs(d[p]) >= s[open[p]])
                         "doubt: subtotal %d is too far from the table, check"
                       else paste("doubt: the standard error of subtotal %d",
                                  "is too large for the table, check"),
                       "its value and its unit"), open[p]))
  # A report of a sum that exact information determines says nothing about
  # the other sums: far away, only its rounding would reach them.
  both <- c(sure, open[g > 0])
  # Smaller standard errors of the reports would only cost digits: the logs of
  # the weights grow with (d/f)^2, and what the other subtotals add to them has
  # to stay visible.
  f <- s
  f[open] <- pmax(s[open], 1e-6*sqrt(g), 1e-6*abs(d)*(g > 0))
  # Independent combinations of the gaps for the standard errors f
  settled <- function(f) {
    W <- .settle(A[, both, drop=FALSE], f[both], errors)
    Y <- matrix(0, k, ncol(W$Y))
    Y[both, ] <- W$Y
    list(Q=W$Q, Y=Y, h=drop(.trim(crossprod(Y, gap),
                                  crossprod(abs(Y), noise), 1)))
  }
  W <- settled(f)
  Y <- W$Y
  K <- change(W)
  report <- table <- shift <- numeric(k)
  # A sum that exact information determines: only its reports can be wrong.
  known <- s > 0 & !use
  known[open[g == 0]] <- TRUE
  z <- .trim(gap, noise, 1)
  z[open] <- .trim(d, (noise + drop(abs(L) %*% (abs(pull) %*%
                                                  noise[sure])))[open], 1)
  z <- z[known]/s[known]
  if (share[1L] > 0)
    report[known] <- stats::plogis(stats::qlogis(share[1L]) - log(10) +
                                     0.495*z^2)
  on <- open[g > 0]
  v <- s
  T <- matrix(0, 0L, k)
  row <- integer()
  coef <- numeric()
  q <- list(A=rep(list(matrix(0, 0L, 0L)), length(sources) + 1L), near=FALSE)
  if (length(on)) {
    E <- E[, g > 0, drop=FALSE]
    G <- .trim(crossprod(E), crossprod(abs(E)), 1e-12)
    D <- .doubt_model(G, f[on], Y[on, , drop=FALSE], share, d[g > 0], s[on])
    S <- c(lapply(sources, `[[`, "G"), list(diag(s^2, k)))
    N <- lapply(S, function(S)
      .trim(t(Y) %*% S %*% Y, t(abs(Y)) %*% abs(S) %*% abs(Y), 1e-12))
    q <- .average(D, W$h, N, function() {
      f[on] <- pmax(f[on], 1e-2*sqrt(diag(G)))
      W <- settled(f)
      .rough(D, G, f[on], W$Y, on, W$h)
    }, S)
    T <- tcrossprod(q$T, Y)
    if (!is.null(q$more)) T <- T + q$more
    if (D$reports) report[on] <- q$p[seq_along(on)]
    if (D$tables) table[on] <- q$p[D$reports + D$sum]
    row <- on[D$at]
    coef <- D$coef
    for (j in seq_along(row))
      shift[row[j]] <- shift[row[j]] + coef[j]*q$a[j]
    v[on] <- 1/sqrt((1 - report[on])/f[on]^2 +
                      report[on]/(f[on]^2 + D$more^2))
  }
  list(report=report, table=table, near=q$near,
       x=within(y + drop(K %*% (gap + shift)), v), K=K, T=T, row=row,
       coef=coef, A=q$A)
}

# Standard errors with doubt: variance of the mean of all patterns (sources of
# the errors, errors of the subtotals and of wrong figures, differences between
# the patterns) and the square of its distance from the final table x. q: result
# of .doubt(); the other arguments as in .standard_errors().
.doubt_errors <- function(parts, L, q, s, x, w, B, exact) {
  one <- function(name, f) {
    k <- .trim(f(q$K), f(abs(q$K)), 1e-12)
    t <- k[, q$row, drop=FALSE] * rep(q$coef, each=nrow(k))
    mean <- k + t %*% q$T
    # Variance that errors of the gaps with the covariance matrix N bring
    brought <- function(N, A) {
      N <- k %*% N
      rowSums(N*k) + 2*rowSums(tcrossprod(N, q$T)*t) + rowSums((t %*% A)*t)
    }
    v <- pmax(brought(diag(s^2, length(s)), q$A[[length(parts) + 1L]]), 0)
    for (i in seq_along(parts)) {
      p <- parts[[i]]
      v <- v + .clean(p[[name]] + brought(p$G, q$A[[i]]) -
                        2*rowSums(mean*f(p$V)), p$size(f))
    }
    d <- drop(f(cbind(q$x - x)))
    least <- 1e-12*drop(f(cbind(w))) + 1e-14*drop(f(cbind(abs(q$x - x))))
    v <- v + ifelse(abs(d) > least, d^2, 0)
    v[exact[[name]]] <- 0
    sqrt(v)
  }
  list(cell=one("cell", identity), line=one("line", B$of),
       group=one("group", function(x) L %*% x))
}
