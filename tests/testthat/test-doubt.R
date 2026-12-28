# Version 2.1: doubt, reports="bounded", the message about subtotals that do
# not fit, and intervals of the cells cut at the known sign.
# cases3.csv is shared by all ports: inputs and results of 108 calls, one value
# per line (k: earlier table, i: row, j: column).

saved <- local({
  d <- utils::read.csv(test_path("cases3.csv"),
                       colClasses=c("character", "character", rep("integer", 3),
                                    "numeric"))
  table <- function(z) {
    m <- matrix(NA_real_, max(z$i), max(z$j))
    m[cbind(z$i, z$j)] <- z$value
    m
  }
  lapply(split(d, factor(d$case, unique(d$case))), function(z) {
    v <- lapply(split(z, z$name), function(y) if (y$name[1L] == "history")
      unname(lapply(split(y, y$k), table)) else table(y))
    result <- grepl("^(out|note)_", names(v))
    a <- v[!result & !names(v) %in% c("gls", "bounded")]
    for (n in setdiff(names(a), c("ival", "sub", "history", "bounds")))
      a[[n]] <- as.vector(a[[n]])
    for (n in intersect(names(v), c("gls", "bounded"))) a$reports <- n
    out <- v[result]
    names(out) <- sub("^out_", "", names(out))
    list(args=c(a, list(gras_tolerance=1e-12, gras_iterations=20000L)),
         out=out)
  })
})

near <- function(a, b, tol, text) {
  a <- as.vector(a)
  b <- as.vector(b)
  expect_identical(is.na(a), is.na(b), info=text)
  k <- !is.na(b)
  if (any(k))
    expect_lte(max(abs(a - b)[k]), tol*max(abs(b[k]), 1e-3), label=text)
}

# The numbers of the subtotals in the note with this text, 0 without a note. A
# note has to name a subtotal: there is no subtotal 0.
named <- function(f, text) {
  k <- grep(text, f$reconcile$notes, fixed=TRUE, value=TRUE)
  if (!length(k)) return(0)
  k <- sub("^.*(for subtotal |above 50%\\): )", "", k)
  k <- as.numeric(strsplit(sub(":.*$", "", k), ", ", fixed=TRUE)[[1L]])
  stopifnot(k > 0)
  k
}
far <- function(f) named(f, "disagree more than the standard errors allow")
doubtful <- function(f) named(f, "doubtful subtotals")
approximate <- function(f)
  any(grepl("too many subtotals depend on each other", f$reconcile$notes))

test_that("saved cases of version 2.1 are reproduced", {
  expect_length(saved, 108L)
  for (n in names(saved)) {
    s <- saved[[n]]
    f <- do.call(igras, s$args)
    near(f$x, s$out$x, 1e-9, paste(n, "x"))
    near(f$x_seed, s$out$seed, 1e-9, paste(n, "seed"))
    expect_identical(far(f), as.vector(s$out$note_far), info=n)
    expect_identical(doubtful(f), as.vector(s$out$note_doubtful), info=n)
    expect_identical(approximate(f), s$out$note_approximate[1L] == 1, info=n)
    for (m in setdiff(names(s$out), c("x", "seed", "note_far", "note_doubtful",
                                      "note_approximate"))) {
      part <- sub("_.*$", "", m)
      near(if (m %in% c("se", "lower", "upper")) f[[m]] else
           if (part %in% c("rows", "cols", "subtotals"))
             f$reconcile[[part]][[sub("^[a-z]*_", "", m)]] else
             f$reconcile[[m]], s$out[[m]], 1e-6, paste(n, m))
    }
  }
})

# A 4 x 4 table of 100, one earlier table, and the sum of a block of 2 x 2
# cells reported once or several times with the standard error se
hand <- local({
  A <- matrix(100, 4L, 4L)
  P <- outer(c(1, -1, 1, -1), c(1, -1, -1, 1)) +
    outer(c(1, 1, -1, -1), c(1, 1, -1, -1))
  block <- as.numeric(seq_len(16L) %in% c(1, 2, 5, 6))
  function(value, se=4, ...)
    igras(rep(400, 4L), rep(400, 4L), A, history=list(A + 6*P),
          sub=matrix(block, length(value), 16L, byrow=TRUE), b_sub=value,
          se_sub=se, ...)
})

test_that("doubt is the average of its explanations", {
  # The variances of the sum, before the subtotal is used: that of the
  # weights from a precise report, that of the errors from a useless one
  z <- hand(401, 1, reports="gls")$reconcile$subtotals$estimate - 400
  g <- z / (1 - z)
  wide <- hand(401, 1e7)$reconcile$subtotals$se^2
  by_hand <- function(value, se, share) {
    n <- length(value)
    d <- value - 400
    # Variances of the errors of wrong figures: usually a difference of ten
    # standard errors, beyond that the whole distance
    h <- 1 / mean(1/se^2)
    far <- pmax(0, d^2 - 100 * (g + se^2))
    wrong <- 99 * (g + h) + far
    jump <- 99 * (g + h) + max(far)
    # Prior odds. Reports that are more than ten times less precise than the
    # table say little about it.
    odds <- rep(share / (1 - share), c(n, 1L))
    odds[n + 1L] <- odds[n + 1L] * min(1, 10 * sqrt(g / h))^4
    flags <- as.matrix(expand.grid(rep(list(0:1), n + 1L)))
    # Table and report of the same sum are never both wrong.
    flags <- flags[flags[, n + 1L] == 0 | !rowSums(flags[, 1:n, drop=FALSE]), ]
    all <- apply(flags, 1L, function(f) {
      v <- se^2 + wrong * f[1:n]
      more <- jump * f[n + 1L]
      S <- g + more + diag(v, n)
      K <- (g + more) * colSums(solve(S))
      c(sum(log(odds[f == 1])) -
          (determinant(S)$modulus + sum(d * solve(S, d))) / 2,
        sum(K * d), (1 - sum(K))^2 * (wide + more) + sum(K^2 * v))
    })
    w <- exp(all[1L, ] - max(all[1L, ]))
    w <- w / sum(w)
    mean <- sum(w * all[2L, ])
    list(p=colSums(w * flags), mean=400 + mean,
         var=sum(w * (all[3L, ] + all[2L, ]^2)) - mean^2)
  }
  for (value in list(410, 420, 430, 440, 460, 500, c(430, 430), c(440, 440),
                     c(440, 400), c(440, 360), c(420, 430, 460), 1e4,
                     c(4e5, 403), c(403, 4e4, 398), c(700, 1000)))
    for (se in list(4, 1, c(2, 5, 9)[seq_along(value)], 150, 1e3,
                    c(1e5, 4, 2)[seq_along(value)],
                    c(100, 1, 1)[seq_along(value)]))
      for (share in list(c(.02, .02), c(.2, .2), c(.05, .3))) {
        se <- rep_len(se, length(value))
        h <- by_hand(value, se, share)
        f <- hand(value, se, doubt=share)$reconcile$subtotals
        old <- hand(value, se)$reconcile$subtotals
        text <- paste(c(value, se, share), collapse=" ")
        # The table is that of the choice, only the errors change.
        expect_identical(f$estimate, old$estimate, info=text)
        # Every cell keeps 1/10,000 of its size, so the sum is at most
        # 800 - 4*0.01.
        mean <- min(h$mean, 799.96)
        near(f$se, sqrt(h$var + (mean - old$estimate)^2), 1e-9, text)
        near(f$p_report, h$p[seq_along(value)], 1e-9, text)
        near(f$p_table, rep(h$p[length(value) + 1L], length(value)), 1e-9, text)
      }
})

test_that("doubt changes only the standard errors", {
  s <- saved$gross$args
  f <- do.call(igras, s)
  s$doubt <- NULL
  g <- do.call(igras, s)
  expect_identical(f$x, g$x)
  expect_null(g$reconcile$doubt)
  expect_null(g$reconcile$subtotals$p_report)
  expect_identical(f$reconcile$doubt, c(.02, .02))
  expect_identical(f$reconcile$subtotals[c("estimate", "change", "weight")],
                   g$reconcile$subtotals[c("estimate", "change", "weight")])
  # TRUE, one share and two shares
  same <- function(...) {
    a <- c(s, list(...))
    do.call(igras, a)[c("x", "se", "lower", "upper")]
  }
  f <- f[c("x", "se", "lower", "upper")]
  expect_identical(same(doubt=TRUE), f)
  expect_identical(same(doubt=.02), f)
  expect_identical(same(doubt=c(.02, .02)), f)
  expect_identical(same(doubt=FALSE), same())
  expect_identical(same(doubt=0), same(doubt=c(0, 0)))
})

test_that("a prior share of zero rules an explanation out", {
  f <- hand(500, doubt=c(.05, 0))$reconcile$subtotals
  expect_identical(f$p_table, 0)
  expect_gt(f$p_report, .99)
  f <- hand(500, doubt=c(0, .05))$reconcile$subtotals
  expect_identical(f$p_report, 0)
  expect_gt(f$p_table, .99)
  # Both zero: the option is off.
  expect_identical(hand(500, doubt=c(0, 0))[-1L], hand(500)[-1L])
})

test_that("wrong values of doubt and reports are explained", {
  s <- saved$usual$args
  for (v in list(NA, "yes", c(TRUE, FALSE), -.1, .51, c(.1, .1, .1), numeric(),
                 list(.1), c(.1, NA), Inf)) {
    s$doubt <- v
    expect_error(do.call(igras, s),
                 "TRUE, FALSE, or one or two numbers from 0 to 0.5", fixed=TRUE)
  }
  s$doubt <- NULL
  s$reports <- "best"
  expect_error(do.call(igras, s),
               "reports must be \"huber\", \"gls\" or \"bounded\"", fixed=TRUE)
  expect_error(hand(rep(410, 11L), doubt=TRUE),
               "more than 10 subtotals report the same sum", fixed=TRUE)
  expect_silent(hand(rep(410, 10L), doubt=TRUE))
  # ... also beside the reports of other sums
  s <- saved$usual$args
  k <- c(rep(1L, 11L), 2:3)
  s$sub <- s$sub[k, ]
  s$b_sub <- s$b_sub[k]
  s$se_sub <- s$se_sub[k]
  expect_error(do.call(igras, s),
               "more than 10 subtotals report the same sum", fixed=TRUE)
  # The largest share that is allowed
  expect_identical(hand(410, doubt=.5)$reconcile$doubt, c(.5, .5))
  # Without an uncertain subtotal there is nothing to doubt.
  for (n in c("no_subtotal", "only_exact")) {
    s <- saved[[n]]$args
    s$doubt <- c(.05, 0)
    f <- do.call(igras, s)$reconcile
    expect_match(f$notes, "nothing was changed", all=FALSE, info=n)
    expect_identical(f$doubt, c(.05, 0), info=n)
  }
})

test_that("a wrong unit does not make other figures doubtful", {
  for (method in c("huber", "gls", "bounded")) {
    right <- hand(403, reports=method, doubt=TRUE)$reconcile$subtotals
    for (u in c(10, 100, 1e3, 1e6, 1e12)) {
      f <- hand(c(400*u, 403), reports=method, doubt=TRUE)$reconcile$subtotals
      text <- paste(method, u)
      expect_gt(f$p_report[1L], .97)
      expect_lt(f$p_report[2L], .005)
      expect_lt(f$p_table[1L], .005)
      if (method == "huber") expect_lt(f$se[1L], 1.6*right$se)
    }
  }
  # Alone it can be the report or the table, and the error has its size.
  for (value in c(1e4, 1e8, 1e18, 1e92)) {
    f <- hand(value, doubt=TRUE)$reconcile$subtotals
    near(c(f$p_report, f$p_table), c(.5, .5), 1e-3, value)
    near(f$se/value, .5, .05, value)
  }
  A <- matrix(100, 3L, 3L)
  old <- A
  old[1:2, 1:2] <- c(108, 92, 92, 108)
  f <- function(value, se, ...)
    igras(rep(300, 3L), rep(300, 3L), A, history=list(old),
          sub=diag(9L)[c(1L, 5L), ], b_sub=value, se_sub=se, ...)
  # So far away that no digit of the other figures is left
  expect_error(f(c(1e16, 104), c(1, 0), reports="gls"),
               paste("subtotal 1 is too far from the table to be used: check",
                     "its value and its unit"), fixed=TRUE)
  expect_error(f(c(1e140, 104), c(2, 0), doubt=TRUE),
               paste("doubt: subtotal 1 is too far from the table, check its",
                     "value and its unit"), fixed=TRUE)
  expect_equal(f(c(1e140, 104), c(2, 0))$x[2L, 2L], 104)
})

# Two sums of four cells whose errors do not depend on each other. u: unit of
# all figures, k: the subtotals that are used
two <- function(b, u=1, se=4, k=1:2) {
  A <- matrix(100, 4L, 4L)
  old <- A
  old[1:2, 1:2] <- c(108, 92, 92, 108)
  sub <- matrix(0, 2L, 16L)
  sub[1L, c(1, 2, 5, 6)] <- 1
  sub[2L, c(2, 3, 6, 7)] <- 1
  igras(rep(400*u, 4L), rep(400*u, 4L), A*u, history=list(old*u),
        sub=sub[k, , drop=FALSE], b_sub=(c(b, 403)*u)[k],
        se_sub=(c(se, 4)*u)[k], doubt=TRUE)$reconcile$subtotals
}

test_that("a wrong figure of any size does not reach the others", {
  alone <- two(0, k=2L)
  # If the table is wrong in the first sum, its cells move to their limits. The
  # second sum is 400 there, and 401.5 with its own report.
  right <- c(401.5, sqrt(alone$se^2 + 1.5^2), alone$p_report, alone$p_table)
  for (u in c(1, 1e-6)) for (p in c(4, 6, 9, 12:24, 40, 60)) {
    s <- two(10^p, u)[2L, ]
    near(c(s$estimate/u, s$se/u, s$p_report, s$p_table)/right, rep(1, 4L),
         1e-6, paste("another sum", u, p))
  }
  # A report of a sum that an exact subtotal determines
  A <- matrix(c(10, 23, 37, 41, 12, 29, 17, 31, 13), 3L)
  old <- A * c(1.1, .9, 1, .95, 1.05, 1.1, 1, .9, 1.05)
  known <- function(b, k=1:3) {
    one <- c(1, 1, 0, 1, 1, 0, 0, 0, 0)
    s <- igras(rowSums(A), colSums(A), old, history=list(old),
               sub=rbind(one, one, c(0, 1, 1, 0, 1, 1, 0, 0, 0))[k, ],
               b_sub=c(86, b, 104)[k], se_sub=c(0, 2, 3)[k],
               doubt=TRUE)$reconcile$subtotals
    s <- s[length(k), ]
    c(s$se, s$p_report, s$p_table)
  }
  for (p in c(4, 6, 9, 12:20, 40, 60))
    near(known(10^p)/known(0, c(1, 3)), rep(1, 3L), 1e-6,
         paste("a sum that is known", p))
  # Where the numbers would leave the range of the computer, the call stops.
  expect_error(two(1e115, 1e-20),
               paste("doubt: subtotal 1 is too far from the table, check its",
                     "value and its unit"), fixed=TRUE)
  expect_error(two(440, 1e-20, se=1e115),
               paste("doubt: the standard error of subtotal 1 is too large for",
                     "the table, check its value and its unit"), fixed=TRUE)
})

test_that("the unit of the figures does not matter", {
  right <- two(440)
  for (u in c(1e-90, 1e-80, 1e77, 1e90)) {
    s <- two(440, u)
    for (n in c("estimate", "se"))
      near(s[[n]]/u, right[[n]], 1e-9, paste(n, u))
    for (n in c("p_report", "p_table"))
      near(s[[n]], right[[n]], 1e-9, paste(n, u))
  }
})

test_that("exact subtotals of very different size are all met", {
  # The first one is the sum of two others, and the last two are the same.
  small <- 1e-13
  change <- matrix(c(1.05, .95, .95, 1.05), 2L)
  x <- matrix(0, 4L, 4L)
  x[1:2, 1:2] <- 100
  x[3:4, 3:4] <- small
  old <- x
  old[1:2, 1:2] <- 100*change
  old[3:4, 3:4] <- small*change
  sub <- matrix(0, 4L, 16L)
  sub[1L, c(1, 11)] <- 1
  sub[2L, 1L] <- 1
  sub[3:4, 11L] <- 1
  y <- igras(rowSums(x), colSums(x), x, history=list(old), sub=sub,
             b_sub=c(103 + 1.02*small, 103, 1.02*small, 1.02*small),
             se_sub=rep(0, 4L))$x
  near(y[1:2, 1:2], c(103, 97, 97, 103), 1e-9, "large cells")
  near(y[3:4, 3:4]/small, c(1.02, .98, .98, 1.02), 1e-9, "small cells")
})

test_that("an exact subtotal has no standard error", {
  # Far away from the table only rounding would be left of it.
  A <- matrix(100, 3L, 3L)
  turn <- c(0, 0, 0, -12, 12, -12, 12, -12, 12)
  sub <- rbind(c(1, 1, 1, 0, 0, 0, 0, 0, 0), c(0, 0, 0, 0, 0, 0, 0, 1, 0))
  for (p in c(0, 6, 14, 20)) {
    s <- igras(rep(300, 3L), rep(300, 3L), A, se_row=20, se_col=20,
               history=list(A + turn, A - turn, A + turn, A - turn),
               sub=sub, b_sub=c(300*10^p, 100), se_sub=c(10, 0),
               doubt=TRUE)$reconcile$subtotals
    expect_identical(s$se[2L], 0)
    near(s$estimate[2L], 100, 1e-9, paste("exact", p))
  }
})

test_that("a report that says little changes little", {
  alone <- hand(410, 1e7)$reconcile$subtotals$se
  for (se in c(1e3, 1e5, 1e9)) for (value in c(300, 410, 1000)) {
    f <- hand(value, se, doubt=TRUE)$reconcile$subtotals
    text <- paste(value, se)
    expect_lt(f$p_table, 1e-6)
    near(f$se, alone, 1e-3, text)
  }
})

test_that("bounded weights solve their problem", {
  # The force of a subtotal is at most min(1.345, 1.96 s sqrt(h))/s, where h
  # is its own element of the inverse of all variances.
  B <- .sums(5L, 4L)
  smaller <- 0
  for (k in 1:40) {
    set.seed(k)
    z <- rexp(20)
    total <- .totals(z, drop(B$of(z)), rep(.05, 9), c(.01, .02), .1, "error",
                     1e-10, B)
    cov <- .covariance(z, total, B)
    parts <- list(cov$update(.1*z), cov$totals)
    L <- matrix(as.numeric(runif(160) < .4), 8)
    size <- drop(L %*% z)
    b <- size * sample(c(.5, 1, 1.02, 1.6), 8, TRUE)
    s <- 10^-runif(8, 1, 3) * size
    G <- L %*% (parts[[1L]]$times(t(L)) + parts[[2L]]$times(t(L)))
    limit <- pmin(1.345, 1.96 * s * sqrt(diag(solve(G + diag(s^2)))))
    smaller <- smaller + sum(limit < 1.344)
    om <- .1 * z
    f <- .subtotals(z, cov$totals$line + cov$update(om)$line,
                    cov$errors(om, 1e-15*drop(B$of(z))), L, b, s,
                    rep(-Inf, 20), rep(Inf, 20), "bounded", rep(1e-12, 20),
                    rep(1e-6, 20), b + size)
    r <- (b - drop(L %*% f$x)) / s
    pull <- drop(crossprod(L, pmin(pmax(r, -limit), limit) / s))
    near(f$x, z + parts[[1L]]$times(pull) + parts[[2L]]$times(pull), 1e-7, "x")
    near(s^2 / f$s1, pmin(1, limit/abs(r)), 1e-7, "weight")
  }
  expect_gt(smaller, 40)
})

test_that("the message comes at its limit and names the subtotal", {
  # One subtotal: the limit is d^2/(g + s^2) = 3.84.
  z <- hand(401, 1, reports="gls")$reconcile$subtotals$estimate - 400
  edge <- sqrt(3.84 * (z/(1 - z) + 16))
  expect_identical(far(hand(400 + .999*edge)), 0)
  expect_identical(far(hand(400 + 1.001*edge)), 1)
  expect_identical(far(hand(400 - 1.001*edge)), 1)
  for (v in c("huber", "gls", "bounded"))
    expect_identical(far(hand(c(400, 480), reports=v)), 2)
  # An exact subtotal counts, too.
  expect_identical(far(hand(400 + 1.001*sqrt(3.84*z/(1 - z)), 0)), 1)
})

test_that("intervals of the cells do not cross a known sign", {
  # A table that changed a lot since the earlier one has wide intervals.
  x <- rbind(c(20, 90, -40), c(10, -45, 100), c(-4, 12, 15))
  change <- rbind(c(.4, 1.6, 1.5), c(1.9, .5, .7), c(1.8, .6, 1.7))
  f <- igras(1.1*rowSums(x), 1.1*colSums(x), x, history=list(change*x),
             level=.9)
  wide <- qnorm(.95) * f$se
  up <- f$x > 0
  expect_true(any(f$x < wide & up) && any(-f$x < wide & !up) &&
                any(abs(f$x) > wide))
  expect_equal(f$lower[up], pmax(f$x - wide, 0)[up], tolerance=1e-12)
  expect_equal(f$upper[up], (f$x + wide)[up], tolerance=1e-12)
  expect_equal(f$lower[!up], (f$x - wide)[!up], tolerance=1e-12)
  expect_equal(f$upper[!up], pmin(f$x + wide, 0)[!up], tolerance=1e-12)
  # Totals and subtotals can be of either sign.
  expect_equal(f$reconcile$rows$upper - f$reconcile$rows$estimate,
               f$reconcile$rows$estimate - f$reconcile$rows$lower)
  # The bounds of the user hold as well (row by row, one pair for each cell).
  bounds <- cbind(as.vector(t(f$x - .5*wide)), as.vector(t(f$x + .7*wide)))
  g <- igras(1.1*rowSums(x), 1.1*colSums(x), x, history=list(change*x),
             level=.9, bounds=bounds)
  expect_equal(g$x, f$x, tolerance=1e-9)
  expect_equal(g$lower, pmax(f$lower, f$x - .5*wide), tolerance=1e-9)
  expect_equal(g$upper, pmin(f$upper, f$x + .7*wide), tolerance=1e-9)
})

test_that("the printed text shows the doubt", {
  text <- trimws(capture.output(print(hand(440, doubt=TRUE))))
  expect_identical(text[4L], paste(
    "Doubt: prior shares 0.02, 0.02; largest probability of a wrong report",
    "0.485, of a wrong sum of the table 0.485"))
  expect_false(any(grepl("^Doubt", trimws(capture.output(print(hand(440)))))))
  expect_match(text, "doubtful subtotals", all=FALSE)
})
