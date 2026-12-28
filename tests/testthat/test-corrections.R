# Corrections of version 2.0.2, and rules that cases.csv does not reach.
# cases2.csv is shared by all ports: inputs and results of 97 calls, one value
# per line (k: earlier table, i: row, j: column).

saved <- local({
  d <- utils::read.csv(test_path("cases2.csv"),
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
    out <- startsWith(names(v), "out_")
    a <- v[!out & names(v) != "gls"]
    for (n in setdiff(names(a), c("ival", "sub", "history", "bounds")))
      a[[n]] <- as.vector(a[[n]])
    if ("gls" %in% names(v)) a$reports <- "gls"
    out <- v[out]
    names(out) <- sub("^out_", "", names(out))
    list(args=c(a, list(gras_tolerance=1e-12, gras_iterations=20000L)),
         out=out)
  })
})

near <- function(a, b, tol, text, size=1e-3) {
  a <- as.vector(a)
  b <- as.vector(b)
  expect_identical(is.na(a), is.na(b), info=text)
  k <- !is.na(b)
  if (any(k))
    expect_lte(max(abs(a - b)[k]), tol*max(abs(b[k]), size), label=text)
}

test_that("more saved cases are reproduced", {
  expect_length(saved, 97L)
  for (n in names(saved)) {
    s <- saved[[n]]
    # The first stage warns if the lines of a table differ by many orders.
    # There must be no other warning.
    f <- withCallingHandlers(do.call(igras, s$args), warning=function(w)
      if (grepl("differ in scale", conditionMessage(w), fixed=TRUE))
        invokeRestart("muffleWarning") else
        stop("unexpected warning: ", conditionMessage(w)))
    expect_identical(is.null(f$reconcile), startsWith(n, "version1"))
    for (m in names(s$out)) {
      text <- paste(n, m)
      p <- strsplit(m, "_")[[1L]]
      v <- s$out[[m]]
      if (m %in% c("x", "seed")) {
        w <- if (m == "x") f$x else f$x_seed
        near(w, v, 1e-9, text)
        # The same cells are zero, and very small cells are not lost.
        expect_true(all(abs(w - v) <= .01*abs(v)), label=text)
      } else {
        # The ends of the intervals are as exact as the standard errors.
        near(if (m %in% c("se", "lower", "upper")) f[[m]] else
             if (length(p) == 2L) f$reconcile[[p[1L]]][[p[2L]]] else
             f$reconcile[[m]], v, 1e-6, text,
             if (m %in% c("lower", "upper"))
               max(s$out$se, 1e-3, na.rm=TRUE) else 1e-3)
      }
    }
  }
})

test_that("gras() judges every line by its own total and free cells", {
  # A total that is missed by its own size gets a warning, by half of it none.
  x <- matrix(c(1000, -1000), 1L)
  expect_warning(gras(x, 1, c(1000, -1000), tolerance=.01), "misses its target")
  expect_warning(gras(t(x), c(1000, -1000), 1, tolerance=.01),
                 "misses its target")
  x[2L] <- -999.5
  expect_silent(gras(x, 1, c(1000, -999.5), tolerance=.01))
  # The warning names the line, here the first column.
  expect_warning(gras(matrix(c(1e-20, 2e-20), 1L), 3e-20, c(4e-21, 2.6e-20)),
                 "column 1 misses its target")
  # Fixed cells do not count in the tolerance of their row and column.
  x <- matrix(c(1e6, 3, 4, -1e6, 6, 5, 5.5, 7, 8), 3L, byrow=TRUE)
  r <- c(1e6 + 7.5, -1e6 + 11, 20.5)
  c <- c(6, 16, 17)
  fixed <- function(k) {
    b <- matrix(NA_real_, 9L, 2L)
    b[k, ] <- c(1e6, -1e6)
    b
  }
  g <- gras(x, r, c, tolerance=1e-6, bounds=fixed(c(1L, 4L)))
  expect_gte(g$iterations, 1)
  expect_lt(g$col_error, 2e-5)
  g <- gras(t(x), c, r, tolerance=1e-6, bounds=fixed(c(1L, 2L)))
  expect_gte(g$iterations, 1)
  expect_lt(g$row_error, 2e-5)
  # The errors of the rows and of the columns have their own names.
  x <- matrix(c(10, 30, 20, 40), 2L)
  r <- c(30.5, 69.5)
  c <- c(40.2, 59.8)
  g <- gras(x, r, c, tolerance=.05)
  expect_equal(c(g$row_error, g$col_error), c(.5, .2))
  g <- igras(r, c, x, impute=FALSE, gras_tolerance=.05)$gras
  expect_equal(c(g$row_error, g$col_error), c(.5, .2))
})

test_that("unusual inputs of the new arguments are used or explained", {
  x <- matrix(c(10, 20, 30, 40, 15, 25, 35, 5, 12, 22, 32, 42, 9, 19, 29, 39),
              4L)
  a <- list(b_row=1.1*rowSums(x), b_col=1.1*colSums(x), ival=x, se_row=1,
            se_col=1, history=list(x * c(.9, 1, 1.1, 1)))
  run <- function(...) {
    b <- list(...)
    a[names(b)] <- b
    do.call(igras, a)
  }
  stops <- function(text, ...) expect_error(run(...), text, fixed=TRUE)
  f <- run()
  # One row or one column is a vector. In a matrix with several rows and
  # columns the order of the cells would decide.
  expect_identical(run(b_row=matrix(a$b_row, 4L))$x, f$x)
  expect_identical(run(b_col=matrix(a$b_col, 1L))$x, f$x)
  stops("b_row must be a vector, not a matrix", b_row=matrix(a$b_row, 2L))
  stops("b_col must be a vector, not a matrix", b_col=matrix(a$b_col, 2L))
  stops("se_row must be a vector, not a matrix", se_row=matrix(1, 2L, 2L))
  stops("a_row must be a vector, not a matrix", a_row=matrix(rowSums(x), 2L),
        a_col=colSums(x))
  expect_error(igras(numeric(0), numeric(0), se_row=1, se_col=1),
               "b_row and b_col must not be empty")
  # Words count only in full.
  stops("reports must be", reports="hub")
  stops("conflict must be", conflict="rescal")
  for (z in list("Exact", "yes", NA, c(TRUE, FALSE)))
    stops("zero_diagonal must be", zero_diagonal=z)
  for (z in list("yes", NA, 2, c(TRUE, FALSE)))
    stops("update must be TRUE or FALSE", update=z)
  expect_identical(run(update=0, zero_diagonal=0)$x, f$x)
  # The squares of the standard errors have to be numbers.
  for (z in c(1e-100, 1e100)) expect_true(all(is.finite(run(se_row=z)$se)))
  for (z in c(1e-101, 1e101))
    stops("se_row must be 0 or between 1e-100 and 1e+100", se_row=z)
  for (z in c(-1e201, 1e201))
    stops("b_sub must be between -1e+200 and 1e+200", b_sub=z, se_sub=1,
          sub=matrix(1, 1L, 16L))
  # A very precise but wrong report cannot change an exact cell.
  fit <- igras(c(200, 200), c(200, 200), matrix(100, 2L, 2L),
               history=list(matrix(c(106, 94, 94, 106), 2L)),
               sub=matrix(c(1, 0, 0, 0), 2L, 4L, byrow=TRUE),
               b_sub=c(1e160, 100), se_sub=c(1e-100, 0), reports="gls")
  expect_equal(fit$x[1L, 1L], 100)
  expect_match(fit$reconcile$notes, "most of all for subtotal 1:", all=FALSE)
  # Here the trial table exceeds the range of the computer.
  tiny <- matrix(1e-106, 2L, 2L)
  expect_error(igras(rep(2e-106, 2L), rep(2e-106, 2L), tiny,
                     history=list(tiny), sub=c(1, 0, 0, 0),
                     b_sub=1e200, se_sub=0),
               "no table meets the exact totals, exact subtotals and bounds")
  # A zero row total fixes the other cell when one cell is at its bound.
  mask <- c(1, 0, 1, 1, 0, 1, 0, 0, 0, 0)
  fit <- igras(c(0, 200, 200, 0, 0), c(500, -100),
               cbind(rep(100, 5), c(-100, 100, 100, -100, -100)),
               history=list(cbind(c(105, 95, 105, 105, 95),
                                  c(-95, 105, 95, -95, -105))),
               se_row=c(4, 0, 4, 0, 0), sub=rbind(mask, mask, 1-mask),
               b_sub=c(412, 367, 65), se_sub=1e-12, reports="bounded")
  expect_equal(unname(fit$x), cbind(c(83.5, 100, 116.5, 100, 100),
                                    c(-83.5, 100, 83.5, -100, -100)),
               tolerance=1e-10)
  # A redundant exact subtotal must not cost the small block its digits.
  for (p in c(39, 40, 41, 48, 200)) {
    u <- 2^-p
    blocks <- kronecker(diag(c(1, u)), matrix(1, 2L, 2L))
    L <- diag(16L)[c(1L, 1L, 11L), ]
    L[1L, 11L] <- 1
    for (ix in list(1:3, c(3, 1, 2), c(1, 2, 3, 3))) {
      fit <- igras(rowSums(blocks), colSums(blocks), blocks,
                   history=list(blocks), sub=L[ix, ],
                   b_sub=1.125*c(1 + u, 1, u)[ix], se_sub=0,
                   level=matrix(.9, 1L, 1L))
      expect_equal(fit$x[1L, 1L], 1.125)
      expect_equal(fit$x[3L, 3L]/u, 1.125)
    }
  }
  # With update the known cells of data stay as they are in ival.
  known <- x
  known[2L, 3L] <- NA
  older <- list(ival=known, a_row=rowSums(x), a_col=colSums(x))
  whole <- do.call(run, older)
  kept <- do.call(run, c(older, update=TRUE))
  expect_identical(kept$x, whole$x)
  expect_identical(whole$data, whole$x)
  known[2L, 3L] <- whole$x[2L, 3L]
  expect_identical(kept$data, known)
  # The messages name the row or the column.
  none <- x
  none[3L, ] <- 0
  stops("row 3 has no free cell but a nonzero exact total", ival=none,
        history=list(none), se_row=c(1, 1, 0, 1))
  none <- x
  none[, 2L] <- 0
  stops("column 2 has no free cell but a nonzero exact total", ival=none,
        history=list(none), se_col=c(1, 0, 1, 1))
  stops("row 3 cannot reach the total", se_row=c(1, 1, 0, 1),
        b_row=a$b_row + (a$b_row[3L] + 1) * c(0, 0, -1, 1))
  stops("column 2 cannot reach the total", se_row=0, se_col=c(1, 0, 1, 1),
        b_col=a$b_col + (a$b_col[2L] + 1) * c(0, -1, 1, 0))
  none <- x
  none[2L, 4L] <- 0
  for (z in list(c(1, NA), c(NA, -1))) {
    limits <- matrix(NA_real_, 16L, 2L)
    limits[8L, ] <- z
    stops("bounds contradict the sign of a cell", ival=none,
          history=list(none), bounds=limits)
  }
  stops("need at least one earlier table", history=NULL, b_sub=30, se_sub=1,
        sub=matrix(rep(1:0, c(2L, 14L)), 1L))
})

test_that("rules of the manual that no saved call reaches", {
  x <- matrix(c(10, 20, 30, 40, 15, 25, 35, 5, 12, 22, 32, 42, 9, 19, 29, 39),
              4L)
  by <- c(.9, 1, 1.1, 1)
  a <- list(b_row=1.1*rowSums(x), b_col=1.1*colSums(x), ival=x, se_row=1,
            se_col=1, history=list(x * by))
  run <- function(...) {
    b <- list(...)
    a[names(b)] <- b
    do.call(igras, a)
  }
  stops <- function(text, ...) expect_error(run(...), text, fixed=TRUE)
  # Bounds of single cells, which are numbered row by row
  limits <- function(cells, low, high) {
    b <- matrix(NA_real_, 16L, 2L)
    b[cells, 1L] <- low
    b[cells, 2L] <- high
    b
  }
  # A bound of zero on the wrong side of a cell leaves no room for it.
  y <- x
  y[2L, 4L] <- -19
  signs <- list(b_row=1.1*rowSums(y), b_col=1.1*colSums(y), ival=y,
                history=list(y * by))
  free <- do.call(run, signs)$x
  signs$bounds <- limits(c(1L, 8L), c(0, NA), c(NA, 0))
  expect_equal(do.call(run, signs)$x, free, tolerance=1e-12)
  for (z in list(limits(8L, 0, NA), limits(1L, NA, 0))) {
    signs$bounds <- z
    expect_error(do.call(run, signs), "bounds contradict the sign of a cell")
  }
  # Without an earlier table the size of the update errors is unknown: a
  # subtotal or a bound that changes cells needs exact numbers.
  need <- "need at least one earlier table"
  two <- matrix(rep(1:0, c(2L, 14L)), 1L)
  stops(need, history=NULL, se_row=0, se_col=0, b_sub=30, se_sub=.5, sub=two)
  stops(need, history=NULL, se_row=.5, se_col=.5, b_sub=30, sub=two)
  stops(need, history=NULL, se_row=.5, se_col=.5, bounds=limits(1L, NA, 9))
  f <- run(history=NULL, se_row=0, se_col=0, b_sub=30, sub=two)
  expect_equal(sum(f$x[1L, 1:2]), 30)
  f <- run(history=NULL, se_row=.5, se_col=.5, bounds=limits(1L, NA, 90))
  expect_equal(f$reconcile$held, 0)
  # A complete row or column must have its older total.
  part <- x
  part[c(1L, 3L), 1:2] <- NA
  f <- run(ival=part, a_row=rowSums(x), a_col=colSums(x))
  expect_true(all(is.finite(f$x)))
  stops("a_row and a_col disagree with the known cells of ival", ival=part,
        a_row=rowSums(x) + c(0, 5, 0, 0), a_col=colSums(x) + c(0, 0, 5, 0))
  # The units of a table do not matter, also if the totals are rescaled.
  for (old in list(list(x * by), NULL)) {
    f <- lapply(c(1, 1e-3), function(k)
      run(b_row=k*a$b_row, b_col=1.02*k*a$b_col, ival=k*x, se_row=0, se_col=0,
          history=lapply(old, `*`, k), conflict="rescale")$x / k)
    expect_equal(f[[2L]], f[[1L]], tolerance=1e-12)
  }
  f <- lapply(c(1, 1e-3), function(k)
    run(b_row=k*a$b_row, b_col=1.02*k*a$b_col, ival=k*part, se_row=0, se_col=0,
        history=NULL, conflict="rescale")$x / k)
  expect_equal(f[[2L]], f[[1L]], tolerance=1e-6)
  # The balancing step ends at 1e-10, after at most 1000 sweeps, if nothing
  # else is said.
  turned <- function(...) run(b_row=colSums(x), b_col=rowSums(x), ...)$x
  f <- turned()
  expect_identical(turned(gras_tolerance=1e-10, gras_iterations=1000), f)
  expect_false(identical(turned(gras_tolerance=1e-6), f))
  # Cells of one sign cannot add up to zero or to a total of the other sign.
  only <- c(1, 1, 0, 1)
  stops("row 3 cannot reach the total 0 with", se_row=only,
        b_row=a$b_row + a$b_row[3L] * c(0, 0, -1, 1))
  y <- x * c(1, 1, -1, 1)
  b <- 1.1 * rowSums(y)
  stops("row 3 cannot reach the total 0.5 with", se_row=only, ival=y,
        history=list(y * by), b_row=replace(b, 3L, .5),
        b_col=1.1*colSums(y) + (.5 - b[3L]) / 4)
  # The notes count the updates and the cells at a limit.
  notes <- function(text, ...)
    expect_match(run(...)$reconcile$notes, text, fixed=TRUE, all=FALSE)
  notes("rest on 1 earlier update instead of 3")
  notes("rest on 2 earlier updates instead of 3",
        history=list(1.02 * x * by, x * by))
  # Three are enough, and a table of zeros has no errors to learn from.
  f <- run(history=list(x, 1.02 * x * by, x * by))$reconcile
  expect_equal(f$updates, 3)
  expect_false(any(grepl("instead of 3", f$notes, fixed=TRUE)))
  zero <- matrix(0, 2L, 2L)
  f <- igras(c(0, 0), c(0, 0), zero, history=list(zero))$reconcile
  expect_identical(f$phi, 0)
  expect_identical(f$notes,
                   "no earlier update can be judged: no standard errors")
  # The first column is called column 1.
  small <- matrix(c(1, 3, 2, 4), 2L)
  expect_error(igras(c(3, 3), c(-1, 7), small, history=list(small)),
               "column 1 cannot reach the total -1", fixed=TRUE)
  # Grand totals of zero have no sign to compare.
  same <- function(row, col, x)
    expect_error(igras(row, col, x, se_row=.1, se_col=.1, history=list(x)),
                 paste("the grand totals of the older table and of the new",
                       "totals must have the same sign"), fixed=TRUE)
  same(c(1, -1), c(2, -2), matrix(c(3, 1, -1, 2), 2L))
  same(c(2, 3), c(3, 2), matrix(c(3, 1, -1, -3), 2L))
  # Totals that differ by less than the tolerance of GRAS are not rescaled.
  rescaled <- function(gap)
    any(grepl("(rescaled to their mean)", fixed=TRUE,
              igras(c(4, 96), c(4, 96 + gap), matrix(c(NA, 3, 3, 93), 2L),
                    conflict="rescale")$reconcile$notes))
  expect_false(rescaled(5e-9))
  expect_true(rescaled(2e-8))
  notes("1 cell is at a limit", bounds=limits(1L, NA, 9))
  notes("2 cells are at a limit", bounds=limits(c(1L, 11L), NA, c(9, 31)))
})

test_that("very precise information: rules that no saved case can hold", {
  # A cell that exact totals determine can miss its limit only by rounding.
  # Then it is put there, and the total is missed by as much.
  cell <- function(low) igras(1, 1, matrix(1), se_row=0, bounds=cbind(low, NA))
  expect_equal(cell(1 + 5e-10)$x[1L], 1 + 5e-10, tolerance=1e-13)
  expect_error(cell(1 + 5e-7),
               "no table meets the exact totals, exact subtotals and bounds")
  # If no cell of the older table is known, the update before it tells the size
  # of the errors; without one it is unknown.
  before <- matrix(c(8, 12, 12, 8), 2L)
  blind <- function(...)
    igras(c(20, 20), c(20, 20), matrix(NA_real_, 2L, 2L), a_row=c(20, 20),
          a_col=c(20, 20), history=list(before, ...))$reconcile
  expect_equal(blind(matrix(10, 2L, 2L))$phi, .4)
  f <- blind()
  expect_true(is.na(f$phi))
  expect_match(f$notes, "phi is unknown", fixed=TRUE, all=FALSE)
  expect_error(igras(c(20, 20), c(20, 20), matrix(NA_real_, 2L, 2L),
                     a_row=c(20, 20), a_col=c(20, 20), history=list(before),
                     b_sub=12, se_sub=.1, sub=matrix(c(1, 0, 0, 0), 1L)),
               "need a known older cell or one more earlier table", fixed=TRUE)
  expect_match(blind(before)$notes,
               paste("an earlier table predicts the next one without error:",
                     "phi was set to its lower limit"), fixed=TRUE, all=FALSE)
  # The interval of a level next to 1 is finite.
  f <- igras(c(20, 20), c(20, 20), matrix(10, 2L, 2L), history=list(before),
             level=1 - 2^-53)
  expect_equal((f$upper - f$x) / f$se, matrix(-qnorm(2^-54), 2L, 2L))
})

test_that("a total that is lost in the rounding of larger ones is named", {
  x <- matrix(1e-3, 3L, 3L)
  x[1L, 1L] <- 1e13
  expect_error(igras(rowSums(x), colSums(x), x, se_row=1e-4, se_col=1e-4),
               "is lost in the rounding of much larger totals", fixed=TRUE)
})
