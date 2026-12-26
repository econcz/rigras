# Corrections of version 2.0.2, and rules that cases.csv does not reach.
# cases2.csv is shared by all ports: inputs and results of 61 calls, one value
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

near <- function(a, b, tol, text) {
  a <- as.vector(a)
  b <- as.vector(b)
  expect_identical(is.na(a), is.na(b), info=text)
  k <- !is.na(b)
  if (any(k))
    expect_lte(max(abs(a - b)[k]), tol*max(abs(b[k]), 1e-3), label=text)
}

test_that("more saved cases are reproduced", {
  expect_length(saved, 61L)
  for (n in names(saved)) {
    s <- saved[[n]]
    # The first stage warns if the lines of a table differ by many orders.
    f <- withCallingHandlers(do.call(igras, s$args), warning=function(w)
      if (grepl("differ in scale", conditionMessage(w), fixed=TRUE))
        invokeRestart("muffleWarning"))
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
        near(if (m %in% c("se", "lower", "upper")) f[[m]] else
             if (length(p) == 2L) f$reconcile[[p[1L]]][[p[2L]]] else
             f$reconcile[[m]], v, 1e-6, text)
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

test_that("a total that is lost in the rounding of larger ones is named", {
  x <- matrix(1e-3, 3L, 3L)
  x[1L, 1L] <- 1e13
  expect_error(igras(rowSums(x), colSums(x), x, se_row=1e-4, se_col=1e-4),
               "is lost in the rounding of much larger totals", fixed=TRUE)
})
