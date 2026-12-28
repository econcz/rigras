# Version 2.0: older totals, uncertain totals, subtotals, standard errors.
# cases.csv is shared by all ports: inputs and results of 28 calls, one value
# per line (k: earlier table, i: row, j: column).

saved <- local({
  d <- utils::read.csv(test_path("cases.csv"),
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
    a <- v[!out]
    flags <- c("gls", "rescale", "no_impute", "exact_diagonal",
               "tmpinvi_r1_alpha1")
    has <- flags %in% names(a)
    a <- a[setdiff(names(a), flags)]
    if (has[1L]) a$reports <- "gls"
    if (has[2L]) a$conflict <- "rescale"
    if (has[3L]) a$impute <- FALSE
    if (has[4L]) a$zero_diagonal <- "exact"
    if (has[5L]) a <- c(a, list(r=1, alpha=1))
    for (n in setdiff(names(a), c("ival", "sub", "history", "bounds")))
      if (is.matrix(a[[n]])) a[[n]] <- as.vector(a[[n]])
    out <- v[out]
    names(out) <- sub("^out_", "", names(out))
    list(args=c(a, list(gras_tolerance=1e-12, gras_iterations=20000L)),
         out=out)
  })
})

near <- function(a, b, tol=1e-9) {
  a <- as.vector(a)
  b <- as.vector(b)
  expect_identical(is.na(a), is.na(b))
  k <- !is.na(b)
  if (any(k)) expect_lte(max(abs(a - b)[k]), tol*max(abs(b[k]), 1e-3))
}

test_that("saved cases are reproduced", {
  for (n in names(saved)) {
    s <- saved[[n]]
    f <- do.call(igras, s$args)
    near(f$x, s$out$x)
    near(f$x_seed, s$out$seed)
    if (startsWith(n, "version1")) {
      expect_null(f$reconcile)
      next
    }
    expect_identical(as.vector(f$x) == 0, as.vector(s$out$x) == 0)
    for (m in c("se", "lower", "upper")) near(f[[m]], s$out[[m]])
    for (m in setdiff(names(s$out), c("x", "seed", "se", "lower", "upper"))) {
      p <- strsplit(m, "_")[[1L]]
      near(if (length(p) == 2L) f$reconcile[[p[1L]]][[p[2L]]] else
           f$reconcile[[m]], s$out[[m]], 1e-8)
    }
  }
})

test_that("calls without a new argument are those of version 1.0", {
  s <- saved$version1_tmpinvi$args
  f <- do.call(igras, s)
  expect_named(f, c("call", "x_seed", "x", "data", "fit", "gras", "full",
                    "model", "replaced", "sweeps", "converged", "check"))
  g <- do.call(igras, c(s, list(reports="gls", level=.5, doubt=TRUE)))
  expect_identical(g$x, f$x)
  expect_named(g, names(f))
})

test_that("rounding noise of the first stage is zero", {
  # Before, its sign decided whether this call was solved.
  s <- saved$version1_rounding_noise$args
  f <- do.call(igras, s)
  expect_identical(as.vector(f$x_seed) == 0, as.vector(s$ival) == 0)
  expect_identical(as.vector(f$x) == 0, as.vector(s$ival) == 0)
})

test_that("signs, zeros and exact information are kept", {
  for (n in c("negative_cells", "empty_lines", "zero_diagonal", "cell_limit")) {
    s <- saved[[n]]$args
    f <- do.call(igras, s)
    expect_identical(sign(f$x), sign(f$x_seed))
  }
  s <- saved$exact_subtotals$args
  f <- do.call(igras, s)
  near(rowSums(f$x), s$b_row, 1e-10)
  near(colSums(f$x), s$b_col, 1e-10)
  near(s$sub %*% as.vector(t(f$x)), s$b_sub, 1e-10)
  s <- saved$exact_totals$args
  f <- do.call(igras, c(s, saved$user_bounds$args[c("b_sub", "se_sub", "sub")]))
  near(rowSums(f$x), s$b_row, 1e-10)
  expect_equal(f$reconcile$rows$se, numeric(4))
})

test_that("small errors are kept beside large cells", {
  # Totals and subtotals known up to rounding, cells in the millions
  s <- saved$rounded_totals$args
  r <- do.call(igras, s)$reconcile
  for (m in c("rows", "cols", "subtotals"))
    expect_true(all(r[[m]]$se > .2 & r[[m]]$se < .3))
  # With exact totals the first two subtotals determine each other.
  s$se_row <- s$se_col <- NULL
  r <- do.call(igras, s)$reconcile
  expect_equal(c(r$rows$se, r$cols$se), numeric(9))
  near(r$subtotals$se, .29 / sqrt(c(2, 2, 1)), 1e-5)
})

test_that("earlier tables may predict the older one without error", {
  r <- do.call(igras, saved$exact_history$args)$reconcile
  expect_identical(c(r$a, r$b), c(0, 0))
  expect_match(r$notes, "phi was set to its lower limit", all=FALSE)
})

test_that("contradictions of exact information are found", {
  s <- saved$exact_subtotals$args
  s$sub[2, ] <- rep(0:1, c(15, 5))
  s$b_sub[2] <- 1.1 * s$b_row[4]
  expect_error(do.call(igras, s),
               paste("exact subtotal 2 contradicts the totals or the other",
                     "exact subtotals"))
  expect_error(igras(c(10, 20, 30), 61, matrix(c(9, 21, 29), 3), se_col=1,
                     history=matrix(c(8, 20, 30), 3),
                     bounds=cbind(NA, c(5, NA, NA))),
               "no table meets the exact totals, exact subtotals and bounds")
})

test_that("order of lines and units do not matter", {
  s <- saved$gross_error_huber$args
  f <- do.call(igras, s)
  p <- c(3, 1, 4, 2)
  q <- c(5, 2, 1, 4, 3)
  e <- s
  for (n in c("ival")) e[[n]] <- s[[n]][p, q]
  e$history <- lapply(s$history, function(x) x[p, q])
  for (n in c("b_row", "se_row", "a_row")) e[[n]] <- s[[n]][p]
  for (n in c("b_col", "se_col", "a_col")) e[[n]] <- s[[n]][q]
  e$sub <- s$sub[, as.vector(t(matrix(1:20, 4, 5, byrow=TRUE)[p, q]))]
  g <- do.call(igras, e)
  near(g$x, f$x[p, q])
  near(g$se, f$se[p, q])
  e <- s
  for (n in c("ival", "b_row", "b_col", "se_row", "se_col", "a_row", "a_col",
              "b_sub", "se_sub")) e[[n]] <- 1000*s[[n]]
  e$history <- lapply(s$history, `*`, 1000)
  g <- do.call(igras, e)
  near(g$x / 1000, f$x)
  near(g$se / 1000, f$se)
})

# Step 4 alone, for the errors phi*w of the update
step4 <- function(y, cov, phi, L, b, s, lo=rep(-Inf, 20), hi=rep(Inf, 20),
                  reports="gls") {
  om <- phi * abs(y)
  miss <- 1e-15 * drop(.sums(5L, 4L)$of(abs(y)))
  .subtotals(y, cov$totals$line + cov$update(om)$line, cov$errors(om, miss),
             L, b, s, lo, hi, reports, rep(1e-12, 20), rep(1e-6, 20),
             abs(b) + drop(L %*% abs(y)))
}

test_that("information never increases a standard error under one law", {
  # With a|x| + b x^2 and b = 0 the law of the standard errors is that of
  # the weights; then an additional subtotal cannot do harm.
  set.seed(4)
  B <- .sums(5L, 4L)
  for (k in 1:20) {
    z <- rexp(20) * sample(c(1, 1, 1, -1), 20, TRUE)
    b <- drop(B$of(z)) + rnorm(9, 0, .05)
    total <- .totals(z, b, rep(.05, 9), c(.01, .02), .1, "error", 1e-10, B)
    y <- as.vector(.update(matrix(z, 5), total$estimate[1:5],
                           total$estimate[6:9], 1e-12, 20000L))
    cov <- .covariance(abs(y), total, B)
    parts <- list(cov$update(.1*abs(y)), cov$totals)
    L <- matrix(as.numeric(runif(60) < .3), 3)
    L[, 1] <- 1
    se <- lapply(0:3, function(m) {
      M <- L[seq_len(m), , drop=FALSE]
      f <- step4(y, cov, .1, M, drop(M %*% y) + rnorm(m, 0, .1), rep(.1, m))
      .standard_errors(.sources(parts, M), M, f$K, f$s1, B, f$exact)
    })
    for (m in 1:3) {
      expect_true(all(se[[m+1]]$cell <= se[[m]]$cell + 1e-9))
      expect_true(all(se[[m+1]]$line <= se[[m]]$line + 1e-9))
    }
  }
})

test_that("huber weights solve their problem", {
  # A subtotal in the distance r from the table pulls with the force r/s^2,
  # but at most 1.345/s. The table must follow from these forces, also if
  # precise subtotals contradict each other.
  B <- .sums(5L, 4L)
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
    f <- step4(z, cov, .1, L, b, s, reports="huber")
    r <- (b - drop(L %*% f$x)) / s
    pull <- drop(crossprod(L, pmin(pmax(r, -1.345), 1.345) / s))
    near(f$x, z + parts[[1L]]$times(pull) + parts[[2L]]$times(pull), 1e-7)
    near(s^2 / f$s1, pmin(1, 1.345/abs(r)), 1e-7)
    expect_true(f$rounds > 1L || all(abs(r) < 1.346))
  }
})

test_that("limits give the nearest point", {
  B <- .sums(5L, 4L)
  none <- matrix(0, 0L, 20L)
  for (k in 1:30) {
    set.seed(k)
    z <- rexp(20) + .1
    b <- drop(B$of(z))
    total <- .totals(z, b, rep(.05, 9), c(.01, .02), .1, "error", 1e-10, B)
    cov <- .covariance(z, total, B)
    V <- cov$update(.1*z)$times(diag(20)) + cov$totals$times(diag(20))
    lo <- z - .1 * rexp(20) + .05
    hi <- z + .1 * rexp(20) + .05
    f <- step4(z, cov, .1, none, numeric(), numeric(), lo, hi)
    expect_true(all(f$x >= lo - 1e-9 & f$x <= hi + 1e-9))
    # x = z + V nu with nu > 0 at lower, < 0 at upper limits, 0 elsewhere
    nu <- solve(V, f$x - z)
    low <- f$x <= lo + 1e-9
    high <- f$x >= hi - 1e-9
    expect_true(any(low) || any(high))
    expect_lte(max(abs(nu[!low & !high]), 0), 1e-6*max(abs(nu)))
    expect_true(all(nu[low] > 0) && all(nu[high] < 0))
  }
  # Two cells of a column with an exact total cannot both become larger.
  total <- .totals(z, b, rep(0, 9), c(.01, .02), .1, "error", 1e-10, B)
  more <- z + c(1, 1, rep(-Inf, 18))
  more[3:5] <- z[3:5] - .1
  expect_error(step4(z, .covariance(z, total, B), .1, none, numeric(),
                     numeric(), more), "no table meets")
})

test_that("wrong inputs are explained", {
  s <- saved$gross_error_huber$args
  bad <- function(message, ...) {
    new <- list(...)
    a <- s
    for (n in names(new)) a[n] <- list(new[[n]])
    expect_error(do.call(igras, a), message, fixed=TRUE)
  }
  bad("subtotals need b_sub (values) and sub (cells)", sub=NULL)
  bad("need at least one earlier table", history=NULL, r=1, alpha=1)
  bad("inconsistent grand totals", se_row=0, se_col=0)
  bad("se_sub must not be negative", se_sub=-1)
  bad("one row per subtotal", sub=s$sub[, -1])
  bad("level must be a number between 0 and 1", level=95)
  bad("level must be a number between 0 and 1", level=c(.9, .95))
  expect_error(igras(c(1, 1), c(1, 1), matrix(1, 2L, 2L), impute=FALSE,
                     level=1.5), "level must be a number between 0 and 1")
  bad("history[[1]] must be a complete", history=list(s$history[[1]][-1, ]))
  bad("TMPinvi is not used here", alpha=1)
  bad("a_col must hold 5 finite numbers", a_col=NULL)
  bad("cannot be updated to the older totals", a_row=1.01*s$a_row)
  bad("must have the same sign", b_row=-s$b_row, b_col=-s$b_col)
  bad("must be complete", impute=FALSE)
  bad("bounds contradict the sign", bounds=c(NA, 0))
  bad("update=TRUE needs missing cells", ival=s$history[[3]], a_row=NULL,
      a_col=NULL, update=TRUE)
})

test_that("older totals are not needed for a complete table", {
  s <- saved$noisy_totals$args
  f <- do.call(igras, s)
  g <- do.call(igras, c(s, list(a_row=rowSums(s$ival), a_col=colSums(s$ival))))
  expect_identical(g$x, f$x)
  expect_error(do.call(igras, c(s, list(a_row=1.1*rowSums(s$ival),
                                        a_col=colSums(s$ival)))),
               "its sums differ")
})

test_that("a cell given by a total takes its sign from the total", {
  s <- saved$missing_cells$args
  s$b_row <- s$b_col <- s$se_row <- s$se_col <- NULL
  A <- s$history[[3]]
  A[2, 3] <- -A[2, 3]
  I <- A
  I[2, 3] <- NA
  f <- igras(rowSums(A), colSums(A), I, a_row=rowSums(A), a_col=colSums(A),
             history=s$history)
  near(f$x_seed, A, 1e-10)
})

test_that("the printed text is the same in all packages", {
  text <- capture.output(print(do.call(igras, saved$gross_error_huber$args)))
  expect_identical(trimws(text[1:4]), c(
    "iGRAS: older table completed with an earlier table",
    "Totals: reconciled, largest change 0.748 stated standard errors",
    paste("Subtotals: 3 (huber), largest change 13.3 stated standard errors,",
          "smallest weight 0.101"),
    paste("Learned from 3 earlier updates: tau 0.0602, 0.0147; phi 0.125;",
          "variance 0.0796|x| + 0.00529 x^2")))
})

test_that("printing shows the reconciliation and its notes", {
  s <- saved$one_earlier_table$args
  f <- do.call(igras, s)
  expect_output(print(f), "Learned from 1 earlier update")
  expect_output(print(f), "instead of 3")
  expect_output(print(summary(f)), "subtotals")
  dimnames(s$ival) <- list(letters[1:4], LETTERS[1:5])
  g <- do.call(igras, s)
  expect_identical(dimnames(g$x), dimnames(s$ival))
  expect_identical(rownames(g$reconcile$rows), letters[1:4])
})
