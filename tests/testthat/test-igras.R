check_table <- function(g, r, c, expected) {
  dr <- abs(rowSums(g$x) - r)
  dc <- abs(colSums(g$x) - c)
  # No fixed cell in these examples exceeds its targets or free cells.
  cells <- abs(g$x)
  gap <- max(dr / pmax(1, abs(r), apply(cells, 1, max)),
             dc / pmax(1, abs(c), apply(cells, 2, max)))
  expect_true(g$converged)
  expect_lte(gap, 1e-12)
  expect_lt(max(abs(g$x - expected)), 1e-10)
  expect_equal(c(g$error, g$row_error, g$col_error), c(gap, max(dr), max(dc)))
  c(cell=max(abs(g$x - expected)), margin=max(dr, dc), scaled=gap)
}

test_that("signed, nonnegative and transposed reference tables balance", {
  a <- rbind(c(4,-1,3), c(1,-5,-2))
  x <- rbind(c(8,-.25,6), c(.5,-5,-4))
  cases <- list(
    list(a, c(13.75,-8.5), c(8.5,-5.25,2), x),
    list(rbind(c(4,-1,3), c(1,5,-2)), c(13.75,1.5), c(8.5,4.75,2),
         rbind(c(8,-.25,6), c(.5,5,-4))),
    list(rbind(c(1,0,2), c(3,4,0)), c(4,15), c(5,12,2),
         rbind(c(2,0,2), c(3,12,0))),
    list(t(a), c(8.5,-5.25,2), c(13.75,-8.5), t(x)))
  gaps <- vapply(cases, function(z) {
    before <- z[[1]] + 0
    g <- gras(z[[1]], z[[2]], z[[3]], 1e-12)
    expect_identical(before, z[[1]])
    expect_equal(gras(z[[4]], z[[2]], z[[3]])$iterations, 0)
    check_table(g, z[[2]], z[[3]], z[[4]])
  }, numeric(3))
  cat("Standalone max cell, margin, scaled:", apply(gaps, 1, max), "\n")
})

test_that("fixed cells, exact diagonal, zero and extreme targets", {
  b <- matrix(NA, 6, 2)
  b[3,] <- 5
  g <- gras(matrix(1,2,3), c(9,5), c(3,3,8), 1e-12, bounds=b)
  check_table(g, c(9,5), c(3,3,8), rbind(c(2,2,5), c(1,1,3)))
  g <- gras(matrix(1:4,2), c(4,6), c(6,4), zero_diagonal="exact")
  check_table(g, c(4,6), c(6,4), matrix(c(0,6,4,0),2))
  g <- gras(matrix(c(1,-3,-2,4),2), c(0,0), c(0,0), 1e-12)
  check_table(g, c(0,0), c(0,0), matrix(c(1,-1,-1,1),2)*24^.25)
  g <- gras(matrix(c(1e200,-1e200),1), -1.5e200, c(5e199,-2e200))
  expect_equal(as.vector(g$x)/1e200, c(.5,-2))
})

test_that(paste("signed margins retain small cells and fixed offsets",
                "under cancellation"), {
  for (L in c(2^55, 2^200)) {
    a <- rbind(c(L, 5, -L), c(-L, -5, L))
    b <- c(L, NA, -L, -L, NA, L)
    g <- gras(a, c(8, -8), rep(0, 3), bounds=cbind(b, b))
    expect_equal(c(g$iterations, g$seed_error), c(1, .375))
    expect_lte(g$error, 1e-12)
    expect_equal(g$x[,2], c(8, -8), tolerance=1e-14)
    a[,2] <- c(1, -1)
    b <- c(L, NA, -L, NA, -L, NA, L, NA)
    g <- gras(cbind(a, c(-.5, .5)), c(-.5, .5), rep(0, 4), bounds=cbind(b, b))
    expect_equal(c(g$iterations, g$seed_error), c(1, 1))
    expect_equal(g$x[,c(2, 4)], rbind(c(.5, -1), c(-.5, 1)), tolerance=1e-14)
    expect_equal(gras(t(a), rep(0, 3), c(1, -1))$iterations, 0)
    g <- gras(rbind(c(L, 1, -1)), L, c(L, 1, -1),
              bounds=list(c(L, L), c(1, 1), c(NA, NA)))
    expect_equal(g$iterations, 0)
    g <- gras(rbind(c(L, 1)), L, c(L, 1))
    expect_true(g$row_error == 1 && g$error == 1/L)
  }
  expect_error(gras(rbind(c(2^55, 1)), 2^55, c(2^55, 1), 2^-60), "grand totals")
})

test_that("exact projections survive a full sweep and intermediate overflow", {
  for (ab in list(c(150000, 300000), c(524288, 2^20 - 2^-33))) {
    b <- c(ab[2], -ab[2])
    g <- gras(matrix(c(ab[1], -ab[1])), b, 0, iterations=1)
    expect_true(g$iterations == 1 && g$error == 0)
    expect_identical(g$x, matrix(b))
  }
  # Three positive cells overflow before subtracting the negative cells.
  v <- 3 * 2^1021
  x <- c(v, v, v, -v, -v)
  for (a in list(x, rev(x))) {
    expect_equal(gras(rbind(a), v, a)$iterations, 0)
    g <- gras(rbind(a), v/2, a/2, iterations=1)
    expect_identical(as.vector(g$x), a/2)
  }
  # A finite answer can require a multiplier of 2^1025.
  tiny <- 2^-1023
  g <- gras(matrix(tiny, 2, 2), c(8,8), c(8,8), iterations=1)
  expect_identical(g$x, matrix(4, 2, 2))
  g <- gras(matrix(-4, 2, 2), rep(-2*tiny,2), rep(-2*tiny,2), iterations=1)
  expect_identical(g$x, matrix(-tiny, 2, 2))
  # A redundant 1/4 multiplier would erase the smallest positive cell.
  t <- 2^-1074
  g <- gras(rbind(c(4,t,-t,0), c(0,0,0,1), c(0,0,0,2)),
            c(1,2,3), c(1,t,-t,5), iterations=1)
  expect_identical(g$x, rbind(c(1,t,-t,0), c(0,0,0,2), c(0,0,0,3)))
})

test_that("shared zero margins and forced subnormals balance exactly", {
  a <- rbind(c(300000,-1200000), c(-600000,0))
  b <- c(0,-600000)
  for (seed in list(a, t(a))) {
    # Below the spacing of the cells only the exact table passes.
    g <- gras(seed, b, b, 1e-17)
    expect_equal(g$error, 0)
    expect_identical(g$x, rbind(c(600000,-600000), c(-600000,0)))
    expect_equal(gras(seed, b, b)$x, g$x, tolerance=1e-9)
  }
  expect_equal(gras(a, b, b, 1e-17, iterations=1)$iterations, 1)
  g <- gras(rbind(c(74954.5,74954.5,-599636), c(74954,74954,-599632)),
            c(0,0), c(299817,299817,-599634), iterations=1)
  expect_identical(g$x, rbind(c(149909,149909,-299818),
                              c(149908,149908,-299816)))
  t <- 2^-1074
  for (s in c(t,-t)) {
    g <- gras(rbind(c(4*sign(s),s), c(s,0)), c(2*s,s), c(2*s,s), iterations=1)
    expect_identical(g$x, rbind(c(s,s), c(s,0)))
  }
  g <- gras(rbind(c(4,t,-t),c(0,-t,t)), c(1,0), c(1,0,0), iterations=1)
  expect_identical(g$x, rbind(c(1,t,-t), c(0,-t,t)))
})

test_that("tolerance is relative to the free cells of a margin", {
  a <- rbind(c(.5,-.5), c(.5,14))
  scales <- c(1, 2^21, 2^25, -2^21)
  runs <- lapply(scales, function(s) gras(s*a, c(0,8*s), c(2*s,6*s)))
  for (i in seq_along(scales)) {
    expect_equal(runs[[i]]$x / scales[i], rbind(c(1,-1), c(1,7)),
                 tolerance=1e-9)
    expect_lte(runs[[i]]$error, 1e-10)
    expect_equal(runs[[i]]$iterations, runs[[1]]$iterations)
  }
  expect_identical(runs[[2]]$x / 2^21, runs[[3]]$x / 2^25)
  # Fixed cells are constants and do not loosen the test.
  big <- 2^40
  g <- gras(matrix(c(big,5,-big), 1), 8, c(big,8,-big),
            bounds=rbind(c(big,big), c(NA,NA), c(-big,-big)))
  expect_true(g$iterations == 1 && g$seed_error == .375 && g$x[1,2] == 8)
})

test_that("strict tolerance decisions precede diagnostic rounding", {
  t <- 2^-33
  x <- t + 2^-85
  b <- 3 * 2^-87
  g <- gras(matrix(x), b, b, t)
  expect_true(g$seed_error == t && g$iterations == 1 && g$error == 0)
  expect_error(gras(matrix(x), x, b, t), "grand totals")
  expect_error(gras(matrix(x), b, b, t, bounds=c(x, x)), "empty support")
  expect_equal(gras(matrix(-3.5), -5, -5, .3)$iterations, 1)
  expect_equal(gras(matrix(5.5), 5, 5, .1)$iterations, 0)
  t <- 2^-46
  a <- 65 * (1+t)
  expect_equal(gras(matrix(c(a, -a)), c(65, -65), 0, t)$iterations, 0)
})

test_that("invalid, infeasible and exhausted requests fail explicitly", {
  expect_error(gras(matrix(NA_real_), 1, 1), "complete")
  expect_error(gras(matrix(Inf), 1, 1), "finite")
  expect_error(gras(matrix(1), 1, 2), "totals")
  expect_error(gras(matrix(1), 1:2, 3), "matrix")
  expect_error(gras(matrix(1e-14), 0, 0), "signs")
  expect_error(gras(matrix(-1), 1, 1), "signs")
  expect_error(gras(matrix(0), 1, 1), "support")
  expect_error(gras(matrix(1), 2, 2, bounds=c(0,1)), "violates")
  expect_error(gras(matrix(1), 2, 2, tolerance=0), "tolerance")
  expect_error(gras(matrix(1), 2, 2, iterations=1.5), "iterations")
  expect_error(gras(rbind(c(1,0,2), c(3,4,0)), c(4,15), c(5,12,2),
                    iterations=1), "in 1 sweeps at tolerance 1e-10")
})

test_that("two missing cells, signed seed and update", {
  v <- rbind(c(2.59,-2.53,3.59), c(NA,-4.91,NA))
  r <- c(8.9,-6.2)
  c <- c(5.4,-6,3.3)
  f <- igras(r, c, v, r=1, alpha=1, update=TRUE, gras_tolerance=1e-12)
  seed <- rbind(c(4,-1.21,5), c(1.1,-5,-2))
  x <- rbind(c(4.4,-1,5.5), c(1,-5,-2.2))
  expect_lt(max(abs(f$x_seed - seed)), 1e-10)
  expect_gt(f$gras$seed_error, .1)
  expect_equal(f$x_seed,
               rtmpinvi::tmpinvi(b_row=r,b_col=c,ival=v,r=1,alpha=1)$x)
  expect_equal(f$x, gras(f$x_seed, r, c, 1e-12)$x)
  expect_equal(f$data, ifelse(is.na(v), x, v))
  expect_s3_class(summary(f), "summary.igras")
  cat("Analytic seed, cell, margin, scaled:", max(abs(f$x_seed - seed)),
      check_table(f$gras, r, c, x), "\n")
  dimnames(v) <- list(c("first","second"), c("A","B","C"))
  named <- igras(r, c, as.data.frame(v), r=1, alpha=1)
  for (table in list(named$x_seed, named$x, named$data))
    expect_identical(dimnames(table), dimnames(v))
})

test_that("only the final reduced fit is balanced", {
  v <- matrix(NA_real_, 4, 4)
  v[1,] <- .4
  b <- rep(1,4)
  log <- integer()
  post <- function(m, i) log <<- c(log, i)
  expect_warning(base <- rtmpinvi::tmpinvi(b_row=b, b_col=b, ival=v,
                                           reduced=c(3,3), r=1, alpha=1),
                 "unmet")
  expect_warning(f <- igras(b, b, v, reduced=c(3,3), r=1, alpha=1,
                            postestimation=post), "unmet")
  expect_equal(f$sweeps, base$sweeps)
  expect_equal(log, seq_along(base$model))
  expect_equal(f$x_seed, base$x)
  expect_gt(f$gras$iterations, 0)
  expect_equal(f$x, gras(base$x,b,b)$x)
  expect_identical(f$data, f$x)
})

test_that("hooks, effective bounds, and incompatible options", {
  b <- c(1,1)
  limits <- NULL
  pre <- function(v) {
    v[1,1] <- .4
    limits <<- list(c(NA,NA), c(.3,.3), c(NA,NA), c(NA,NA))
    v
  }
  f <- igras(b,b,matrix(.2,2,2), preestimation=pre, ibounds=limits,
             bounds=c(5,6), update=TRUE, alpha=1)
  expect_equal(f$data[1,1], .4)
  expect_equal(f$x[1,2], .3)
  z <- igras(rep(1,3),rep(1,3), zero_diagonal="exact", alpha=1)
  expect_equal(diag(z$x), rep(0,3))
  expect_error(igras(b,b,i=2), "grouped")
  expect_error(igras(b,b,S=diag(4)), "equality")
  expect_error(igras(b,b,symmetric=TRUE), "symmetric")
  expect_error(igras(b,b,sym=TRUE), "symmetric")
  expect_error(igras(b,b,bou=c(0,1)), "bounds")
  expect_error(igras(b,b,Z=diag(4)), "Z")
})

test_that("finite replacements are rejected", {
  local_mocked_bindings(tmpinvi=function(...) list(replaced=matrix(TRUE,2,2),
                                                  x=matrix(.5,2,2)),
                        .package="rtmpinvi")
  expect_error(igras(c(1,1), c(1,1)), "replaced")
})

test_that("imputation can be skipped", {
  a <- rbind(c(4, -1, 3), c(1, -5, -2))
  dimnames(a) <- list(c("u", "v"), letters[1:3])
  r <- c(13.75, -8.5); c0 <- c(8.5, -5.25, 2)
  f <- igras(r, c0, a, impute=FALSE, gras_tolerance=1e-12)
  g <- gras(a, r, c0, 1e-12)
  expect_identical(f$x, g$x)
  expect_identical(f$data, g$x)
  expect_identical(f$x_seed, a)
  expect_equal(unname(f$x), rbind(c(8, -.25, 6), c(.5, -5, -4)),
               tolerance=1e-10)
  expect_null(f$fit); expect_null(f$model); expect_null(f$converged)
  expect_output(print(f), "no imputation")
  expect_output(print(summary(f)), "no imputation")
  z <- igras(c(1,1), c(1,1), rbind(c(5,1), c(1,5)), impute=FALSE,
             zero_diagonal="exact", ibounds=function(v) c(0, 2))
  expect_equal(z$x, rbind(c(0,1), c(1,0)))
  expect_error(igras(r, c0, a, impute=FALSE, alpha=1), "accepts no solver")
  expect_error(igras(r, c0, a, impute=FALSE, i=1), "accepts no solver")
  expect_error(igras(r, c0, a, impute=FALSE, j=1L), "accepts no solver")
  expect_error(igras(r, c0, a, impute=FALSE, update=TRUE), "accepts no solver")
  expect_error(igras(r, c0, a, impute=FALSE, zero_diagonal=TRUE),
               "accepts no solver")
  expect_error(igras(r, c0, a, impute=FALSE, preestimation=identity),
               "accepts no solver")
  expect_error(igras(r, c0, a, impute=FALSE, postestimation=identity),
               "accepts no solver")
  a[1,2] <- NA
  expect_error(igras(r, c0, a, impute=FALSE), "must be complete")
  expect_error(igras(r, c0, impute=FALSE), "must be complete")
  expect_error(igras(r, c0, a, impute=NA), "TRUE or FALSE")
})

test_that("a missed small total gives a warning", {
  s <- 1e9
  a <- rbind(c(s, -s + .0625), c(-s, s - .0625))
  expect_warning(g <- gras(a, c(-.01, .01), c(0, 0)),
                 "row 1 misses its target -0.01 by 0.0725.*size: 2")
  expect_identical(g$x, a)
  expect_equal(g$iterations, 0)
  expect_warning(igras(c(-.01, .01), c(0, 0), a, impute=FALSE),
                 "misses its target")
  expect_silent(g <- gras(a, c(-.01, .01), c(0, 0), 1e-12))
  expect_lt(g$row_error, 1e-6)
  expect_silent(gras(a, c(0, 0), c(0, 0)))
})
