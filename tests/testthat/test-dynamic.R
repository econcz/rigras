test_that("a measurement of a known total has no value", {
  s <- c(100, 100)
  a <- matrix(c(60, 40, 40, 60), 2)
  b <- matrix(c(70, 30, 30, 70), 2)
  f <- igras_dynamic(a, s, s, tables = list(a, b), prob = c(.6, .4),
           query = rbind(c(1, 0, 0, 0), c(0, 1, 0, 1)))
  expect_equal(unname(f$x), a)
  expect_equal(as.numeric(f$expected_wape), c(8, 9.6))
  expect_equal(as.numeric(f$acquisition[, 3]), c(8, 0))
})

test_that("a rounded probability of zero does not rule out a table", {
 s <- c(100, 100)
 a <- matrix(c(60, 40, 40, 60), 2)
 b <- matrix(c(70, 30, 30, 70), 2)
 # The history and the new report cost 3,200 on opposite tables.
 f <- igras_dynamic(a, s, s, history=list(a), tables=list(a, b),
          prob=c(.6, .4), innovation=.25, individual=0, pooled=0,
          robust=0, sub=matrix(c(1, 0, 0, 0), 1), b_sub=70,
          se_sub=.125, p_bad=0)
 expect_equal(as.numeric(f$weights[, 4]), c(.6, .4), tolerance=1e-11)
 expect_equal(as.numeric(f$expected_wape[1]), 8, tolerance=1e-11)
 g <- igras_dynamic(a, s, s, history=list(a), tables=list(a, b),
          innovation=1, individual=1e10, pooled=0)
 expect_lt(max(abs(g$forecast_sd-sqrt(2))), 1e-11)
})

test_that("a change of scale preserves the closest WAPE minimizer", {
 s <- rep(106, 6)
 raw <- c("000211 011011 102100 301000 000022 030100",
     "010201 110110 200101 001012 111010 012010",
     "111001 010111 101110 010021 011101 201100",
     "001021 120100 210001 001102 001120 111100")
 tables <- lapply(strsplit(gsub(" ", "", raw), ""), function(z)
  matrix(1 + 25 * as.numeric(z), 6, byrow = TRUE))
 target <- matrix(c(1, 26, 11, 21, 21, 26, 26, 26, 1, 26, 26, 1,
           51, 1, 16, 26, 1, 11, 1, 1, 26, 1, 26, 51,
           1, 26, 26, 6, 31, 16, 26, 26, 26, 26, 1, 1), 6, byrow = TRUE)
 for (scale in c(1, 1000, 10000)) {
  f <- igras_dynamic(tables[[1]] / scale, s, s, tables = tables)
  expect_lt(max(abs(target - f$x)), 1e-10)
 }
})
