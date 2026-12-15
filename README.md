# rigras 1.0.0

Imputation-Initialized Generalized RAS for R 4.3+ uses the public `rtmpinvi`
3.1.0 API. With the package loaded, see `?igras` for estimation and `?gras`
for direct balancing.

```r
# install.packages("remotes")
remotes::install_github("econcz/rigras")
```

The dependency [rtmpinvi](https://cran.r-project.org/package=rtmpinvi) 3.1.0
or later is installed from CRAN. From a clone of the repository run
`testthat::test_local()`. Changes between versions are listed in
[NEWS.md](https://github.com/econcz/rigras/blob/main/NEWS.md). The same
estimator is available for Python ([pyigras](https://github.com/econcz/pyigras)),
Julia ([ImputedGRAS.jl](https://github.com/econcz/ImputedGRAS.jl)), MATLAB and
GNU Octave ([migras](https://github.com/econcz/migras)) and Stata
([igras](https://github.com/econcz/stata-igras)).

```r
library(rigras)
v <- rbind(c(2.59, -2.53, 3.59), c(NA, -4.91, NA))
f <- igras(c(8.9, -6.2), c(5.4, -6, 3.3), v, r=1, alpha=1,
           update=TRUE, gras_tolerance=1e-12)
f$x_seed  # rows (4, -1.21, 5), (1.1, -5, -2)
f$x       # rows (4.4, -1, 5.5), (1, -5, -2.2)
summary(f)
g <- gras(f$x_seed, c(8.9, -6.2), c(5.4, -6, 3.3), tolerance=1e-12)
stopifnot(isTRUE(all.equal(f$x, g$x)))
```

**Pure GRAS.** To skip the imputation, pass `impute=FALSE`:

```r
igras(c(13.75, -8.5), c(8.5, -5.25, 2), rbind(c(4, -1, 3), c(1, -5, -2)),
      impute=FALSE)$x  # rows (8, -0.25, 6), (0.5, -5, -4)
```

The first stage is not run, so `ival` must be complete and its zeros are
structural. Bounds and an exact zero diagonal still apply. Solver options,
hooks, `update` and a soft zero diagonal are errors, and `fit` is `NULL`. `gras()` does the same
and returns only the balancing result.

**Precision.** A row or column is accepted when its absolute gap is at most
`tolerance` times its scale: the largest of 1, the absolute target and the
largest absolute free cell of that row or column (fixed cells do not count).
The tolerance is therefore relative to the size of the cells, not of the total.
**A small net total of large cells can be missed completely or have the
opposite sign, even when the supplied table is returned unchanged.** With cells
near 1e6 and a target near 0, the gap can reach about 1e-4 at the default
`1e-10` and about 1 at `1e-6`. A warning is given when a nonzero
target is missed by at least its own size. Check `row_error` and `col_error`,
the largest absolute gaps, against the precision you need in your units, and
tighten the tolerance if necessary.

A looser tolerance such as `1e-6` needs fewer sweeps and suits tables in which
such gaps are immaterial. Tolerances below about `1e-14` may be unattainable in
double precision and end in a convergence error. Slowly converging, nearly
decomposable tables may need a looser tolerance or a higher sweep limit.
`error` is the maximum of the individually scaled gaps; `seed_error` is the
same for the supplied seed, before fixed values are installed. The comparison
uses unrounded gaps and cutoffs; reported errors are rounded.

`f$fit` retains the ordinary solver results. `f$gras` reports whole-table
balance, including when a reduced fit was used. `update=TRUE` keeps observed
cells in `f$data`, which can break its margins. Accounting balance is not a
test of predictive accuracy.
