# rigras — Imputation-Initialized Generalized RAS

**Imputation-Initialized Generalized RAS (iGRAS)** completes and balances tables with known row and column totals, such as input–output tables, supply and use tables, social accounting matrices and transaction matrices. It works in two stages: [rtmpinvi](https://cran.r-project.org/package=rtmpinvi "Interactive Tabular Matrix Problems via Pseudoinverse Estimation") first estimates the missing cells of a table (the *seed*), and the Generalized RAS method (GRAS) of Temurshoev, Miller and Bouwmeester (2013) then rescales the whole seed so that it meets the totals exactly within a tolerance, keeping its zeros and the signs of its cells.

The second stage can be used on its own ("pure GRAS"): a complete table, e.g. last year's accounts, is rebalanced to new totals without the imputation (`gras()` or `igras(..., impute = FALSE)`).

GRAS is described in Temurshoev, Miller and Bouwmeester (2013) and the first-stage estimator in Bolotov (2025), see [Bibliography](#bibliography). Version 1.0.2 of rigras implements the methodology of version 1.0.2 of the Python package [pyigras](https://github.com/econcz/pyigras); the [R-specific differences](#r-specific-differences) are listed below. Changes between versions are listed in [NEWS.md](https://github.com/econcz/rigras/blob/main/NEWS.md).

The same estimator is available in Python ([pyigras](https://github.com/econcz/pyigras)), Julia ([ImputedGRAS.jl](https://github.com/econcz/ImputedGRAS.jl)), MATLAB and GNU Octave ([migras](https://github.com/econcz/migras)) and Stata ([`igras`](https://github.com/econcz/stata-igras)). They follow the same methodology and return the same tables up to rounding, and their READMEs and help files contain similar examples with their output.

## Contents

- [Installation](#installation)
- [Quick Start](#quick-start)
- [How iGRAS Works](#how-igras-works): [In Plain Terms](#in-plain-terms), [A Worked Example](#a-worked-example), [The Two Stages](#the-two-stages), [Formal Statement](#formal-statement), [Stopping and Precision](#stopping-and-precision), [Zeros, Signs, Fixed Cells and Bounds](#zeros-signs-fixed-cells-and-bounds), [Rounding Safeguards](#rounding-safeguards), [Pure GRAS](#pure-gras), [Fitted Table and Completed Data](#fitted-table-and-completed-data-update), [Relation to RAS and IPF](#relation-to-ras-and-iterative-proportional-fitting), [Applications](#applications)
- [Examples](#examples):
  [1. Pure GRAS](#1-pure-gras-rebalancing-a-complete-table),
  [2. Fixed Cells, Zero Diagonal and Bounds](#2-fixed-cells-an-exact-zero-diagonal-and-bounds),
  [3. Precision](#3-precision-small-totals-of-large-cells),
  [4. Convergence](#4-convergence-and-the-sweep-limit),
  [5. `update`](#5-update-restoring-the-observed-cells),
  [6. Hooks](#6-hooks-and-callable-bounds),
  [7. Diagnostics](#7-reading-the-diagnostics),
  [8. A Larger Table](#8-a-larger-table-occupational-mobility)
- [User Reference](#user-reference): [igras()](#igras), [gras()](#gras), [Value](#value), [Methods](#methods)
- [Warnings and Troubleshooting](#warnings-and-troubleshooting)
- [Limitations](#limitations)
- [R-Specific Differences](#r-specific-differences)
- [What's New in 1.0.2](#whats-new-in-102)
- [Citing](#citing)
- [Acknowledgments](#acknowledgments) · [Bibliography](#bibliography) · [License](#license)

## Installation

```r
# install.packages("remotes")
remotes::install_github("econcz/rigras")
```

Once the package is accepted on CRAN, `install.packages("rigras")` will also work. The package requires R ≥ 4.3 (tested on R 4.5).

- **Dependencies.** [rtmpinvi](https://cran.r-project.org/package=rtmpinvi) ≥ 3.1.0 from CRAN, which brings rtmpinv and rclsp. The GRAS stage (`gras()`) uses base R only.
- **From a clone.** Install with `R CMD INSTALL .` and run the tests with `testthat::test_local()`.

## Quick Start

A 2 × 3 table with two unknown cells is completed by TMPinvi and balanced by GRAS:

```r
library(rigras)

# a 2 x 3 table: two cells unknown (NA), the others observed
v <- rbind(c(2.59, -2.53, 3.59),
           c(NA,   -4.91, NA))
b_row <- c(8.9, -6.2)       # row totals
b_col <- c(5.4, -6, 3.3)    # column totals

f <- igras(b_row, b_col, v, r = 1, alpha = 1, gras_tolerance = 1e-12)

cat("seed from TMPinvi (x_seed):\n"); print(round(f$x_seed, 4))
cat("balanced table (x):\n");         print(round(f$x, 4))
cat("row sums:   ", round(rowSums(f$x), 4), "\n")
cat("column sums:", round(colSums(f$x), 4), "\n")
cat("GRAS sweeps:", f$gras$iterations, " converged:", f$gras$converged, "\n")
```

Output:

```text
seed from TMPinvi (x_seed):
     [,1]  [,2] [,3]
[1,]  4.0 -1.21    5
[2,]  1.1 -5.00   -2
balanced table (x):
     [,1] [,2] [,3]
[1,]  4.4   -1  5.5
[2,]  1.0   -5 -2.2
row sums:    8.9 -6.2 
column sums: 5.4 -6 3.3 
GRAS sweeps: 22  converged: TRUE 
```

Look first at `f$x`, the balanced table, and at `f$gras$converged`. The seed `f$x_seed` is the TMPinvi estimate: it fills the two unknown cells and moves the observed ones (observations are soft in TMPinvi), but its totals are only approximately met. GRAS then rescales it until every row and column total holds.

- **The totals hold within the tolerance.** The row and column sums of `x` are the targets; `f$gras$row_error` and `f$gras$col_error` give the largest absolute gaps.
- **The structure of the seed is kept.** Zeros stay zero, positive cells stay positive and negative cells negative.
- **Failure is explicit.** A table that cannot be balanced raises an error; it is never returned silently.

## How iGRAS Works

### In Plain Terms

- You have a table whose row and column totals are known, but some cells are missing or out of date.
- **Stage 1 (imputation)** guesses the missing cells from the totals and the cells you know: TMPinvi finds the table that comes closest to the totals and to your known cells at the same time. The result, the *seed*, is a complete table, but its totals are usually not exactly right.
- **Stage 2 (GRAS)** makes the totals exact. It goes through the rows one by one and stretches or shrinks each row so that it adds up to its total: the positive cells are multiplied by one factor and the negative cells are divided by the same factor. Then it does the same for the columns. Fixing the columns spoils the rows a little, so it repeats rows and columns (one round is a *sweep*) until every row and column is within the tolerance.

Three properties matter most in practice:

- **The pattern of the seed is preserved.** GRAS only rescales cells: an empty cell stays empty, and no cell changes its sign. Large cells absorb larger changes than small ones.
- **Every cell moves in proportion.** The balanced table can be written as a row factor times a column factor times the seed cell (divided by them for negative cells), so the relative structure within each row and column is kept as far as the totals allow.
- **The totals are met, the seed is not reproduced.** If the seed and the totals disagree a lot, the balanced cells may be far from the seed; GRAS does not say which of them is right.

### A Worked Example

Take the complete seed and new totals of [Example 1](#1-pure-gras-rebalancing-a-complete-table):

| | col 1 | col 2 | col 3 | row sum | target |
|---|---:|---:|---:|---:|---:|
| row 1 | 4 | −1 | 3 | 6 | 13.75 |
| row 2 | 1 | −5 | −2 | −6 | −8.5 |
| column sum | 5 | −6 | 1 | | |
| target | 8.5 | −5.25 | 2 | | |

1. **Row pass.** Row 1 has positive mass *p* = 4 + 3 = 7 and negative mass *n* = 1. GRAS looks for a factor *z* with *p*·*z* − *n*/*z* = 13.75, i.e. *z* = 2.0345: the positive cells are multiplied by 2.0345 and the negative cell is divided by it, giving 8.138, −0.4915 and 6.1035, which add up to 13.75. Row 2 (*p* = 1, *n* = 7, target −8.5) gives *z* = 0.7562 and the cells 0.7562, −6.6116 and −2.6446.
2. **Column pass.** The columns now add up to 8.8943, −7.1031 and 3.4589. The same rule gives the column factors 0.9557, 1.353 and 0.8422, and the table becomes

   ```text
          [,1]    [,2]    [,3]
   [1,] 7.7773 -0.3633  5.1402
   [2,] 0.7227 -4.8867 -3.1402
   ```

   whose columns are right, but whose rows add up to 12.5542 and −7.3042.
3. **Repeat.** Each further sweep reduces the gaps. After 28 sweeps all gaps are below the default tolerance and the result is

   ```text
        [,1]  [,2] [,3]
   [1,]  8.0 -0.25    6
   [2,]  0.5 -5.00   -4
   ```

   It equals the seed with the row factors *r* = (4, 1) and the column factors *s* = (0.5, 1, 0.5) applied: positive cells are *r*ᵢ·*s*ⱼ·*a*ᵢⱼ (4·0.5·4 = 8, 4·0.5·3 = 6, 1·0.5·1 = 0.5) and negative cells *a*ᵢⱼ/(*r*ᵢ·*s*ⱼ) (−1/4 = −0.25, −5/1 = −5, −2/0.5 = −4).

With imputation, the same balancing is applied to the seed estimated by TMPinvi (the [Quick Start](#quick-start)).

### The Two Stages

1. **Imputation.** `igras()` calls `rtmpinvi::tmpinvi()` exactly once, with the totals, the prior `ival` (`NA` for missing cells) and all solver options passed through unchanged (`alpha`, `r`, `reduced`, bounds, hooks, …). Its fitted table becomes the seed `x_seed`; its diagnostics are kept in `fit`, `model`, `check`, `sweeps` and `converged`.
2. **Balancing.** The whole fitted table, observed and imputed cells alike, is balanced by `gras()` to the same totals. The result is `x`, and the balancing diagnostics are in `gras`.

The first stage requires ungrouped equality totals: grouped totals (`i`, `j` > 1), `Z` and `symmetric` are rejected, and a fit with replaced cells (cells that TMPinvi set to `replace_value`) cannot be balanced.

### Formal Statement

**Notation.** Let **A** = (*a*ᵢⱼ) ∈ ℝᵐˣⁿ be the seed, **u** ∈ ℝᵐ the row totals and **v** ∈ ℝⁿ the column totals, with Σᵢ *u*ᵢ = Σⱼ *v*ⱼ. A cell is *fixed* if its lower and upper bounds coincide, *l*ᵢⱼ = *h*ᵢⱼ = *c*ᵢⱼ (an exact zero diagonal sets *c*ᵢᵢ = 0); the remaining cells form the free set 𝓕. Split the free cells into their positive and negative parts, *p*ᵢⱼ = max(*a*ᵢⱼ, 0) and *n*ᵢⱼ = max(−*a*ᵢⱼ, 0), and write the residual targets as *ũ*ᵢ = *u*ᵢ − Σⱼ∉𝓕 *c*ᵢⱼ and *ṽ*ⱼ = *v*ⱼ − Σᵢ∉𝓕 *c*ᵢⱼ.

**Problem.** GRAS (Temurshoev, Miller and Bouwmeester, 2013) seeks row multipliers **r** > 0 and column multipliers **s** > 0 such that the table

*x*ᵢⱼ = *r*ᵢ *s*ⱼ *p*ᵢⱼ − *n*ᵢⱼ / (*r*ᵢ *s*ⱼ) for (*i*, *j*) ∈ 𝓕, *x*ᵢⱼ = *c*ᵢⱼ otherwise,

satisfies Σⱼ *x*ᵢⱼ = *u*ᵢ for every row and Σᵢ *x*ᵢⱼ = *v*ⱼ for every column. Its solution minimizes the information loss Σ |*a*ᵢⱼ| *z*ᵢⱼ ln(*z*ᵢⱼ / e) over the ratios *z*ᵢⱼ = *x*ᵢⱼ / *a*ᵢⱼ subject to the totals; consequently *x*ᵢⱼ = 0 whenever *a*ᵢⱼ = 0 and sign(*x*ᵢⱼ) = sign(*a*ᵢⱼ) for every free cell.

**Algorithm.** Starting from *P*⁽⁰⁾ = (*p*ᵢⱼ) and *N*⁽⁰⁾ = (*n*ᵢⱼ), sweep *k* = 1, 2, … consists of

1. a **row step**: for each row *i*, with *P*ᵢ = Σⱼ *p*ᵢⱼ and *N*ᵢ = Σⱼ *n*ᵢⱼ, the factor ρᵢ > 0 is the positive root of *P*ᵢ ρ − *N*ᵢ / ρ = *ũ*ᵢ,

   ρᵢ = (*ũ*ᵢ + √(*ũ*ᵢ² + 4 *P*ᵢ *N*ᵢ)) / (2 *P*ᵢ) if *P*ᵢ > 0, and ρᵢ = −*N*ᵢ / *ũ*ᵢ if *P*ᵢ = 0,

   and the cells are updated as *p*ᵢⱼ ← ρᵢ *p*ᵢⱼ and *n*ᵢⱼ ← *n*ᵢⱼ / ρᵢ;
2. a **column step**: the same with the column sums of the updated cells, the targets *ṽ*ⱼ and the factors σⱼ.

A row (column) is feasible only if its free cells can reach the residual target with their signs: *ũ*ᵢ > 0 requires *P*ᵢ > 0, *ũ*ᵢ < 0 requires *N*ᵢ > 0, and a line without free nonzero cells requires a zero residual target. Otherwise the problem is rejected before the first sweep.

**Stopping rule.** For each row define the gap *e*ᵢ = |Σⱼ *x*ᵢⱼ − *u*ᵢ| and the scale ωᵢ = max(1, |*u*ᵢ|, maxⱼ∈𝓕 |*x*ᵢⱼ|), and likewise for each column. The iterate is accepted when *e* ≤ τ ω holds for every row and every column, where τ is the tolerance. The test is made on the seed (sweep 0) and after every completed sweep, in unrounded double precision; the reported error is maxᵢ,ⱼ *e*/ω, and a run that has not met the test after the sweep limit *K* is an error. The returned table therefore satisfies |Σⱼ *x*ᵢⱼ − *u*ᵢ| ≤ τ ωᵢ and |Σᵢ *x*ᵢⱼ − *v*ⱼ| ≤ τ ωⱼ, not exact equality.

**Imputation.** With imputation, **A** is the fitted table **X̂** of one TMPinvi estimation: the allocation problem with the row and column totals as constraint rows and the observed cells of the prior as model rows, solved by the two-step CLSP estimator of Bolotov (2025). GRAS is then applied to the whole of **X̂**, observed and imputed cells alike.

### Stopping and Precision

The test is made at the start (sweep 0) and after every completed sweep, on unrounded values. A row or column is accepted when its absolute gap is at most `tolerance` times its *scale*: the largest of 1, the absolute target and the largest absolute free cell of that row or column (fixed cells do not count). The tolerance is therefore relative to the size of the data, whatever their units.

**A small net total of large cells can be missed completely or have the opposite sign, even when the supplied table is returned unchanged.** With cells near 1e6 and a target near 0, the gap can reach about 1e-4 at the default `1e-10` and about 1 at `1e-6` ([Example 3](#3-precision-small-totals-of-large-cells)). A warning is issued when a nonzero target is missed by at least its own size. Check `row_error` and `col_error`, the largest absolute gaps, against the precision you need in your units, and tighten the tolerance if necessary.

- **Looser tolerances.** A tolerance such as `1e-6` needs fewer sweeps and suits tables in which such gaps are immaterial.
- **Tighter tolerances.** Double precision holds 15–16 significant digits, so tolerances below about `1e-14` may be unattainable and end in a convergence error.
- **Slow tables.** Nearly decomposable tables (blocks joined by a few small cells) converge slowly and may need a looser tolerance or a higher sweep limit ([Example 4](#4-convergence-and-the-sweep-limit)).
- **Reported errors.** `error` is the maximum of the individually scaled gaps of the result and `seed_error` the same for the supplied seed (before fixed values are installed); `row_error` and `col_error` are absolute.

### Zeros, Signs, Fixed Cells and Bounds

- **Zeros are structural.** A zero cell of the seed stays zero; a line without nonzero free cells can only meet a total equal to its fixed cells.
- **Signs are kept.** Positive free cells stay positive and negative ones negative.
- **Fixed cells.** A cell whose lower and upper bounds are equal is fixed at that value and excluded from the balancing; `zero_diagonal = "exact"` fixes the diagonal at zero.
- **Bounds are checked, not imposed.** GRAS cannot enforce general bounds while rescaling: a result that violates them raises an error ([Example 2](#2-fixed-cells-an-exact-zero-diagonal-and-bounds)).

### Rounding Safeguards

An exactly balanced line keeps the factor one. A sole free nonzero cell receives the residual target directly, and two opposite cells at zero net share one scaled geometric mean. Negative targets use the reciprocal factor so that opposite totals are treated alike. For subnormal cells or a stalled table, GRAS can resolve successive single-cell lines directly; this shortcut is accepted only if all signs and both sets of totals match exactly. Large sums and ratios use scaled arithmetic.

### Pure GRAS

`gras(seed, b_row, b_col)` balances a complete table without the first stage. `igras(b_row, b_col, ival, impute = FALSE)` does the same and returns an `igras` object: `ival` must then be complete and finite (its zeros are structural), bounds, `ibounds` and an exact zero diagonal still apply, while `i`, `j`, solver options, hooks, `update` and a soft zero diagonal (`zero_diagonal = TRUE`) are errors; `fit` and the other first-stage fields are `NULL`.

### Fitted Table and Completed Data (`update`)

`x` is the balanced table and meets the totals. By default `data` is a copy of `x`. With `update = TRUE`, `data` takes the observed (non-`NA`) cells of the prior and the imputed cells of `x`; its totals then generally no longer hold ([Example 5](#5-update-restoring-the-observed-cells)). The table passed to GRAS is always the full fit.

### Relation to RAS and Iterative Proportional Fitting

For a nonnegative seed, GRAS reduces to the classical RAS method of input–output analysis (Stone, 1961; Bacharach, 1970), which is the same algorithm as iterative proportional fitting (IPF) in statistics (Deming and Stephan, 1940) and as the Sinkhorn–Knopp scaling of matrices. Each row step then multiplies a row by the ratio of its target to its current sum, each column step does the same for a column, and the solution is the biproportional table **X** = diag(**r**) **A** diag(**s**). It minimizes the Kullback–Leibler divergence from the seed subject to the totals, and it preserves every cross-product (odds) ratio *x*ᵢⱼ *x*ₖₗ / (*x*ᵢₗ *x*ₖⱼ) of the seed: the totals are imposed, while the interaction structure of the seed is retained ([Example 8](#8-a-larger-table-occupational-mobility)).

Classical RAS fails for tables with negative entries, which occur in practice as changes in inventories, net taxes on products, subsidies, net exports and the balancing items of social accounting matrices. Junius and Oosterhaven (2003) generalized the method by treating the positive and negative parts of the table separately, and Temurshoev, Miller and Bouwmeester (2013) gave the closed-form multipliers and the information-loss objective used here. The algorithm is therefore applicable to signed tables, preserves the sign of every cell and coincides with RAS when no cell is negative.

iGRAS adds a first stage to this scheme. Classical RAS and GRAS require a complete seed; a missing cell is either set to zero, in which case it remains zero, or filled in by an ad hoc rule. iGRAS estimates the missing cells by TMPinvi from the totals and the observed cells, so that the seed is consistent with the available information before it is balanced.

### Applications

Typical applications are the following:

- **Updating input–output tables and social accounting matrices.** A table for a base year is rebalanced to the row and column totals of a later year (pure GRAS), with the base-year structure serving as the seed. This is the standard use of RAS and GRAS in national accounting.
- **Completing partially observed tables.** Supply and use tables, regional input–output tables and bilateral trade matrices are often observed only in part. iGRAS imputes the unobserved cells from the totals and the observed cells and then balances the complete table.
- **Regionalization and disaggregation.** A national table, or a table at a coarser level of detail, provides the seed for a regional or more detailed table whose totals are known from other sources.
- **Contingency tables.** Two-way frequency tables are adjusted to known marginal distributions (raking, post-stratification), as in survey weighting; this is the IPF case without negative cells.

Pure GRAS is appropriate when a complete and trusted seed is available and only the totals have changed. The imputation stage is appropriate when cells are missing, or when a seed must be constructed from the totals and partial observations alone. In either case, the balanced table reproduces the totals; it is not a substitute for direct observation of the cells, and its quality depends on the quality of the seed.

## Examples

Each example below (and the Quick Start) is self-contained; the output shown was produced by running it with rigras 1.0.2 and rtmpinvi 3.1.0 on R 4.5.3.

### 1. Pure GRAS: Rebalancing a Complete Table

A complete signed table is rebalanced to new totals, with and without `igras()`.

```r
library(rigras)

seed  <- rbind(c(4, -1,  3),
               c(1, -5, -2))
b_row <- c(13.75, -8.5)
b_col <- c(8.5, -5.25, 2)

g <- gras(seed, b_row, b_col)                    # balancing only
h <- igras(b_row, b_col, seed, impute = FALSE)   # the same through igras()

cat("balanced table:\n"); print(g$x)
cat("sweeps:", g$iterations, " converged:", g$converged, "\n")
cat("same table from igras(impute = FALSE):", identical(g$x, h$x),
    " fit is NULL:", is.null(h$fit), "\n")

# the answer is r_i * s_j * a_ij for positive cells and a_ij / (r_i * s_j)
# for negative cells, with row factors r = (4, 1), column factors
# s = (0.5, 1, 0.5)
k <- outer(c(4, 1), c(0.5, 1, 0.5))
cat("check of the factors:",
    isTRUE(all.equal(g$x, ifelse(seed > 0, seed * k, seed / k))), "\n")
```

Output:

```text
balanced table:
     [,1]  [,2] [,3]
[1,]  8.0 -0.25    6
[2,]  0.5 -5.00   -4
sweeps: 28  converged: TRUE 
same table from igras(impute = FALSE): TRUE  fit is NULL: TRUE 
check of the factors: TRUE 
```

- The worked example in [In Plain Terms](#a-worked-example) follows the first sweep of this table.
- `igras(..., impute = FALSE)` returns the same table; its `fit` is `NULL` because TMPinvi is not called.

### 2. Fixed Cells, an Exact Zero Diagonal and Bounds

A 3 × 3 table is balanced with all cells free, with one fixed cell, with an exact zero diagonal and with bounds that the result violates.

```r
library(rigras)

seed  <- rbind(c(1, 2, 3),
               c(4, 1, 1),
               c(2, 5, 1))
b_row <- c(7, 6, 9)
b_col <- c(8, 9, 5)

free  <- gras(seed, b_row, b_col)
fixed <- rep(list(c(NA, NA)), 9)
fixed[[3]] <- c(3, 3)             # x[1, 3] = 3 (row-major position 3)
held  <- gras(seed, b_row, b_col, bounds = fixed)
zero  <- gras(seed, b_row, b_col, zero_diagonal = "exact")

cat("all cells free:\n");      print(round(free$x, 4))
cat("x[1, 3] fixed at 3:\n");  print(round(held$x, 4))
cat("exact zero diagonal:\n"); print(round(zero$x, 4))
tryCatch(gras(seed, b_row, b_col, bounds = c(0, 5)),  # every cell in [0, 5]
         error = function(e) cat("Error:", conditionMessage(e), "\n"))
```

Output:

```text
all cells free:
       [,1]   [,2]   [,3]
[1,] 1.3458 2.4565 3.1978
[2,] 4.2070 0.9599 0.8331
[3,] 2.4472 5.5836 0.9692
x[1, 3] fixed at 3:
       [,1]   [,2]   [,3]
[1,] 1.4252 2.5748 3.0000
[2,] 4.1439 0.9358 0.9203
[3,] 2.4309 5.4894 1.0797
exact zero diagonal:
       [,1]   [,2]   [,3]
[1,] 0.0000 2.9491 4.0509
[2,] 5.0509 0.0000 0.9491
[3,] 2.9491 6.0509 0.0000
Error: balanced table violates bounds 
```

- Bounds are given as one `c(low, high)` pair for all cells or a list with one pair per cell in row-major order, with `NA` for an open end; equal ends fix a cell.
- The bounds `c(0, 5)` are not imposed during balancing: the balanced cell x[3, 2] = 5.58 exceeds 5, so an error is raised instead of a table.

### 3. Precision: Small Totals of Large Cells

Row 1 nets two cells of about 1e6 to a total of 1. The tolerance is relative to the cells, so a loose tolerance accepts the seed, whose row total is 0.

```r
library(rigras)

seed  <- rbind(c(1e6, -1e6),
               c(2,    3))
b_row <- c(1, 5)
b_col <- c(1000003, -999997)

for (tol in c(1e-10, 1e-4)) {
  g <- withCallingHandlers(
    gras(seed, b_row, b_col, tolerance = tol),
    warning = function(w) {
      cat("  warning:", conditionMessage(w), "\n")
      invokeRestart("muffleWarning")
    })
  cat(sprintf("tolerance %g: sweeps %d, row sums %s, row_error %.3g\n",
              tol, g$iterations, paste(round(rowSums(g$x), 6), collapse = " "),
              g$row_error))
}
```

Output:

```text
tolerance 1e-10: sweeps 2, row sums 1 5, row_error 4.88e-14
  warning: GRAS: row 1 misses its target 1 by 1 (nonzero targets missed by at least their own size: 1); tighten the tolerance if such totals matter 
tolerance 0.0001: sweeps 0, row sums 0 5, row_error 1
```

- At `1e-4`, a gap of 1 is within 1e-4 × 1e6 = 100, so the seed is accepted at sweep 0 and the warning reports the missed total (it is printed by the handler before the result line).
- At the default tolerance the total is met. Always compare `row_error` and `col_error` with the precision your totals need.

### 4. Convergence and the Sweep Limit

Too few sweeps for a tight tolerance raise an error; a looser tolerance or more sweeps succeed.

```r
library(rigras)

seed  <- rbind(c(4, -1,  3),
               c(1, -5, -2))
b_row <- c(13.75, -8.5)
b_col <- c(8.5, -5.25, 2)

tryCatch(gras(seed, b_row, b_col, tolerance = 1e-12, iterations = 5),
         error = function(e) cat("Error:", conditionMessage(e), "\n"))

for (tol in c(1e-4, 1e-12)) {
  g <- gras(seed, b_row, b_col, tolerance = tol, iterations = 1000)
  cat(sprintf("tolerance %g: %d sweeps, error %.2e\n",
              tol, g$iterations, g$error))
}
```

Output:

```text
Error: GRAS did not converge in 5 sweeps at tolerance 1e-12 (error 0.00624029); allow more sweeps or a looser tolerance 
tolerance 0.0001: 11 sweeps, error 5.52e-05
tolerance 1e-12: 34 sweeps, error 7.38e-13
```

- The error message gives the scaled error reached; if it keeps shrinking with more sweeps, the table converges slowly rather than not at all.

### 5. `update`: Restoring the Observed Cells

```r
library(rigras)

v <- rbind(c(2.59, -2.53, 3.59),
           c(NA,   -4.91, NA))

# observed cells (ival) are soft in TMPinvi: x_seed and x move them, while
# update = TRUE restores them in data (whose totals then no longer hold)
f <- igras(c(8.9, -6.2), c(5.4, -6, 3.3), v, r = 1, alpha = 1,
           gras_tolerance = 1e-12, update = TRUE)

cat("x (balanced):\n"); print(round(f$x, 4))
cat("data (observed cells restored, imputed cells from x):\n")
print(round(f$data, 4))
cat("row sums of x:   ", round(rowSums(f$x), 4), "\n")
cat("row sums of data:", round(rowSums(f$data), 4), "\n")
```

Output:

```text
x (balanced):
     [,1] [,2] [,3]
[1,]  4.4   -1  5.5
[2,]  1.0   -5 -2.2
data (observed cells restored, imputed cells from x):
     [,1]  [,2]  [,3]
[1,] 2.59 -2.53  3.59
[2,] 1.00 -4.91 -2.20
row sums of x:    8.9 -6.2 
row sums of data: 3.65 -6.11 
```

- Use `x` when the totals matter and `data` when the observed cells must be kept as reported.

### 6. Hooks and Callable Bounds

`preestimation()` completes the prior from outside information, a function `ibounds` derives sign restrictions from it, and `postestimation()` reports the TMPinvi fit.

```r
library(rigras)

prior <- function(v) {            # fill the unknown cells with a prior
  v[2, 1] <- 1
  v[2, 3] <- -2
  v                               # a returned matrix replaces ival
}
signs <- function(v)              # keep the sign of every prior cell
  lapply(as.vector(t(v)), function(x) if (x > 0) c(0, NA) else c(NA, 0))
report <- function(model)
  cat("TMPinvi fit:", model$status$step1,
      sprintf("residual %.1e\n", model$residual))

v <- rbind(c(2.59, -2.53, 3.59),
           c(NA,   -4.91, NA))
f <- igras(c(8.9, -6.2), c(5.4, -6, 3.3), v, r = 1, alpha = 1,
           preestimation = prior, ibounds = signs, postestimation = report)

cat("x_seed:\n"); print(round(f$x_seed, 4))
cat("x:\n");      print(round(f$x, 4))
cat("signs kept:", all(sign(f$x) == sign(prior(v))), "\n")
```

Output:

```text
TMPinvi fit: converged residual 2.7e+00
x_seed:
       [,1]    [,2]    [,3]
[1,] 4.0236 -1.2197  4.9903
[2,] 1.0486 -4.9847 -1.9847
x:
       [,1]    [,2]    [,3]
[1,] 4.4384 -1.0142  5.4758
[2,] 0.9616 -4.9858 -2.1758
signs kept: TRUE 
```

- The hooks are those of rtmpinvi and run once, around the single TMPinvi fit; `ibounds` replaces `bounds` in both stages. Bounds are listed in row-major order, hence `t(v)`.

### 7. Reading the Diagnostics

```r
library(rigras)

v <- rbind(c(2.59, -2.53, 3.59),
           c(NA,   -4.91, NA))
f <- igras(c(8.9, -6.2), c(5.4, -6, 3.3), v, r = 1, alpha = 1)

print(f)                          # the GRAS line and the balanced table
g <- f$gras
cat("converged:", g$converged, " sweeps:", g$iterations, "\n")
cat(sprintf("scaled error: seed %.3g, result %.3g\n", g$seed_error, g$error))
cat(sprintf("largest absolute gaps: rows %.1e, columns %.1e\n",
            g$row_error, g$col_error))
cat("TMPinvi: full", f$full, " replaced cells", sum(f$replaced), "\n")
```

Output:

```text
iGRAS: TMPinvi full seed
GRAS: 18 sweeps; scaled error 0.124719 -> 6.43227e-11; absolute row/column gaps 3.98801e-10, 6.66134e-16
     [,1] [,2] [,3]
[1,]  4.4   -1  5.5
[2,]  1.0   -5 -2.2
converged: TRUE  sweeps: 18 
scaled error: seed 0.125, result 6.43e-11
largest absolute gaps: rows 4.0e-10, columns 6.7e-16
TMPinvi: full TRUE  replaced cells 0 
```

- `summary(f)` prints the TMPinvi summary followed by the same GRAS line; for a reduced model use `summary(f, i)` for block `i`.
- At the default tolerance the largest row gap is 4e-10, against a tolerance of 1e-10 × 5.5 (the largest cell of row 1).
- `f$sweeps` and `f$converged` describe the TMPinvi fit (they are `NULL` for a full fit); the GRAS sweeps are in `f$gras`.

### 8. A Larger Table: Occupational Mobility

The 8 × 8 table of father's (origin) by son's (destination) occupational status in a British sample (Glass, 1954; Goodman, 1979), available in base R as the dataset `occupationalStatus`, is used in two ways. In (a), the table is standardized to uniform margins (Mosteller, 1968): every row and column is rescaled to the same total, so that the result displays the association between origin and destination free of the marginal distributions. Since no cell is negative, GRAS coincides here with classical RAS (iterative proportional fitting). In (b), the four cells of classes 1 and 2 on the diagonal block are treated as unknown and estimated from the totals and the remaining cells, with nonnegativity bounds.

```r
library(rigras)

# intergenerational occupational mobility in Britain: father's status
# (origin, rows) by son's status (destination, columns), 8 classes
# (Glass, 1954; Goodman, 1979)
a <- unclass(occupationalStatus)

# (a) pure GRAS (here classical RAS): standardize the table to uniform
# margins (Mosteller, 1968), so that only its association structure
# remains
u <- rep(sum(a) / 8, 8)
g <- gras(a, u, u)
cat("table standardized to uniform margins:\n")
print(round(g$x, 1))
cat("sweeps:", g$iterations, "\n")

# RAS keeps every odds ratio of the seed
or <- function(x) x[2, 2] * x[7, 7] / (x[2, 7] * x[7, 2])
cat("odds ratio of classes 2 and 7: seed", round(or(a), 4),
    " standardized", round(or(g$x), 4), "\n")

# (b) imputation: the cells of classes 1 and 2 on the diagonal block
# are unknown; the counts are bounded below by zero
v <- a
v[1:2, 1:2] <- NA
f <- igras(rowSums(a), colSums(a), v, r = 1, alpha = 1, bounds = c(0, NA))
cat("unknown cells, estimated vs. observed:\n")
print(cbind(estimated = round(f$x[is.na(v)], 2), observed = a[is.na(v)]))
cat("GRAS sweeps:", f$gras$iterations, "\n")
```

Output:

```text
table standardized to uniform margins:
      destination
origin     1     2    3    4     5    6     7     8
     1 253.7  69.6 57.8 14.2  21.2  8.4   8.3   4.0
     2  88.5 159.8 82.4 34.9  36.3 16.7  12.0   6.6
     3  38.1  80.3 90.5 73.6  66.3 42.3  19.8  26.3
     4  28.1  36.9 65.0 98.7  61.0 70.7  44.4  32.3
     5  15.8  45.7 41.6 63.8 117.9 55.0  60.0  37.5
     6  13.0  21.9 48.4 61.6  58.2 90.7  67.6  75.7
     7   0.0  14.6 28.0 47.2  42.1 80.4 130.5  94.4
     8   0.0   8.3 23.5 43.1  34.3 73.0  94.6 160.5
sweeps: 28 
odds ratio of classes 2 and 7: seed 119.1667  standardized 119.1667 
unknown cells, estimated vs. observed:
     estimated observed
[1,]     36.25       50
[2,]     29.75       16
[3,]     32.75       19
[4,]     26.25       40
GRAS sweeps: 0 
```

- The standardized table has uniform totals and the odds ratios of the original table: the odds ratio of classes 2 and 7 is 119.1667 in both. RAS imposes the totals and retains the association structure of the seed ([Relation to RAS and Iterative Proportional Fitting](#relation-to-ras-and-iterative-proportional-fitting)); the two zero cells of the seed remain zero.
- In (b), the TMPinvi seed already meets the totals, so GRAS stops at sweep 0. The estimates reproduce the totals of the block but not its strong diagonal (36.25 and 26.25 against the observed 50 and 40): the totals alone do not identify the interaction within the block, and the seed spreads it evenly.

## User Reference

```r
igras(b_row, b_col, ival = NULL, ..., i = 1L, j = 1L, ibounds = NULL,
      bounds = NULL, preestimation = NULL, postestimation = NULL,
      update = FALSE, zero_diagonal = FALSE, gras_tolerance = 1e-10,
      gras_iterations = 1000L, impute = TRUE)

gras(seed, b_row, b_col, tolerance = 1e-10, iterations = 1000L,
     bounds = NULL, zero_diagonal = FALSE)
```

The full reference is in the help pages `?igras` and `?gras`.

### igras()

`b_row`, `b_col` : *numeric vectors*<br>
Row and column totals (ungrouped equality totals with the same grand total).

`ival` : *numeric matrix* or `NULL`, default = `NULL`<br>
Prior table with `length(b_row)` rows and `length(b_col)` columns, with `NA` for missing cells, passed to TMPinvi. With `impute = FALSE` it is the seed and must be complete and finite.

`...`<br>
Named arguments of `rtmpinvi::tmpinvi()` (e.g. `alpha = 1` for an L2 fit, `r`, `reduced = c(3, 3)` for blocks, `sweep_limit`), passed unchanged. Grouped totals, `Z` and `symmetric = TRUE` are incompatible with balancing.

`i`, `j` : *integer scalars*, default = `1L`<br>
Group sizes of the totals; both must be 1.

`ibounds`, `bounds` : default = `NULL`<br>
Cell bounds as in rtmpinvi: one `c(low, high)` pair or a list with one pair per cell (row-major, `NA` for an open end). `ibounds` may also be a function of the processed prior and overrides `bounds`. The same bounds are used by GRAS: equal ends fix a cell, and the balanced table must satisfy them.

`preestimation`, `postestimation` : *functions* or `NULL`, default = `NULL`<br>
Hooks of rtmpinvi: `preestimation(ival)` may return a transformed prior; `postestimation(model)` receives the seed model (or a model and its index for each final block of a reduced model).

`update` : *logical*, default = `FALSE`<br>
If `TRUE`, `data` takes the observed cells of the prior and the imputed cells of `x`.

`zero_diagonal` : *logical* or `"exact"`, default = `FALSE`<br>
`TRUE` is a soft prior of TMPinvi only; `"exact"` fixes the diagonal at zero in both stages.

`gras_tolerance` : *numeric*, default = `1e-10`<br>
Stopping tolerance of GRAS, in (0, 1); see [Stopping and Precision](#stopping-and-precision).

`gras_iterations` : *integer*, default = `1000L`<br>
Maximum number of GRAS sweeps.

`impute` : *logical*, default = `TRUE`<br>
If `FALSE`, TMPinvi is not called and `ival` is balanced directly ([Pure GRAS](#pure-gras)).

### gras()

`seed` : *numeric matrix*<br>
Complete, real and finite table; its zeros are structural.

`b_row`, `b_col` : *numeric vectors*<br>
Row and column totals with the same grand total.

`tolerance` : *numeric*, default = `1e-10`<br>
Stopping tolerance in (0, 1).

`iterations` : *integer*, default = `1000L`<br>
Maximum number of sweeps (a positive integer).

`bounds` : default = `NULL`<br>
One `c(low, high)` pair or a list with one pair per cell; equal ends fix a cell, and the result must satisfy all bounds.

`zero_diagonal` : `FALSE` or `"exact"`, default = `FALSE`<br>
`"exact"` fixes the diagonal at zero (the diagonal bounds must admit zero).

### Value

*An object of class `igras`* (from `igras()`), a list with

`x` : *matrix*<br>
Balanced table.

`x_seed` : *matrix*<br>
Seed passed to GRAS (the TMPinvi fit, or `ival` with `impute = FALSE`).

`data` : *matrix*<br>
Completed data: a copy of `x`, or with `update = TRUE` the observed cells restored.

`gras` : *object of class `gras`*<br>
Diagnostics of the balancing (below).

`fit`, `model`, `full`, `replaced`, `check`, `sweeps`, `converged`<br>
The TMPinvi result and its diagnostics (`NULL` with `impute = FALSE`).

*An object of class `gras`* (from `gras()`), a list with

`x` : *matrix*<br>
Balanced table.

`converged` : *logical*<br>
`TRUE` for every returned result (failure raises an error).

`iterations` : *integer*<br>
Number of completed sweeps (0 if the seed already meets the totals).

`seed_error`, `error` : *numeric*<br>
Largest scaled gap of the seed and of the result.

`row_error`, `col_error` : *numeric*<br>
Largest absolute row and column gaps of the result.

Row and column names of the seed or prior are kept in `x`, `x_seed` and `data`.

### Methods

`print(<igras>)`, `print(<gras>)`<br>
Print the kind of seed, one GRAS line (sweeps, scaled errors and absolute gaps) and the balanced table.

`summary(<igras>, i = NULL)`<br>
The TMPinvi summary (block `i` of a reduced model) followed by the GRAS line; `"Supplied table (no imputation)"` with `impute = FALSE`.

## Warnings and Troubleshooting

Errors and warnings come from the two stages:

- **Input errors** and **numerical failures** of `igras()` and `gras()` are raised with `stop()`; no table is returned.
- **Exhausting the sweep limit** is an error with the scaled error reached.
- **A missed small total** issues a `warning()` and the table is returned ([Example 3](#3-precision-small-totals-of-large-cells)).
- **Errors and warnings of the first stage** (rtmpinvi, rtmpinv, rclsp) are passed on unchanged; see the rtmpinvi README.

| Message | Cause and remedy |
|---|---|
| seed must be a complete finite numeric matrix matching the margins / with impute=FALSE, ival must be complete, real and finite / targets must be finite numeric vectors / nonfinite margin | A seed or total with `NA`, `Inf` or non-numeric values, or of the wrong size. |
| tolerance must be in (0, 1) / iterations must be a positive integer | Invalid `tolerance` (`gras_tolerance`) or `iterations` (`gras_iterations`). |
| inconsistent grand totals | The row and column totals must have the same sum (within the tolerance). |
| invalid bound / invalid bounds / expected a lower/upper pair / supply one lower/upper pair or one per cell | Malformed bounds or low > high. |
| use FALSE or 'exact' for the standalone diagonal / diagonal bounds must admit zero | `zero_diagonal = TRUE` is a soft TMPinvi prior; GRAS needs `"exact"`, and the diagonal bounds must contain zero. |
| infeasible signs or empty support | A row or column cannot reach its target with the signs and zeros of the seed (e.g. a positive target with only negative or zero cells). Check the seed or the totals. |
| balanced table violates bounds | The balanced table breaks a bound that is not fixed; GRAS cannot impose such bounds. Widen them or fix the cells concerned. |
| all additional arguments must be named / spell out symmetric and bounds in full | Arguments in `...` must be named in full. |
| grouped margins are unsupported / use equality margins without Z or symmetric / cannot balance a fit with replaced cells | Unsupported first-stage options, or a TMPinvi fit with cells set to `replace_value`. |
| impute must be TRUE or FALSE / impute=FALSE accepts no solver options, hooks, update or soft zero_diagonal | Options that require the first stage, used without it. |
| nonfinite GRAS sum / nonfinite margin error / invalid GRAS factor / GRAS lost a free-cell sign / nonfinite cell or lost free-cell sign | The arithmetic left the range of double precision or a cell lost its sign; usually a table with extreme cell ranges. Rescale the data. |
| GRAS did not converge in N sweeps at tolerance T (error E); allow more sweeps or a looser tolerance | Increase `iterations` (`gras_iterations`) or loosen the tolerance; very small tolerances may be unattainable ([Example 4](#4-convergence-and-the-sweep-limit)). |
| Warning: GRAS: row/column i misses its target t by g (…); tighten the tolerance if such totals matter | A nonzero total missed by at least its own size, accepted because the cells of that line are large. Tighten the tolerance. |

## Limitations

- **Totals, not accuracy.** A balanced table meets its totals; it is not therefore a better estimate of the true table. The result depends on the seed.
- **Ungrouped equality totals.** The first stage must use ungrouped totals (`i`, `j` = 1) without `Z` or `symmetric`; inequality totals are not supported.
- **Bounds are checked only.** Only fixed cells and an exact zero diagonal are imposed during balancing; other bounds are verified on the result.
- **Zeros cannot become nonzero.** A total that needs a cell that is zero in the seed cannot be met (`infeasible signs or empty support`).
- **Relative tolerance.** Small totals of large cells are met only to the precision of the cells ([Stopping and Precision](#stopping-and-precision)).
- **Slow convergence.** Nearly decomposable tables can need many thousands of sweeps.
- **Dense matrices.** All tables are dense base R matrices; the first stage inherits the size limits of rtmpinvi.

## R-Specific Differences

- **Missing cells** are `NA` (pyigras: *np.nan*); indices are 1-based.
- **Errors and warnings** are raised with `stop()` and `warning()`; there are no separate error classes as in Python (*IGRASInputError*, *FloatingPointError*, *RuntimeError*), and the messages are worded for R.
- **Bounds** are a `c(low, high)` pair or a list of pairs with `NA` for an open end (Python: tuples with *None*).
- **`preestimation()`** returns the transformed prior, which replaces `ival` (R has no in-place editing).
- **Results** are lists with `print()` and `summary()` methods; `f$sweeps` and `f$converged` belong to the TMPinvi fit, the GRAS diagnostics are in `f$gras`.
- **Decimal input.** R's decimal parser is not always correctly rounded, so a decimal constant may differ from its Python value in the last bit; the ports return the same tables up to rounding.

## What's New in 1.0.2

Documentation and layout only; numerical results are unchanged.

- This README in the layout of the sibling packages, with a plain-language account of imputation and GRAS, a worked example, a formal statement of the method and runnable examples with their output.
- The help pages (`?igras`, `?gras`, `?print.gras`) follow the layout of the sibling packages.
- Sections on the relation of GRAS to RAS and iterative proportional fitting and on its applications, and Example 8 with the occupational mobility table of Glass (1954).
- Code wrapped at 79–80 columns; comments in US English.

## Citing

If you use iGRAS in your work, please cite the methods:

Temurshoev, U., Miller, R. E., & Bouwmeester, M. C. (2013). A note on the GRAS method. *Economic Systems Research*, *25*(3), 361–367. [https://doi.org/10.1080/09535314.2012.746645](https://doi.org/10.1080/09535314.2012.746645)

Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

and the version of the package you used (`packageVersion("rigras")`):

rigras, version 1.0.2: Imputation-Initialized Generalized RAS [R package]. [https://github.com/econcz/rigras](https://github.com/econcz/rigras)

```bibtex
@article{temurshoev2013gras,
  author  = {Temurshoev, U. and Miller, R. E. and Bouwmeester, M. C.},
  title   = {A Note on the {GRAS} Method},
  journal = {Economic Systems Research},
  year    = {2013},
  volume  = {25},
  number  = {3},
  pages   = {361--367},
  doi     = {10.1080/09535314.2012.746645}
}

@article{bolotov2025clsp,
  author  = {Bolotov, I.},
  title   = {{CLSP}: Linear Algebra Foundations of a Modular Two-Step Convex
             Optimization-Based Estimator for Ill-Posed Problems},
  journal = {Mathematics},
  year    = {2025},
  volume  = {13},
  number  = {21},
  pages   = {3476},
  doi     = {10.3390/math13213476}
}

@software{rigras,
  title   = {rigras: Imputation-Initialized Generalized {RAS}},
  version = {1.0.2},
  url     = {https://github.com/econcz/rigras}
}
```

## Acknowledgments

The preparation of versions 1.0.0 and 1.0.2 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

## Bibliography

Bacharach, M. (1970). *Biproportional Matrices and Input–Output Change*. Cambridge University Press.

Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

Deming, W. E., & Stephan, F. F. (1940). On a least squares adjustment of a sampled frequency table when the expected marginal totals are known. *The Annals of Mathematical Statistics*, *11*(4), 427–444. [https://doi.org/10.1214/aoms/1177731829](https://doi.org/10.1214/aoms/1177731829)

Glass, D. V. (Ed.). (1954). *Social Mobility in Britain*. Routledge & Kegan Paul.

Goodman, L. A. (1979). Simple models for the analysis of association in cross-classifications having ordered categories. *Journal of the American Statistical Association*, *74*(367), 537–552. [https://doi.org/10.1080/01621459.1979.10481650](https://doi.org/10.1080/01621459.1979.10481650)

Junius, T., & Oosterhaven, J. (2003). The solution of updating or regionalizing a matrix with both positive and negative entries. *Economic Systems Research*, *15*(1), 87–96. [https://doi.org/10.1080/0953531032000056954](https://doi.org/10.1080/0953531032000056954)

Mosteller, F. (1968). Association and estimation in contingency tables. *Journal of the American Statistical Association*, *63*(321), 1–28. [https://doi.org/10.1080/01621459.1968.11009219](https://doi.org/10.1080/01621459.1968.11009219)

Stone, R. (1961). *Input–Output and National Accounts*. Organisation for European Economic Co-operation.

Temurshoev, U., Miller, R. E., & Bouwmeester, M. C. (2013). A note on the GRAS method. *Economic Systems Research*, *25*(3), 361–367. [https://doi.org/10.1080/09535314.2012.746645](https://doi.org/10.1080/09535314.2012.746645)

## License

MIT License — see the [LICENSE](https://github.com/econcz/rigras/blob/main/LICENSE) file.
