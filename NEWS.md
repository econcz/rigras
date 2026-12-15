# rigras 1.0.2

Documentation and layout only. Numerical results are unchanged: the same
inputs return the same tables, diagnostics and messages as in 1.0.0.

The preparation of version 1.0.2 — code layout, tests and documentation —
was assisted by Claude (Anthropic), an AI assistant.

## Changed
* The help pages of `gras()` and `igras()` follow the layout of the sibling
  packages: a plain-language account of imputation and GRAS, a worked
  example, the rules for precision, fixed cells, zeros and bounds, the
  limitations and runnable examples. `print.gras()` has its own help page.
* The README follows the same layout, with numbered examples and their
  output, a user reference and a table of messages.
* Code lines are wrapped at 80 columns; comments use US English.

# rigras 1.0.0

First release.

## Added
* `igras()`: Imputation-Initialized Generalized RAS. One ordinary
  `rtmpinvi::tmpinvi()` fit (rtmpinvi 3.1.0 or later) of the complete table,
  followed by one native generalized RAS balancing of the fitted table to the
  row and column totals (Temurshoev, Miller and Bouwmeester, 2013). The
  diagnostics of the first stage are kept unchanged; `update = TRUE` restores
  the observed cells in `data` only.
* `igras(..., impute = FALSE)` skips the first stage and balances a complete
  table directly (pure GRAS).
* `gras()`: standalone signed balancing of a complete table, with optional
  bounds, fixed cells and an exact zero diagonal.
* Stopping is tested at zero and after every completed sweep on the unrounded
  gaps: each absolute row and column gap must not exceed `tolerance` times
  the largest of 1, the absolute target and the largest absolute free cell
  of that row or column, so the tolerance is relative to the size of the
  cells. A small net total of large cells can be missed; a warning is given
  when a nonzero target is missed by at least its own size. The default
  tolerance is 1e-10 and the default limit is 1000 sweeps. Structural zeros,
  the signs of free cells, fixed cells and final bounds are enforced; invalid
  inputs, impossible support, numeric failure and exhausted sweeps are errors.
* Rounding safeguards of the balancer: one scaled geometric mean for two
  opposite cells at zero net, the reciprocal multiplier for negative targets,
  scaled sums and ratios near the limits of double precision, and an exact
  resolution of successive singleton rows and columns that is accepted only
  if all signs and both sets of margins match exactly.
