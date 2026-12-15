## Submission

This is a new package. It estimates a complete signed table from incomplete
cell priors with rtmpinvi (on CRAN, same maintainer) and then balances it to
row and column totals with generalized RAS (Temurshoev, Miller and
Bouwmeester, 2013). Complete tables can also be balanced directly.

## R CMD check results

0 errors | 0 warnings | 2 notes

* New submission. Words the spelling check may flag are the name of the
  method ("RAS") and the surnames in the method reference (Temurshoev,
  Bouwmeester).
* HTML validation was skipped because the local HTML Tidy is too old.
* Checked locally with `R CMD check --as-cran`, including the PDF manual, on
  macOS (arm64), R 4.5.3, rtmpinvi 3.1.0.

## Reverse dependencies

This is a new package, so there are none.
