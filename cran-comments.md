## Submission status

Version 2.3.0 has not been submitted to CRAN. On December 29, 2026,
version 1.0.2 was still in the incoming queue for new packages.

## R CMD check results

0 errors | 0 warnings | 2 notes

I ran `R CMD check --as-cran` on macOS (arm64) with R 4.5.3. The examples,
the tests and the PDF manual passed.

* The incoming check identified a new submission. The connection closed
  during the TLS check of DOI 10.1214/aoms/1177703732. I verified the DOI
  of Huber (1964) separately in Crossref.
* HTML validation was skipped because the local HTML Tidy was too old.
  Checking the rendering of formulas requires the optional package 'V8',
  which was unavailable.

## Reverse dependencies

There are no reverse dependencies on CRAN.
