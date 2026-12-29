#' Certification data for iGRAS
#'
#' The inputs and expected results of 233 calls, one value per row. The
#' same calls are used to check the implementations in the other languages.
#'
#' @format A data frame with 67,633 rows and seven variables:
#' \describe{
#'   \item{suite}{Set of checks: reconcile (28 calls), corrections (97)
#'     or doubt (108).}
#'   \item{case}{Name of the call within the set of checks.}
#'   \item{name}{Input or expected result. The latter usually begins
#'     with \code{out_}.}
#'   \item{k}{Index of the earlier table, or zero.}
#'   \item{i, j}{Row and column, numbered from one.}
#'   \item{value}{Numerical value, or \code{NaN} for a missing value.}
#' }
#' @examples
#' data(igras_checks)
#' with(igras_checks, table(unique(data.frame(suite, case))$suite))
"igras_checks"
