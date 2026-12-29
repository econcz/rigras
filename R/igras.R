#' Impute missing cells with TMPinvi and balance the table by generalized
#' RAS (iGRAS)
#'
#' @description
#' \code{igras()} completes a signed table with known row and column totals
#' in two stages. First, \code{\link[rtmpinvi]{tmpinvi}()} is called once
#' to estimate the missing cells (and to adjust the observed ones, which it
#' treats as soft priors). Second, \code{\link{gras}()} is applied once to
#' the whole fitted table, so that the totals hold within the tolerance
#' while signs, zeros and fixed cells are kept. With \code{impute = FALSE}
#' the first stage is skipped and a complete table is balanced directly
#' (pure GRAS).
#'
#' Since version 2.0 the totals may also be estimates. Given the standard
#' errors of the totals, known sums of some cells (subtotals) and earlier
#' tables, \code{igras()} reconciles these figures, updates the table and
#' returns standard errors and intervals.
#'
#' @details
#' \strong{In plain terms.} Suppose some cells of a table are unknown and
#' others are rough guesses, while the row and column totals are known.
#' \enumerate{
#'   \item \strong{Imputation.} TMPinvi solves for a table that comes close
#'     to the totals and to the observed cells at once. Its result, the
#'     seed \code{x_seed}, has every cell filled in, but its totals are in
#'     general met only approximately.
#'   \item \strong{Balancing.} GRAS then stretches or shrinks each row and
#'     column of the seed (positive cells multiplied, negative cells
#'     divided by a common factor), sweep after sweep, until every total
#'     holds within the tolerance. The result is \code{x}.
#'   \item \strong{Completed data.} With \code{update = TRUE}, \code{data}
#'     is \code{x} with the observed cells put back; its totals then no
#'     longer hold exactly. Otherwise \code{data} equals \code{x}.
#' }
#' Three properties matter most in practice: the balanced table \code{x}
#' meets the totals; it keeps the signs and zeros of the seed and the
#' values of fixed cells; and the observed cells are priors, not
#' constraints, so they may move in both stages.
#'
#' \strong{A worked example.} In the table \code{rbind(c(2.59, -2.53,
#' 3.59), c(NA, -4.91, NA))} with row totals \code{c(8.9, -6.2)} and column
#' totals \code{c(5.4, -6, 3.3)}, two cells are unknown. TMPinvi with
#' \code{r = 1, alpha = 1} gives the seed \code{rbind(c(4, -1.21, 5),
#' c(1.1, -5, -2))}, whose first row adds up to 7.79 instead of 8.9. GRAS
#' balances it in 22 sweeps (at tolerance \code{1e-12}) to
#' \code{rbind(c(4.4, -1, 5.5), c(1, -5, -2.2))}, which meets all totals.
#'
#' \strong{One fit, one balancing.} TMPinvi is called exactly once and its
#' diagnostics and flags are kept unchanged in \code{fit}. For a reduced
#' (block) fit, GRAS is applied once to the whole table after the last
#' block sweep. A fit with replaced cells cannot be balanced and is an
#' error.
#'
#' \strong{Restrictions.} Balancing needs one equality total per row and
#' per column: grouped margins (\code{i} or \code{j} other than 1), slack
#' variables (\code{S}), \code{Z} and \code{symmetric = TRUE} are
#' rejected. Bounds apply to both stages; in GRAS, equal finite bounds fix
#' a cell and other limits are checked, never clipped (with the arguments
#' of version 2.0 they are imposed, see below). \code{zero_diagonal = TRUE}
#' adds a soft prior to the first stage only, while \code{"exact"} fixes the
#' diagonal at zero in both. The precision of the balancing is set by
#' \code{gras_tolerance}; see \strong{Precision} in \code{\link{gras}}.
#'
#' \strong{Uncertain totals and subtotals (version 2.0).} The totals of a
#' new year are often estimates: they contain errors, and their two sums
#' differ. The sum of a few cells (a subtotal) may be known, for example
#' from a survey, and there may be tables of earlier years. The arguments
#' from \code{a_row} to \code{history} take all of this into account. A
#' figure with a small standard error counts for more than a figure with a
#' large one, and a subtotal that is far from all other information loses
#' weight. The earlier tables show how much such tables change in one step;
#' with them, every cell gets a standard error and an interval. This code
#' runs only if one of these arguments is given, or with \code{conflict =
#' "rescale"}. All other calls run the code of version 1.0 and return the
#' same tables up to rounding.
#'
#' \strong{The four steps.} Tables are written as vectors of their cells,
#' row by row. The matrix \eqn{B} adds up the cells to the row and column
#' totals, the matrix \eqn{L} (\code{sub}) to the subtotals. A negative
#' cell enters with its absolute value and with the opposite sign in
#' \eqn{B} and \eqn{L}; a zero stays zero. \eqn{M'} is the transpose and
#' \eqn{M^+} the pseudoinverse of a matrix \eqn{M}.
#' \enumerate{
#'   \item \strong{Complete the older table.} GRAS updates the last earlier
#'     table to the totals of the older one (\code{a_row}, \code{a_col});
#'     the result is \eqn{q}. The unknown cells of \code{ival} minimize the
#'     sum of \eqn{(z - q)^2 / |q|} subject to these totals; known cells
#'     and signs are kept. Without earlier tables or without these totals,
#'     TMPinvi fills in the cells as described above. The completed table
#'     is \eqn{z} (\code{x_seed}).
#'   \item \strong{Reconcile the new totals.} \eqn{b} holds the reported
#'     totals (rows, then columns), \eqn{s} their standard errors and the
#'     diagonal matrix \eqn{S} the squares of \eqn{s}. \eqn{d} is the
#'     difference of the two sums. If
#'     \eqn{d^2 / \sum s^2}{d^2 / sum(s^2)} is larger than 3.84 (1.96
#'     squared), the stated errors are too small for this difference, and
#'     \eqn{S} is multiplied by this ratio (\code{factor}).
#'
#'   \eqn{w} is \eqn{|z|} scaled to the mean of the two new sums,
#'   \eqn{m = B w} and
#'   \eqn{H = B\,\mathrm{diag}(w)\,B'}{H = B diag(w) B'}. The last
#'   earlier table and the older one show the variances of the
#'   logarithmic growth of the row totals and of the column totals (the
#'   squares of \code{tau}, on the diagonal of \eqn{T}; only totals that
#'   are positive in both years count) and the size \eqn{\phi}{phi} of the
#'   errors of an update (\code{phi}). With
#'   \eqn{V_0 = H T H + \phi H}{V0 = H T H + phi H} and
#'   \eqn{Q = (V_0 + S)^+}{Q = (V0 + S)^+} the common growth is
#'   \eqn{g = m'Q b / (m'Q m)} and the reconciled totals are
#'   \eqn{\hat b = g m + V_0 Q (b - g m)}{b^ = g m + V0 Q (b - g m)}: a
#'   compromise between the older totals times \eqn{g} and the reported
#'   ones.
#'
#'   Exact totals that agree are not changed. Exact totals that disagree
#'   are an error, unless \code{conflict = "rescale"} moves both sums to
#'   their mean. Without earlier tables the estimate only closes the gap,
#'   in proportion to the variances.
#'   \item \strong{Update the table.} \code{\link{gras}()} balances \eqn{z}
#'     to \eqn{\hat b}{b^}. The result is \eqn{y}.
#'   \item \strong{Combine the table with the subtotals.} \eqn{c} holds the
#'     reported subtotals, the diagonal matrix \eqn{U} their squared
#'     standard errors and \eqn{V} the covariance matrix of the errors of
#'     \eqn{y} (a cell changes with the variance \eqn{\phi |y|}{phi |y|},
#'     the totals have the errors of step 2, and GRAS is replaced by its
#'     linear approximation). The final table is
#'     \eqn{x = y + K (c - L y)} with \eqn{K = V L' (L V L' + U)^+}. Every
#'     cell keeps its sign, and \code{bounds} are imposed.
#'
#'   With \code{reports = "huber"} the variance \eqn{u^2} of a subtotal
#'   at the distance \eqn{e} from the final table is replaced by
#'   \eqn{u^2 \max(1, |e| / (k u))}{u^2 max(1, |e| / (k u))} with
#'   \eqn{k = 1.345} (Huber, 1964), so that its pull no longer grows with the
#'   distance. With \code{reports = "bounded"} (version 2.1) a subtotal that
#'   is more precise than the updated table has the smaller constant
#'   \eqn{k = \min(1.345, 1.96\,u \sqrt{p})}{k = min(1.345, 1.96 u sqrt(p))},
#'   where \eqn{p} is its diagonal element of
#'   \eqn{P = (L V L' + U)^+}{P = (L V L' + U)^+}. The pull of a single
#'   subtotal then grows only up to a distance of 1.96 joint standard errors
#'   of the report and the updated table. With \code{reports = "gls"} the
#'   stated standard errors are taken literally. Exact subtotals are met
#'   exactly.
#'
#'   If the subtotals contradict the updated table more than all standard
#'   errors allow, a note names the subtotal with the largest distance in
#'   standard errors, given all others. The limit is
#'   \eqn{d' P d > 3.84\,m}{d' P d > 3.84 m} with \eqn{d = c - L y} and
#'   \eqn{m} independent subtotals. The note cannot tell whether a subtotal or
#'   a total is wrong, whether standard errors are too small, or whether the
#'   cells have really changed.
#' }
#'
#' \strong{Standard errors and intervals.} The error of an updated cell of
#' size \eqn{|y|} has the variance \eqn{a |y| + b |y|^2}. One pair \eqn{a},
#' \eqn{b} for all cells is fitted to up to three earlier updates: each
#' known table is updated from the one before it by GRAS with its true
#' totals and compared with the truth. The errors of the completed cells,
#' of the totals and of the common growth are added; the subtotals then
#' reduce the variance by the formulas of step 4. \code{lower} and
#' \code{upper} are the estimate minus and plus 1.96 standard errors for
#' \code{level = 0.95}. The interval of a cell ends at zero or at a bound if
#' it would cross it, because the sign of the cell is known. A cell at a limit
#' has no standard error, and without earlier tables, or if no earlier update
#' can be judged, there are none at all.
#'
#' \strong{Doubtful subtotals (version 2.1).} If a subtotal is far from the
#' updated table, one of the two figures is probably wrong, and one report
#' alone does not show which one. The standard errors of step 4 do not cover
#' this doubt. With \code{doubt = TRUE} three explanations are weighed for
#' every sum: both figures are as good as their standard errors say; a report
#' is wrong; the updated table is wrong there, because the cells have really
#' changed. A wrong figure has one more error with the variance
#' \eqn{99 (v + u^2)}, where \eqn{v} is the variance of the updated sum and
#' \eqn{u^2} the harmonic mean of the variances of its reports. If the two
#' figures are more than ten standard errors apart, this error is as large as
#' their distance, so that a wrong unit does not make correct subtotals
#' doubtful.
#'
#' The prior probability is 0.02 for a wrong report and 0.02 for a wrong sum
#' of the table, as in a model of Taplin and Raftery (1994). If \eqn{u^2} is
#' larger than \eqn{100 v}, the prior odds of a wrong sum of the table are
#' multiplied by \eqn{(100 v / u^2)^2}: a report that says almost nothing
#' changes almost nothing, and if such a report is far from the table, it is
#' more probably the wrong one of the two figures. A report and its sum of the
#' table are never taken as wrong at the same time. All subtotals are judged
#' together, so that two reports of one sum can support each other. Sums that
#' exact totals and exact subtotals tie together count as one sum, with at
#' most 10 reports. If a report has a gross error, its sum of the table counts
#' as right, because the two are never taken as wrong at the same time; other
#' reports of this sum that are far from the table are then called wrong, too.
#' Correct or leave out such a report, and repeat the call.
#'
#' The table does not change. The new variance is the variance of the average
#' of all explanations plus the squared distance of this average from the
#' table. \code{p_report} and \code{p_table} are the probabilities that the
#' report or the sum of the table is wrong. If nothing is unusual, the
#' standard errors change little. If a report is far away, they become much
#' larger: this is a warning, and a person should look at the report. Up to
#' 1,594,323 combinations of explanations are all calculated (13 sums with one
#' report each have as many), of more only the most probable ones; a note
#' tells if the probabilities are then approximate.
#'
#' In a simulation with subtotals wrong by 50%, the 95% intervals of these
#' sums contained the true sum in 83% of the cases (46% without
#' \code{doubt}); if the cells had really changed by 50%, in 82% (39%); if
#' nothing was unusual, in 96% (94%).
#'
#' \strong{Which setting to use.}
#' \itemize{
#'   \item \emph{Standard errors of the totals are known, at least
#'     roughly:} give \code{se_row} and \code{se_col} (one number for all
#'     rows or columns is enough) and, if possible, \code{history}.
#'   \item \emph{Only past revisions of a figure are known:} the 90% quantile
#'     of the absolute revisions divided by 1.645 is a usable standard error.
#'     A revision is the distance between two editions and not from the truth,
#'     so this is a lower limit, and with few revisions it is uncertain.
#'   \item \emph{Some subtotals are doubtful:} keep \code{reports =
#'     "huber"}. The final \code{weight} and the notes show which subtotals
#'     do not fit; \code{doubt = TRUE} also corrects the standard errors.
#'     \code{"bounded"} is a choice for precise subtotals if wrong reports
#'     are more likely than real changes of the cells. If all subtotals and
#'     their standard errors can be trusted, \code{"gls"} takes them
#'     literally.
#'   \item \emph{The totals disagree and no standard errors are known:}
#'     \code{conflict = "rescale"} is a convention, not an estimate. If one
#'     set of totals is better than the other, rough standard errors say
#'     so.
#'   \item \emph{A new total is not known:} give a rough value with a very
#'     large standard error. The total then follows from the other figures.
#'   \item \emph{There are no earlier tables:} totals with standard errors
#'     are still reconciled, but the results have no standard errors.
#'     Subtotals with standard errors need at least one earlier table.
#'   \item \emph{Cells of the older table are missing:} give its own totals
#'     (\code{a_row}, \code{a_col}) and \code{history}.
#'   \item \emph{The totals are exact, agree, and nothing else is known:}
#'     leave the new arguments out.
#' }
#'
#' \strong{Monte Carlo comparison of iGRAS 1.0 to 2.3.}
#' \strong{Which method to use.} Use Huber (the default) if the accuracy of the
#' subtotals is uncertain. Use GLS if their stated standard errors are
#' reliable, and bounded weights if large reporting errors are likely. Use the
#' Bayesian method for prior information or dependent reports. Use the dynamic
#' method to compare plausible changes over time or to select a further
#' measurement, given complete past tables and exact current totals.
#'
#' Mean weighted absolute percentage error (WAPE). On each draw, divide the sum
#' of the absolute cell errors by the sum of the absolute true cell values and
#' multiply by 100. Cases: (1) small errors as stated; (2) large errors as
#' stated; (3) threefold error scale for totals; (4) one total raised by 50%;
#' (5) threefold error scale for subtotals; (6) 30% of subtotals shifted by
#' 50%; (7) exact totals.
#'
#' |iGRAS|(1)|(2)|(3)|(4)|(5)|(6)|(7)|
#' |:--|--:|--:|--:|--:|--:|--:|--:|
#' |1.0|32.59|34.80|39.99|36.59|33.70|33.69|32.48|
#' |2.0 Huber|8.63|9.96|11.18|10.96|10.00|10.50|8.45|
#' |2.0 GLS|8.60|9.95|11.10|10.94|10.28|12.86|8.41|
#' |2.1 Huber|8.63|9.96|11.18|10.96|10.00|10.50|8.45|
#' |2.1 bounded|8.64|9.97|11.20|10.97|9.93|9.93|8.46|
#' |2.2 Bayes|9.75|12.51|11.97|12.72|11.73|13.53|8.54|
#' |2.3 dynamic|9.41|11.06|12.62|12.10|10.55|10.30|9.24|
#'
#' The same 10,240 simulated tables were used for all versions. The table for
#' 1.0 is obtained in one call (CLSP-PI + pure GRAS). Version 2.3 retains the
#' Huber (default), GLS and bounded options of igras. They differ in the
#' treatment of outlying subtotals. Bayes uses the stated standard errors and
#' one historical regime. The dynamic method takes the completed older table
#' and the working totals from steps 1 to 3 of iGRAS, then uses the reported
#' subtotals once. Mean WAPE is calculated on the draws solved by all the
#' methods in each case. The numbers of common draws in cases 1 to 7 are
#' 10,239, 10,239, 10,239, 10,230, 10,239, 10,234, 10,239. GLS gave the lowest
#' mean WAPE in cases 1 to 4 and 7. The bounded method gave the lowest mean in
#' cases 5 and 6, where the errors in the subtotals were larger than stated.
#' The nominal 95% intervals of the dynamic method covered 11.4% to 13.7% of
#' the nonzero true values. They describe uncertainty among the candidate
#' tables with the working totals held fixed. Of 112,640 Bayesian fits in
#' version 2.2, 26 stopped. A separate check of these 26 inputs in version 2.3
#' gave 20 estimates. In six cases the bounds left too little probability for
#' the approximation. The figures retain the original results.
#'
#' \strong{Monte Carlo comparison.} Mean WAPE (the sum of the absolute errors
#' of all cells in percent of the sum of the absolute true values; lower is
#' better) in a simulation with 10,240 draws. Cases: (1) errors as stated,
#' small; (2) errors as stated, large; (3) all totals 3 times worse than
#' stated; (4) one total 50% too high; (5) subtotals 3 times worse than stated;
#' (6) 30% of subtotals wrong by 50%; (7) exact totals.
#'
#' |Method|(1)|(2)|(3)|(4)|(5)|(6)|(7)|
#' |:--|--:|--:|--:|--:|--:|--:|--:|
#' |iGRAS 2.0, huber|8.63|9.96|11.18|10.97|10.00|10.50|8.45|
#' |iGRAS 2.0, gls|8.60<|9.95<|11.10<|10.94<|10.29|12.86|8.42<|
#' |iGRAS 1.0 (CLSP-PI + pure GRAS)|32.58|34.80|39.97|36.60|33.69|33.69|32.48|
#' |GLS balancing|9.37|11.82|11.72|12.35|11.23|13.13|8.65|
#' |Entropy, 3 points|9.90|13.34|18.88|15.41|17.06|23.73|9.67|
#' |Entropy, learned|9.22|11.77|11.61|12.27|11.13|13.02|8.43<|
#' |Gen. cross-entropy|11.06|14.69|20.52|16.04|12.88|12.88|10.81|
#' |KRAS|9.84|13.78|19.72|15.69|17.08|23.87|9.56|
#' |MKRAS|9.03|12.20|17.38|13.32|10.61|10.61|8.82|
#' |MR-GRAS|9.48|12.62|17.91|13.80|12.28|15.08|9.28|
#'
#' \code{=} marks a tie with iGRAS 2.0, huber (within 2 Monte Carlo standard
#' errors), \code{<} a method that is more accurate. iGRAS 1.0 fills in the
#' missing cells by convex least squares programming with prior information
#' (CLSP-PI) and balances the completed table by pure GRAS. It is used in one
#' call: the missing cells are filled in from the new totals. In a check with
#' 640 draws of case 1 its WAPE fell from 32.8 to 14.3 when the older table was
#' first completed to its own totals. A new table is estimated from an older
#' table with missing cells, three earlier tables, and totals and subtotals
#' with errors; seed 62000000, December 26, 2026, rigras 2.0.0. Results on
#' simulated tables need not hold for a given real table. The README has the
#' design, the differences with their standard errors and the coverage of the
#' intervals.
#'
#' \strong{Relation to other methods.} Steps 2 and 4 adjust accounts by the
#' reliability of their entries, an idea of Stone, Champernowne and Meade
#' (1942). IGRAS of Huang, Kobayashi and Tanji (2008) means "Improved GRAS"
#' and is a different method. The README
#' (\url{https://github.com/econcz/rigras}) has all rules in detail, a worked
#' example with its output, a Monte Carlo comparison with other methods and
#' the literature.
#'
#' Version 2.3.0 of \pkg{rigras} implements the methodology of version
#' 2.3.0 of the Python package \pkg{pyigras}; the ports return the same
#' tables up to rounding.
#'
#' \strong{Applications.} Typical applications are the updating of input-output
#' tables and social accounting matrices to new totals (pure GRAS with the
#' base-year table as the seed), the completion of partially observed supply and
#' use tables, regional tables and trade matrices, and the raking of contingency
#' tables. For a nonnegative seed GRAS is classical RAS, i.e. iterative
#' proportional fitting (Deming and Stephan, 1940).
#'
#' @param b_row,b_col numeric vectors.
#'   Row totals, then column totals, in table order. They are passed to
#'   both stages.
#'
#' @param ival numeric matrix or data frame, default = \code{NULL}.
#'   The prior table, with \code{NA} for unknown cells. With
#'   \code{impute = FALSE} it is the seed and must be complete. With the
#'   arguments of version 2.0 it is the table of the older year.
#'
#' @param ... named arguments for \code{\link[rtmpinvi]{tmpinvi}()}, such
#'   as \code{alpha = 1} for an L2 fit, \code{r}, \code{reduced = c(3, 3)}
#'   or \code{sweep_limit}. Grouped margins, slack variables, \code{Z} and
#'   \code{symmetric = TRUE} are incompatible with balancing.
#'
#' @param i,j integer scalars, default = \code{1L}.
#'   Group sizes of the margins. Both must be 1 (one total per row and
#'   column).
#'
#' @param bounds \code{NULL}, a pair \code{c(low, high)}, a list of pairs or
#'   a two-column matrix, default = \code{NULL}.
#'   One pair for all cells or one per cell in row-major order. Use
#'   \code{NA} (or \code{NULL} inside a list pair) for an open side. Equal
#'   finite bounds fix a cell. Other limits are checked after balancing,
#'   never clipped; with the arguments of version 2.0 they are imposed on
#'   the final table.
#'
#' @param ibounds \code{NULL}, bounds as in \code{bounds}, or a function,
#'   default = \code{NULL}.
#'   Bounds that override \code{bounds}. A function receives the processed
#'   prior (after \code{preestimation}) and returns the bounds.
#'
#' @param preestimation,postestimation functions or \code{NULL}, default =
#'   \code{NULL}.
#'   TMPinvi hooks. The first may return a transformed prior. The second
#'   receives the seed model, or a model and its one-based index for each
#'   block of the final sweep.
#'
#' @param update logical scalar, default = \code{FALSE}.
#'   If \code{TRUE}, the observed prior cells are restored in \code{data}
#'   only. This can disturb its totals; \code{x} always holds the balanced
#'   table.
#'
#' @param zero_diagonal \code{FALSE}, \code{TRUE} or \code{"exact"},
#'   default = \code{FALSE}.
#'   \code{TRUE} adds a soft zero prior on the diagonal in the first stage;
#'   \code{"exact"} fixes the diagonal at zero in both stages.
#'
#' @param gras_tolerance,gras_iterations numeric scalar, default =
#'   \code{1e-10}, and integer scalar, default = \code{1000L}.
#'   Relative tolerance and sweep limit of \code{\link{gras}()}, separate
#'   from the options of the first stage. A small net total of large cells
#'   can be missed; see \strong{Precision} in \code{\link{gras}}.
#'
#' @param impute logical scalar, default = \code{TRUE}.
#'   If \code{FALSE}, skip TMPinvi and balance \code{ival} itself (pure
#'   GRAS). \code{ival} must then be complete, and its zeros are
#'   structural. Bounds and \code{zero_diagonal = "exact"} still apply.
#'   \code{i}, \code{j}, solver options, hooks, \code{update} and the soft
#'   \code{zero_diagonal = TRUE} belong to the first stage and are errors.
#'   \code{fit} and the fields taken from it are \code{NULL}.
#'
#' @param a_row,a_col numeric vectors or \code{NULL}, default =
#'   \code{NULL}.
#'   Row and column totals of the older table \code{ival}. Give them if
#'   \code{ival} has unknown cells and \code{history} is given: without them
#'   the cells are filled in as in version 1.0 and the earlier tables are not
#'   used. A complete \code{ival} has its own totals.
#'
#' @param se_row,se_col numeric vectors, single numbers or \code{NULL},
#'   default = \code{NULL}.
#'   Standard errors of the new totals \code{b_row} and \code{b_col}, in the
#'   units of the table. \code{0} or \code{NULL} means exact.
#'
#' @param b_sub,se_sub numeric vectors or \code{NULL}, default =
#'   \code{NULL}.
#'   Known sums of some cells of the new table (subtotals) and their standard
#'   errors (one number for all is enough). \code{0} or \code{NULL} means
#'   exact.
#'
#' @param sub numeric or logical matrix or \code{NULL}, default =
#'   \code{NULL}.
#'   The cells of each subtotal: one row per subtotal and one column per
#'   cell, with 1 for the cells that belong to it. The cells are taken row by
#'   row, as in \code{bounds}.
#'
#' @param history list of matrices or \code{NULL}, default = \code{NULL}.
#'   Earlier complete tables with the same rows and columns, oldest first and
#'   equally spaced in time; the last one is one step before \code{ival}. The
#'   last three are used.
#'
#' @param reports \code{"huber"} (default), \code{"gls"} or
#'   \code{"bounded"}.
#'   Weights of the uncertain subtotals. With \code{"huber"} a subtotal that
#'   is far from the rest of the information loses weight; with \code{"gls"}
#'   the stated standard errors are taken literally. \code{"bounded"} (version
#'   2.1) also limits the pull of very precise subtotals.
#'
#' @param conflict \code{"error"} (default) or \code{"rescale"}.
#'   What to do if all totals are exact but their two sums differ. With
#'   \code{"rescale"} both sums are moved to their mean.
#'
#' @param level numeric scalar in (0, 1), default = \code{0.95}.
#'   Level of the intervals \code{lower} and \code{upper}.
#'
#' @param doubt logical scalar, or one or two numbers from 0 to 0.5, default =
#'   \code{FALSE}.
#'   If \code{TRUE}, the standard errors also cover the doubt whether a
#'   subtotal or the updated table is wrong where the two are far apart
#'   (version 2.1, see \strong{Doubtful subtotals}); the table does not
#'   change. The prior probabilities of a wrong report and of a wrong sum of
#'   the table are 0.02 and 0.02. Two numbers replace them, one number
#'   replaces both. 0 means that this figure is never wrong.
#'
#' @param object,x an \code{"igras"} (or \code{"summary.igras"}) object.
#'
#' @return
#' An object of class \code{"igras"}, a list with the elements
#' \describe{
#'   \item{\code{call}}{The matched call.}
#'   \item{\code{x_seed}}{The seed: the TMPinvi fit, or the supplied table
#'     when \code{impute = FALSE}.}
#'   \item{\code{x}}{The balanced table.}
#'   \item{\code{data}}{The completed data: \code{x}, or \code{x} with the
#'     observed cells restored when \code{update = TRUE}.}
#'   \item{\code{fit}}{The unmodified TMPinvi result (\code{NULL} without
#'     imputation).}
#'   \item{\code{gras}}{The \code{"gras"} result of the balancing stage
#'     (see \code{\link{gras}}).}
#'   \item{\code{full}, \code{model}, \code{replaced}, \code{sweeps},
#'     \code{converged}, \code{check}}{Copies of the fields of \code{fit}
#'     (\code{NULL} without imputation).}
#' }
#' If one of the arguments from \code{a_row} to \code{history} is used, or
#' \code{conflict = "rescale"}, the list also has
#' \describe{
#'   \item{\code{se}, \code{lower}, \code{upper}}{Standard errors and
#'     intervals of the cells; \code{NA} for a cell at a limit and without
#'     earlier tables.}
#'   \item{\code{reconcile}}{A list. \code{rows}, \code{cols} and
#'     \code{subtotals} are data frames with the given value, its stated
#'     standard error, the estimate, its change in stated standard errors,
#'     its new standard error and its interval; \code{subtotals} also has the
#'     final weight (1 = as stated) and, with \code{doubt}, the probabilities
#'     \code{p_report} and \code{p_table} that the report or the sum of the
#'     table is wrong. \code{g} is the common growth of the
#'     totals, \code{tau} the standard deviations of the growth of row and
#'     column totals, \code{phi} the size of the update errors (\code{NA} if
#'     it is unknown), \code{a} and \code{b} the variance law
#'     \code{a|x| + b x^2} of a cell, \code{factor} the number by which the
#'     stated variances of the totals were multiplied, \code{updates} the
#'     number of earlier updates used, \code{held} the number of cells at a
#'     limit, \code{rounds} the number of rounds of the weights and
#'     \code{doubt} the two prior probabilities (\code{NULL} if this option is
#'     off). \code{notes} lists every fallback and the subtotals that do not
#'     fit.}
#' }
#' In this case \code{x_seed} is the completed older table, \code{gras} the
#' balancing to the reconciled totals and \code{x} the final table.
#' \code{print()} then shows what was reconciled and learned and the final
#' table, \code{summary()} also the totals and subtotals.
#'
#' The seed and balanced tables inherit the dimension names of the
#' processed prior. \code{summary(f, i = 1)} reports block \code{i} of the
#' TMPinvi fit and the balancing; \code{print()} shows the balancing.
#' Errors of the first stage are passed on; errors and warnings of the
#' balancing are described in \code{\link{gras}}.
#'
#' @section Limitations:
#' \itemize{
#'   \item \strong{Totals, not accuracy.} Balanced totals do not establish
#'     that individual cells are right.
#'   \item \strong{Ungrouped equality totals.} One total per row and per
#'     column; no slack variables, \code{Z} or \code{symmetric}.
#'   \item \strong{Zeros stay zero.} A zero of the seed (including one
#'     produced by TMPinvi) cannot become nonzero in GRAS.
#'   \item \strong{Relative tolerance.} Small totals of large cells are met
#'     only to the precision of those cells.
#' }
#' With the arguments of version 2.0:
#' \itemize{
#'   \item \strong{Stated errors.} Standard errors and intervals are valid
#'     only if the stated standard errors are.
#'   \item \strong{Approximation.} They rest on a linear approximation of
#'     GRAS and on one variance law, learned from at most three earlier
#'     updates. The estimate is optimal only for the linearized model with
#'     known variances.
#'   \item \strong{Gross errors.} \code{"gls"} is sensitive to wrong
#'     subtotals. \code{"huber"} is less so, but not immune; its standard
#'     errors are approximate, because the final weights are treated as
#'     known, and the errors of the subtotals must be independent.
#'     \code{"bounded"} limits the harm of a precise wrong subtotal further,
#'     but a right one that shows a real change of the cells loses weight in
#'     the same way, and it does not help where two subtotals contradict each
#'     other. A subtotal with the standard error 0 has no limit.
#'   \item \strong{Doubt.} \code{doubt} does not make the table more exact.
#'     It does not see a wrong subtotal near the updated table, it believes
#'     two subtotals with the same mistake, and its probabilities are rough.
#'   \item \strong{Cells at a limit.} They have no standard error.
#'   \item \strong{Earlier tables.} They must be complete and equally spaced
#'     in time, the last one one step before \code{ival}. If none of the
#'     earlier updates has an error, \eqn{a = b = 0} and the standard errors
#'     come only from the totals and subtotals.
#'   \item \strong{Length of the update.} The standard errors are meant for a
#'     new table that is about as far from the older one as the earlier tables
#'     are from each other. In a test with yearly tables the 95% intervals of
#'     the cells held in 91% of the cases for a new table three years away and
#'     in 86% for five years. Earlier tables as far apart as the new one did
#'     not help: the intervals held in 97 to 98% of the cases, but they were
#'     two to three times as wide, and the table did not become more exact.
#'   \item \strong{Signs and zeros.} Those of the older table do not change.
#' }
#'
#' @references
#' Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular
#' Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems.
#' \emph{Mathematics}, \emph{13}(21), 3476. \doi{10.3390/math13213476}
#'
#' Deming, W. E., & Stephan, F. F. (1940). On a Least Squares Adjustment of a
#' Sampled Frequency Table When the Expected Marginal Totals Are Known.
#' \emph{The Annals of Mathematical Statistics}, \emph{11}(4), 427--444.
#' \doi{10.1214/aoms/1177731829}
#'
#' Huang, W., Kobayashi, S., & Tanji, H. (2008). Updating an Input-Output
#' Matrix with Sign-preservation: Some Improved Objective Functions and
#' their Solutions. \emph{Economic Systems Research}, \emph{20}(1), 111--123.
#' \doi{10.1080/09535310801892082}
#'
#' Huber, P. J. (1964). Robust Estimation of a Location Parameter. \emph{The
#' Annals of Mathematical Statistics}, \emph{35}(1), 73--101.
#' \doi{10.1214/aoms/1177703732}
#'
#' Stone, R., Champernowne, D. G., & Meade, J. E. (1942). The Precision of
#' National Income Estimates. \emph{The Review of Economic Studies},
#' \emph{9}(2), 111--125. \doi{10.2307/2967664}
#'
#' Taplin, R. H., & Raftery, A. E. (1994). Analysis of Agricultural Field
#' Trials in the Presence of Outliers and Fertility Jumps. \emph{Biometrics},
#' \emph{50}(3), 764--781. \doi{10.2307/2532790}
#'
#' Temurshoev, U., Miller, R. E., & Bouwmeester, M. C. (2013). A Note on the
#' GRAS Method. \emph{Economic Systems Research}, \emph{25}(3), 361--367.
#' \doi{10.1080/09535314.2012.746645}
#'
#' @seealso \code{\link{gras}} for the balancing stage alone,
#'   \code{\link[rtmpinvi]{tmpinvi}} for the imputation stage,
#'   \code{\link{igras_reduced}} for both stages in blocks,
#'   \code{\link{igras_bayes}} for Bayesian estimation and
#'   \code{\link{igras_dynamic}} for changes over time.
#'
#' @examples
#' # A 2 x 3 table: two cells unknown (NA), the others observed
#' v     <- rbind(c(2.59, -2.53, 3.59), c(NA, -4.91, NA))
#' b_row <- c(8.9, -6.2)                    # row totals
#' b_col <- c(5.4, -6, 3.3)                 # column totals
#'
#' f <- igras(b_row, b_col, v, r = 1, alpha = 1, update = TRUE,
#'            gras_tolerance = 1e-12)
#' round(f$x_seed, 4)                       # seed from TMPinvi
#' round(f$x, 4)                            # balanced table
#' round(f$data, 4)                         # observed cells restored
#' rowSums(f$x)
#' colSums(f$x)
#' f                                        # balancing diagnostics
#'
#' # Pure GRAS of a complete table
#' seed <- rbind(c(4, -1, 3), c(1, -5, -2))
#' igras(c(13.75, -8.5), c(8.5, -5.25, 2), seed, impute = FALSE)$x
#'
#' # Version 2.0: totals with errors that disagree (sums 411 and 405), one
#' # subtotal (cells 4 and 5, row by row) and three earlier tables
#' earlier <- list(
#'   rbind(c(20, 90, 40), c(10, 45, 100), c(-4, 12, 15)),
#'   rbind(c(21.3, 93, 41), c(11.7, 50.3, 102.7), c(-4.3, 12.3, 16.3)),
#'   rbind(c(23, 97.8, 43), c(11.6, 52.4, 110.5), c(-4.6, 13.2, 18.2)))
#' older <- rbind(c(23.8, 100.2, 48.1), c(13, 56.1, 114), c(-5.3, 15, 19.4))
#' f <- igras(c(191, 189, 31), c(34, 179, 192), older, history = earlier,
#'            se_row = c(4, 3, 1), se_col = c(1, 2, 2), b_sub = 70,
#'            se_sub = 1, sub = rbind(c(0, 0, 0, 1, 1, 0, 0, 0, 0)))
#' f                                        # what was learned, final table
#' f$reconcile$rows                         # given and reconciled totals
#' round(f$lower, 1)                        # intervals of the cells
#' round(f$upper, 1)
#' @export
igras <- function(b_row, b_col, ival=NULL, ..., i=1L, j=1L,
                  ibounds=NULL, bounds=NULL,
                  preestimation=NULL, postestimation=NULL, update=FALSE,
                  zero_diagonal=FALSE, gras_tolerance=1e-10,
                  gras_iterations=1000L, impute=TRUE,
                  a_row=NULL, a_col=NULL, se_row=NULL, se_col=NULL,
                  b_sub=NULL, se_sub=NULL, sub=NULL, history=NULL,
                  reports=c("huber", "gls", "bounded"),
                  conflict=c("error", "rescale"), level=0.95, doubt=FALSE) {
  reports <- .choice(reports, c("huber", "gls", "bounded"), "reports")
  conflict <- .choice(conflict, c("error", "rescale"), "conflict")
  if (!is.numeric(level) || length(level) != 1L ||
      !isTRUE(level > 0 && level < 1))
    stop("level must be a number between 0 and 1")
  level <- as.numeric(level)
  doubt <- .shares(doubt)
  # Without a new argument the code of version 1.0 runs.
  extended <- conflict == "rescale" ||
    !all(vapply(list(a_row, a_col, se_row, se_col, b_sub, se_sub, sub,
                     history), is.null, logical(1L)))
  if (!extended) .controls(b_row, b_col, gras_tolerance, gras_iterations)
  opts <- list(...)
  if (length(opts) && (is.null(names(opts)) || any(names(opts) == "")))
    stop("all additional arguments must be named")
  # TMPinvi forwards ... with do.call(). A partial name like sym or bou
  # could otherwise introduce a restriction only the first stage sees.
  if (length(opts) && any(vapply(names(opts), function(n)
      n != "symmetric" &&
        (startsWith("symmetric", n) || startsWith("bounds", n)),
      logical(1L))))
    stop("spell out symmetric and bounds in full")
  if (!is.numeric(i) || !is.numeric(j) || !isTRUE(i == 1) || !isTRUE(j == 1))
    stop("grouped margins are unsupported")
  if (!is.null(opts[["Z"]]) || any(opts[["S"]] != 0) ||
      isTRUE(as.logical(opts[["symmetric"]])))
    stop("use equality margins without Z or symmetric")
  fields <- c("full", "model", "replaced", "sweeps", "converged", "check")
  if (!isTRUE(impute) && !isFALSE(impute))
    stop("impute must be TRUE or FALSE")
  if (extended) {
    fit <- function(r, c, hook)
      rtmpinvi::tmpinvi(b_row=r, b_col=c, ival=ival, ..., ibounds=hook,
                        preestimation=preestimation,
                        postestimation=postestimation, update=update,
                        zero_diagonal=zero_diagonal)
    limits <- function(v) if (is.null(ibounds)) bounds else
                          if (is.function(ibounds)) ibounds(v) else ibounds
    solver <- length(opts) || !missing(i) || !missing(j) ||
      !is.null(preestimation) || !is.null(postestimation)
    return(.reconcile(match.call(), b_row, b_col, ival, fit, limits, solver,
                      !is.null(preestimation), impute, update, zero_diagonal,
                      gras_tolerance, gras_iterations, a_row, a_col, se_row,
                      se_col, b_sub, se_sub, sub, history, reports, conflict,
                      level, doubt))
  }
  if (!impute) {
    if (length(opts) || !missing(i) || !missing(j) ||
        !is.null(preestimation) || !is.null(postestimation) ||
        !isFALSE(update) ||
        !(isFALSE(zero_diagonal) || identical(zero_diagonal, "exact")))
      stop(paste("impute=FALSE accepts no solver options, hooks, update",
                 "or soft zero_diagonal"))
    seed <- if (is.data.frame(ival)) as.matrix(ival) else ival
    if (!is.matrix(seed) || !is.numeric(seed) || !all(is.finite(seed)))
      stop("with impute=FALSE, ival must be complete, real and finite")
    storage.mode(seed) <- "double"
    limits <- if (is.null(ibounds)) bounds else
              if (is.function(ibounds)) ibounds(seed) else ibounds
    g <- gras(seed, b_row, b_col, gras_tolerance, gras_iterations, limits,
              zero_diagonal)
    return(structure(c(list(call=match.call(), x_seed=seed, x=g$x, data=g$x,
                            fit=NULL, gras=g),
                       structure(vector("list", length(fields)), names=fields)),
                     class="igras"))
  }
  # TMPinvi invokes this hook once, after normalizing and processing ival.
  prior <- limits <- NULL
  resolve <- function(v) {
    prior <<- v
    limits <<- if (is.null(ibounds)) bounds else
               if (is.function(ibounds)) ibounds(v) else ibounds
    limits
  }
  fit <- rtmpinvi::tmpinvi(b_row=b_row, b_col=b_col, ival=ival, ...,
                           ibounds=resolve, preestimation=preestimation,
                           postestimation=postestimation, update=update,
                           zero_diagonal=zero_diagonal)
  if (any(fit$replaced)) stop("cannot balance a fit with replaced cells")
  seed <- .denoised(fit$x, prior)
  if (!is.null(dimnames(prior))) dimnames(seed) <- dimnames(prior)
  g <- gras(seed, b_row, b_col, gras_tolerance, gras_iterations, limits,
            if (identical(zero_diagonal, "exact")) "exact" else FALSE)
  data <- g$x
  if (isTRUE(as.logical(update)) && !is.null(prior)) {
    data <- prior
    data[is.na(prior)] <- g$x[is.na(prior)]
  }
  structure(c(list(call=match.call(), x_seed=seed, x=g$x, data=data,
                   fit=fit, gras=g), fit[fields]), class="igras")
}

#' @rdname igras
#' @export
print.igras <- function(x, ...) {
  if (!is.null(x$reconcile)) {
    .print_reconcile(x$reconcile)
    print(x$x, ...)
    return(invisible(x))
  }
  if (is.null(x$fit)) cat("iGRAS: supplied table (no imputation)\n")
  else cat("iGRAS: TMPinvi", if (x$full) "full" else "reduced", "seed\n")
  print(x$gras, ...)
  invisible(x)
}

#' @rdname igras
#' @export
summary.igras <- function(object, i=NULL, ...) {
  s <- list(seed=if (!is.null(object$fit)) summary(object$fit, i=i, ...),
            gras=object$gras)
  if (!is.null(object$reconcile)) s$reconcile <- object$reconcile
  structure(s, class="summary.igras")
}

#' @rdname igras
#' @export
print.summary.igras <- function(x, ...) {
  if (!is.null(x$reconcile)) {
    .print_reconcile(x$reconcile)
    for (part in c("rows", "cols", "subtotals"))
      if (nrow(x$reconcile[[part]])) {
        cat("\n", part, "\n", sep="")
        print(x$reconcile[[part]], ...)
      }
    return(invisible(x))
  }
  if (is.null(x$seed)) cat("Supplied table (no imputation)\n")
  else {
    cat("TMPinvi (before balancing)\n")
    print(x$seed, ...)
  }
  print(x$gras, ...)
  invisible(x)
}
