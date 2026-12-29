# The 2.1 prediction never sees a noisy observation. With any noisy margin,
# use the previous year's margins for completion and leave all current
# margins to the hard constraints or the likelihood, respectively.
predict_table <- function(ival, a_row, a_col, history, o, zero_diagonal,
  reduced) {
  nr <- nrow(ival)
  nc <- ncol(ival)
  exact <- all(o$exact[seq_len(nr + nc)])
  check(is.null(a_row) == is.null(a_col), "Supply a_row and a_col together")
  if (exact) {
    r <- o$b[seq_len(nr)]
    c <- o$b[nr + seq_len(nc)]
  } else {
    check(!anyNA(ival) || !is.null(a_row),
       "Give older totals to complete ival without using noisy margins twice")
    r <- if (is.null(a_row)) rowSums(ival) else a_row
    c <- if (is.null(a_col)) colSums(ival) else a_col
  }
  if (!is.null(reduced)) {
    phi <- NA_real_
    notes <- character()
    if (!is.null(history)) {
      check(!anyNA(ival) || !is.null(a_row),
        "Reduced history needs older totals")
      seed <- igras(b_row=if (is.null(a_row)) rowSums(ival) else a_row,
        b_col=if (is.null(a_col)) colSums(ival) else a_col, ival=ival,
        a_row=a_row, a_col=a_col, history=history, se_row=0,
          zero_diagonal=zero_diagonal)
      ival <- seed$x_seed
      phi <- seed$reconcile$phi
      notes <- seed$reconcile$notes
    }
    fit <- tile_fit(ival, r, c, a_row, a_col, reduced, identical(zero_diagonal,
      "exact"), exact)
    return(list(center=fit$x, seed=fit$x_seed, phi=phi, reduction=fit$reduction,
          notes=notes,
            route=if (exact) "Reduced GRAS" else "Reduced older table"))
  }
  seed <- igras(b_row = r, b_col = c, ival = ival, a_row = a_row,
             a_col = a_col, history = history, se_row = 0,
             zero_diagonal = zero_diagonal)
  list(center = if (exact) seed$gras$x else seed$x_seed, seed = seed$x_seed,
    phi = seed$reconcile$phi, route = if (exact) "GRAS at exact margins"
    else "older table before noisy margins", notes = seed$reconcile$notes)
}

prepare_normal <- function(prior, base, unit) {
  dims <- dim(base$center)
  m <- if (is.null(prior$mean)) cells(base$center) else
    cell_values(prior$mean, dims, "Prior mean", FALSE)
  shift <- cell_values(prior$shift, dims, "shift")
  inflation <- cell_values(prior$inflation, dims, "inflation")
  check(all(inflation >= 1), "Change inflation must be at least one")
  if (!is.null(prior$directions)) {
    D <- do.call(cbind, lapply(prior$directions, function(x)
      cell_values(x, dims, "Prior direction", FALSE) / unit))
    check(all(is.finite(D * inflation)) &&
       all(colSums(abs(D)) > 0), "Each direction must be finite and nonzero")
    return(list(mean = m / unit, shift = shift / unit, D = D,
          inflation = inflation, rule = "supplied directions"))
  }
  if (!is.null(prior$sd)) {
    sd <- cell_values(prior$sd, dims, "Prior sd")
    rule <- "supplied"
  } else if (isTRUE(is.finite(base$phi) && base$phi > 0)) {
    sd <- sqrt(base$phi) * sqrt(abs(m))
    rule <- "historical phi"
  } else {
    sd <- 0.1 * abs(m)
    rule <-
      "illustrative 10% of absolute prediction (no positive historical phi)"
  }
  check(all(sd >= 0) && all(is.finite(sd * inflation)),
     "Prior SD must be nonnegative and finite under both regimes")
  list(mean = m / unit, sd = sd / unit, shift = shift / unit,
    inflation = inflation, rule = rule)
}

# Separate research interface. This is intentionally not an 'igras' object:
# intervals are marginal posterior quantiles, not estimate +/- a multiple of SE.
#' Estimate a balanced table under posterior expected WAPE
#'
#' Combines a prior for the table with noisy or exact observations. The
#' decision minimizes posterior expected weighted absolute percentage error
#' subject to exact equations, signs and bounds. Model risks depend on the
#' specified prior and observation errors.
#'
#' @param b_row,b_col Current row and column totals.
#' @param ival Numeric matrix of earlier cells. Use \code{NA} for missing
#'   entries.
#' @param a_row,a_col Earlier row and column totals. Supply both or neither.
#' @param history List of earlier complete matrices in chronological order.
#' @param se_row,se_col Standard errors of current margins. Omitted or zero
#'   means exact.
#' @param sub Matrix of subtotal masks, one per row, with the cells in row
#'   order.
#' @param b_sub,se_sub Reported subtotals and standard errors. A zero error
#'   fixes the sum.
#' @param bounds Lower and upper cell limits, one pair or one pair per cell in
#'   row order.
#' @param zero_diagonal Set to \code{"exact"} to impose zero diagonal entries.
#' @param prior A \code{\link{table_prior}} or \code{\link{scenario_prior}}.
#' @param source Source identifiers for subtotals or for all rows, columns and
#'   subtotals.
#' @param report_id Identifiers distinguishing separate reports from the same
#'   source.
#' @param reliability Source error settings from \code{\link{source_prior}}.
#' @param level Probability covered by each marginal credible interval.
#' @param order Quadrature order for a continuous model with up to four free
#'   directions.
#' @param keep Retain the posterior support where available.
#' @param scalable Use the joint large-table approximation for a continuous
#'   prior with diagonal cell variances. Omit \code{directions}, \code{order}
#'   and \code{keep}.
#' @param reduced Optional two-element block size as in
#'   \code{\link{igras_reduced}}.
#' @details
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
#' @return A list including the balanced decision \code{x}, posterior
#'   \code{mean}, \code{sd}, \code{lower}, \code{upper}, \code{expected_wape}
#'   (percentages for the decision and mean), \code{totals}, \code{sources} and
#'   \code{diagnostics}.
#' @importFrom stats dnorm pnorm qnorm plogis integrate uniroot
#' @examples
#' old <- matrix(c(60,40,40,60), 2)
#' s <- c(100,100)
#' fit <- igras_bayes(s, s, old, sub = matrix(c(1,0,0,0), 1),
#'                    b_sub = 65, se_sub = 2, prior = table_prior(sd = 4))
#' fit$x
#' @export
igras_bayes <- function(b_row, b_col, ival, a_row = NULL, a_col = NULL,
            history = NULL, se_row = NULL, se_col = NULL,
            sub = NULL, b_sub = NULL, se_sub = NULL,
            bounds = NULL, zero_diagonal = FALSE,
            prior = table_prior(), source = NULL, report_id = NULL,
            reliability = source_prior(), level = 0.95,
            order = NULL, keep = FALSE, scalable = FALSE, reduced = NULL) {
  check(requireNamespace("rtmpinvi", quietly = TRUE) &&
     utils::packageVersion("rtmpinvi") >= "3.1.0", "Requires rtmpinvi >= 3.1.0")
  check(requireNamespace("highs", quietly = TRUE) &&
     requireNamespace("Matrix", quietly = TRUE), "Install highs and Matrix")
  if (is.data.frame(ival)) ival <- as.matrix(ival)
  check(is.matrix(ival) && is.numeric(ival) && length(ival) &&
     !any(is.infinite(ival)) && !any(is.nan(ival)),
     "ival must be a nonempty numeric matrix; use NA for missing cells")
  check(identical(zero_diagonal, FALSE) || identical(zero_diagonal, "exact"),
     "Use FALSE or 'exact' for zero_diagonal")
  level <- scalar(level, "level", 0, 1)
  check(level > 0 && level < 1, "level must be strictly between zero and one")
  check(isTRUE(keep) || isFALSE(keep), "keep must be TRUE or FALSE")
  finite <- inherits(prior, "igras_scenario_prior")
  check(isTRUE(scalable) || isFALSE(scalable), "scalable must be TRUE or FALSE")
  if (scalable) check(!finite && is.null(prior$directions) && is.null(order) &&
    !keep,
           "scalable requires cell SDs, no integration order and keep=FALSE")
  check(finite || inherits(prior, "igras_normal_prior"),
     "Use table_prior() or scenario_prior()")
  check(!finite || is.null(order), "order is only for the continuous prior")
  dims <- dim(ival)
  nr <- dims[1L]
  nc <- dims[2L]
  if (scalable || !is.null(reduced)) {
    rows <- nr+nc+length(b_sub)
    check(as.double(rows)*max(rows, length(ival))<=32000000,
      "Scalable design too large")
  }
  o <- observations(b_row, b_col, b_sub, se_row, se_col, se_sub, sub,
           dims, source, report_id, reliability)
  base <- predict_table(ival, a_row, a_col, history, o, zero_diagonal, reduced)
  # Reuse the versioned implementation of 2.1's bound syntax and sign floor.
  box <- .limits(bounds, nr, nc, zero_diagonal)
  limits <- .cell_limits(cells(base$center), cells(box$lo), cells(box$hi))
  unit <- max(abs(base$center))
  check(is.finite(unit) && unit > 0, "WAPE is undefined for an all-zero table")
  amounts <- o$b
  errors <- o$s
  o$b <- o$b / unit
  o$s <- o$s / unit
  check(all(is.finite(c(o$b, o$s))) && all(o$s[!o$exact] > 0),
     "Reports outside numerical range")
  hard <- list(C = o$A[o$exact, , drop = FALSE], b = o$b[o$exact],
        lo = limits$lo / unit, hi = limits$hi / unit)
  check(all(hard$lo <= hard$hi), "The stated bounds contradict the known signs")
  blocks <- whiten(o, amounts, errors)
  if (scalable) {
    space <- large_space(hard)
    if (length(space$i)-nrow(space$E) <= 1L) {
      hard$space <- space
      scalable <- FALSE
    }
  }
  if (scalable) {
    g <- prepare_normal(prior, base, unit)
    line <- large_table(prior$p, g, hard, blocks, o$A, level, space,
      which(!o$exact))
    post <- line$post
  } else if (finite) {
    post <- discrete(prior, dims, unit, hard, blocks)
  } else {
    g <- prepare_normal(prior, base, unit)
    post <- normal_mixture(prior, g, hard, blocks, order, compact = !keep)
  }
  if (!scalable) line <- on_one_line(post$lines, hard, o$A, level)
  if (is.null(line) && is.null(post$T))
    post <- normal_mixture(prior, g, hard, blocks, order)
  if (!finite) post$diagnostic$prior_sd <- g$rule
  if (is.null(line)) {
    stats <- summarize_columns(post$T, post$w, level)
    decision <- choose_table(post, hard, stats$mean)
    sums <- summarize_columns(tcrossprod(post$T, o$A), post$w, level)
  } else {
    post$diagnostic$integration <- line$integration
    post$diagnostic$approximate <- line$approximate
    stats <- line$stats
    decision <- line$decision
    sums <- line$sums
  }
  sources <- source_results(post, blocks)
  for (key in c("mean", "lower", "upper"))
    sums[[key]][o$exact] <- o$b[o$exact]
  sums$sd[o$exact] <- 0
  totals <- data.frame(item = o$labels, source = o$group, exact = o$exact,
            counted_as = o$labels[o$copies], given = o$b * unit,
            se_given = o$s * unit,
            estimate = drop(o$A %*% decision$x) * unit,
            mean = sums$mean * unit, sd = sums$sd * unit,
            lower = sums$lower * unit, upper = sums$upper * unit)
  table <- function(v) matrix(v * unit, nr, nc, byrow = TRUE,
    dimnames = dimnames(ival))
  diagnostics <- c(post$diagnostic, list(engine = "rigras 2.3.0",
    decision = decision$method,
    prediction = base$route, copies = sum(o$copies != seq_along(o$copies)),
    max_exact_error = max(c(0, abs(drop(hard$C %*% decision$x) - hard$b))) *
      unit,
    seed_notes = base$notes))
  answer <- list(x = table(decision$x), mean = table(stats$mean),
         sd = table(stats$sd), lower = table(stats$lower),
         upper = table(stats$upper), level = level,
         expected_wape = decision$risk, x_seed = base$seed,
         prediction = base$center, prior_change = post$p_change,
         p_change = sum(post$w[post$changed]), sources = sources,
         totals = totals, scenarios = post$scenarios,
         diagnostics = diagnostics, reduction=base$reduction)
  if (keep) {
    colnames(post$bad) <- names(blocks)
    answer$support <- list(tables = post$T * unit, probability = post$w,
               quadrature = !finite && post$diagnostic$dimensions > 0,
               changed = post$changed, p_bad = post$bad)
  }
  answer
}
