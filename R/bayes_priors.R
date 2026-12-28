# All internal cell vectors are in row order, including those used by sub.
cells <- function(x) as.vector(t(x))
check <- function(ok, message) if (!isTRUE(ok)) stop(message, call. = FALSE)
real_values <- function(x) is.numeric(x) && all(is.finite(x))

numbers <- function(x, n, name, recycle = FALSE) {
    check(real_values(x) && (length(x) == n || (recycle && length(x) == 1L)),
          paste("Check the length and numeric values of", name))
    rep_len(as.numeric(x), n)
}

scalar <- function(x, name, low, high) {
    x <- numbers(x, 1, name)
    check(x >= low && x <= high, paste(name, "is outside its allowed range"))
    x
}

cell_values <- function(x, dims, name, scalar_ok = TRUE) {
    if (scalar_ok && is.null(dim(x)) && length(x) == 1L)
        return(numbers(x, prod(dims), name, TRUE))
    check(is.matrix(x) && identical(dim(x), dims) && real_values(x),
          paste(name, "must have the same dimensions as ival and be finite"))
    cells(x)
}

# Change is one event for the table. Matrices let the caller localize its
# effect to particular cells. The probabilities refer to feasible tables.
#' Specify a continuous prior for a table
#'
#' The change regime shifts the mean and multiplies the standard deviations.
#' Each regime is conditioned on exact information before fitting the noisy reports.
#' @param mean Prior location matrix. By default use the GRAS prediction for exact
#'   margins and the completed older table for uncertain margins.
#' @param sd Prior cell standard deviations, scalar or matrix. The default uses
#'   prediction errors from history when available and positive, otherwise
#'   one tenth of the absolute prediction.
#' @param p_change Prior probability of structural change.
#' @param shift Location shift under change, scalar or matrix.
#' @param inflation Standard deviation multiplier under change, scalar or matrix.
#' @param directions Optional list of matrices giving the effects of independent
#'   standard normal shocks. Omit \code{sd} when supplying directions.
#' @return A prior specification for \code{\link{igras_bayes}}.
#' @examples
#' table_prior(sd = 3, p_change = 0.1, inflation = 2)
#' @export
table_prior <- function(mean = NULL, sd = NULL, p_change = 0.02,
                        shift = 0, inflation = 10, directions = NULL) {
    p <- scalar(p_change, "p_change", 0, 1)
    if (!is.null(directions))
        check(is.null(sd) && is.list(directions) && !is.data.frame(directions) &&
              length(directions) %in% 1:4,
              "Give either sd or a list of one to four direction matrices")
    structure(list(mean = mean, sd = sd, p = p, shift = shift,
                   inflation = inflation, directions = directions),
              class = "igras_normal_prior")
}

#' Specify a finite prior for a table
#'
#' The posterior assigns zero probability to infeasible candidates. At least
#' one feasible table must have positive weight.
#' @param tables List of candidate matrices in the same units as the observations.
#' @param prob Nonnegative relative weights in the order of the candidates.
#' @param changed Logical indicator of structural change for each candidate.
#' @return A prior specification for \code{\link{igras_bayes}}.
#' @examples
#' a <- matrix(c(60,40,40,60), 2)
#' b <- matrix(c(70,30,30,70), 2)
#' scenario_prior(list(a,b), c(.6,.4), c(FALSE,TRUE))
#' @export
scenario_prior <- function(tables, prob, changed) {
    n <- length(tables)
    check(is.list(tables) && !is.data.frame(tables) && n > 0,
          "Supply a nonempty list of candidate tables")
    prob <- numbers(prob, n, "prob")
    check(all(prob >= 0) && max(prob) > 0,
          "Scenario weights must be nonnegative and have positive sum")
    check(is.logical(changed) && !anyNA(changed) && length(changed) == n,
          "Mark each scenario TRUE for structural change or FALSE otherwise")
    prob <- prob / max(prob)
    label <- names(tables)
    if (is.null(label)) label <- as.character(seq_len(n))
    check(!anyNA(label) && all(nzchar(label)) && !anyDuplicated(label),
          "Give scenarios distinct, nonempty names")
    structure(list(tables = tables, prob = prob / sum(prob),
                   changed = as.vector(changed), label = label),
              class = "igras_scenario_prior")
}

# A flag belongs to a source, not to each release of the same observation.
# p_bad_change can differ from p_bad; neither event excludes the other.
#' Specify the reliability of reports
#'
#' Noisy reports of a source share an error state. Use scalars or named
#' vectors by source for the probabilities, scales and correlations.
#' @param p_bad Probability of unusually large errors in an ordinary period.
#' @param bad_scale Multiplier of reported standard errors in the error state.
#' @param rho Common correlation within each source.
#' @param p_bad_change Error probability when the table changes structurally.
#' @param correlation Named list of positive definite correlation matrices for
#'   particular sources, in order of distinct noisy reports.
#' @return A reliability specification for \code{\link{igras_bayes}}.
#' @examples
#' source_prior(p_bad = .05, p_bad_change = .15, rho = .6)
#' @export
source_prior <- function(p_bad = 0.02, bad_scale = 10, rho = 0,
                         p_bad_change = p_bad, correlation = list()) {
    probs <- c(p_bad, p_bad_change)
    check(real_values(p_bad) && real_values(p_bad_change) &&
          all(probs >= 0 & probs <= 1), "Error probabilities must lie in [0, 1]")
    check(real_values(bad_scale) && all(bad_scale > 1), "bad_scale must exceed 1")
    check(real_values(rho) && all(abs(rho) < 1),
          "Use a shared source and report ID for exact copies")
    check(is.list(correlation) &&
          (!length(correlation) || (!is.null(names(correlation)) &&
                                    !anyDuplicated(names(correlation)))),
          "correlation must be a named list of within-source matrices")
    structure(list(p_bad = p_bad, bad_scale = bad_scale, rho = rho,
                   p_bad_change = p_bad_change, correlation = correlation),
              class = "igras_source_prior")
}

by_source <- function(x, keys, name) {
    check(real_values(x), paste(name, "must be finite"))
    if (is.null(names(x))) {
        check(length(x) == 1L, paste(name, "must be scalar or named by source"))
        return(rep(x, length(keys)))
    }
    check(!anyDuplicated(names(x)) && setequal(names(x), keys),
          paste(name, "must name every source with uncertain figures exactly once"))
    as.numeric(x[keys])
}

observations <- function(b_row, b_col, b_sub, se_row, se_col, se_sub, sub,
                         dims, source, report_id, reliability) {
    nr <- dims[1L]
    nc <- dims[2L]
    n <- prod(dims)
    k <- length(b_sub)
    check(is.null(b_sub) == is.null(sub) &&
          (k > 0 || (is.null(se_sub) && is.null(sub))),
          "Subtotals need both b_sub and sub")
    if (k) {
        if (is.null(dim(sub))) sub <- matrix(sub, nrow = 1L)
        if (is.data.frame(sub)) sub <- as.matrix(sub)
        check((is.numeric(sub) || is.logical(sub)) &&
              identical(dim(sub), as.integer(c(k, n))) && all(sub %in% 0:1) &&
              all(rowSums(sub) > 0), "sub must have one nonempty 0/1 row per subtotal")
        b_sub <- numbers(b_sub, k, "b_sub")
    } else sub <- matrix(0, 0, n)
    design <- rbind(diag(nr)[, rep(seq_len(nr), each = nc), drop = FALSE],
                    diag(nc)[, rep(seq_len(nc), nr), drop = FALSE], sub)
    se <- function(x, m, name) {
        if (is.null(x)) return(numeric(m))
        y <- numbers(x, m, name, TRUE)
        check(all(y >= 0), paste("Negative standard error in", name))
        y
    }
    error <- c(se(se_row, nr, "se_row"), se(se_col, nc, "se_col"),
               se(se_sub, k, "se_sub"))
    b <- c(numbers(b_row, nr, "b_row"), numbers(b_col, nc, "b_col"), b_sub)
    labels <- c(paste0("row", seq_len(nr)), paste0("col", seq_len(nc)),
                if (k) paste0("sub", seq_len(k)))
    exact <- error == 0
    resolve <- function(x, name) {
        if (is.null(x)) return(labels)
        check(is.character(x) && !anyNA(x) && all(nzchar(x)),
              paste(name, "requires nonempty character labels"))
        if (length(x) == k) {
            check(!any(x %in% labels[seq_len(nr + nc)]),
                  "Use a full vector to label a margin and subtotal together")
            return(c(labels[seq_len(nr + nc)], x))
        }
        check(length(x) == length(b), paste("Wrong number of entries in", name))
        x
    }
    group <- resolve(source, "source")
    ids <- resolve(report_id, "report_id")
    copies <- seq_along(b)
    # Exact republications within a source count once. Distinct report IDs
    # allow genuinely separate readings to have identical rounded values.
    for (i in seq_along(b)) {
        prev <- which(seq_along(b) < i & group == group[i])
        if (!is.null(report_id)) prev <- prev[ids[prev] == ids[i]]
        for (j in prev) {
            same <- all(design[i, ] == design[j, ]) &&
                    b[i] == b[j] && error[i] == error[j]
            if (!is.null(report_id)) check(same, "Inconsistent copies of a report")
            if (same) {
                copies[i] <- j
                break
            }
        }
    }
    keep <- copies == seq_along(b)
    soft <- which(!exact & keep)
    keys <- unique(group[soft])
    check(inherits(reliability, "igras_source_prior"), "Use source_prior()")
    pars <- lapply(c("p_bad", "p_bad_change", "bad_scale", "rho"),
                   function(nm) by_source(reliability[[nm]], keys, nm))
    check(all(names(reliability$correlation) %in% keys),
          "Unknown source in correlation")
    blocks <- lapply(seq_along(keys), function(j) {
        key <- keys[j]
        i <- soft[group[soft] == key]
        m <- length(i)
        R <- reliability$correlation[[key]]
        if (is.null(R)) {
            rho <- pars[[4]][j]
            R <- matrix(rho, m, m)
            diag(R) <- 1
        } else check(pars[[4]][j] == 0,
                     "Use either rho or a correlation matrix for a source")
        check(real_values(R) && identical(dim(R), c(m, m)) &&
              max(abs(R - t(R))) < 1e-12 && all(abs(diag(R) - 1) < 1e-12),
              paste("Invalid correlation matrix for", key))
        U <- tryCatch(chol(R), error = function(e) NULL)
        check(!is.null(U), paste("Correlation must be positive definite for", key))
        list(key = key, index = i, p = c(pars[[1]][j], pars[[2]][j]),
             scale = pars[[3]][j], U = U)
    })
    names(blocks) <- keys
    list(A = design, b = b, s = error, exact = exact, group = group,
         copies = copies, labels = labels, blocks = blocks)
}
