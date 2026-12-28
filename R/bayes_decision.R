# The posterior mean and credible limits use posterior probabilities.
# Only the action minimizing expected WAPE uses inverse gross amounts.
summarize_columns <- function(x, w, level) {
    tail <- (1 - level) / 2
    # At a jump, return the first value that attains the requested mass.
    # Allow a few ulps for normalization and addition, never the whole tail.
    tie <- min(4e-15, tail / 2)
    bounds <- vapply(seq_len(ncol(x)), function(j) {
        z <- x[, j]
        i <- order(z)
        p <- cumsum(w[i])
        p[length(p)] <- 1
        z[i[c(which(p >= tail - tie)[1L], which(p >= 1 - tail - tie)[1L])]]
    }, numeric(2L))
    # Subtract a common reference so a fixed entry has zero variance.
    anchor <- x[which.max(w), ]
    dev <- sweep(x, 2L, anchor, "-")
    mu <- anchor + drop(crossprod(w, dev))
    dev <- sweep(x, 2L, mu, "-")
    list(mean = mu, sd = sqrt(drop(crossprod(w, dev^2))),
         lower = bounds[1L, ], upper = bounds[2L, ])
}

# For cell j the convex absolute loss is the maximum of these affine
# functions. Their slopes increase by twice the weight at each knot.
lines_at <- function(t, w) {
    i <- order(t)
    z <- t[i]
    a <- w[i]
    endpoints <- c(which(diff(z) != 0), length(t))
    slope <- 2 * c(0, cumsum(a)[endpoints]) - 1
    intercept <- sum(a * z) - 2 * c(0, cumsum(a * z)[endpoints])
    list(knots = z[endpoints], slope = slope, intercept = intercept)
}

solve_highs <- function(...) {
    fit <- highs::highs_solve(..., control = highs::highs_control(
        threads = 1L, log_to_console = FALSE, primal_feasibility_tolerance = 1e-10,
        dual_feasibility_tolerance = 1e-10, qp_regularization_value = 0))
    check(fit$status == 7L && isTRUE(fit$solver_msg$value_valid),
          paste("The decision problem was not solved:", fit$status_message))
    fit
}

# Given the equality multipliers, the minimizers of f_j(x) - price_j*x
# form an interval. Their product intersected with Cx=b is the optimal face.
optimal_box <- function(lines, price, h) {
    faces <- vapply(seq_along(lines), function(j) {
        z <- lines[[j]]
        s <- z$slope - price[j]
        edge <- c(-Inf, z$knots, Inf)
        edge[1L + c(sum(s < -1e-11), sum(s <= 1e-11))]
    }, numeric(2L))
    clip <- function(x) pmin(h$hi, pmax(h$lo, x))
    list(lo = clip(faces[1L, ]), hi = clip(faces[2L, ]))
}

choose_table <- function(post, h, reference) {
    n <- ncol(post$T)
    gross <- rowSums(abs(post$T))
    check(all(is.finite(gross) & gross > 0),
          "WAPE requires positive gross amounts in all possible tables")
    use <- which(post$w > 0)
    T <- post$T[use, , drop = FALSE]
    w <- post$w[use] / gross[use]
    check(all(is.finite(w)) && is.finite(sum(w)) && sum(w) > 0,
          "The WAPE weights are outside numerical range")
    risk <- function(x) 100 * sum(w * rowSums(abs(sweep(T, 2L, x, "-"))))
    lines <- lapply(seq_len(n), function(j) lines_at(T[, j], w / sum(w)))
    median <- optimal_box(lines, numeric(n), h)
    # If independent weighted medians already balance, this also solves
    # the joint problem and is the closest such table to the posterior mean.
    x <- pmax(median$lo, pmin(median$hi, reference))
    method <- "feasible weighted medians"
    q <- nrow(h$C)
    if (!all(feasible(matrix(x, 1L), h, 1e-10))) {
        m <- vapply(lines, function(z) length(z$slope), integer(1L))
        idx <- rep(seq_len(n), m)
        r <- seq_along(idx)
        slope <- unlist(lapply(lines, `[[`, "slope"), use.names = FALSE)
        intercept <- unlist(lapply(lines, `[[`, "intercept"), use.names = FALSE)
        A <- Matrix::sparseMatrix(i = c(r, r), j = c(idx, idx + n),
                                  x = c(-slope, rep(1, length(r))),
                                  dims = c(length(r), 2L * n))
        C <- Matrix::Matrix(cbind(h$C, matrix(0, q, n)), sparse = TRUE)
        fit <- solve_highs(L = rep(c(0, 1), each = n),
                           lower = c(h$lo, numeric(n)), upper = c(h$hi, rep(Inf, n)),
                           A = rbind(C, A), lhs = c(h$b, intercept),
                           rhs = c(h$b, rep(Inf, length(r))))
        x <- fit$primal_solution[seq_len(n)]
        price <- drop(crossprod(h$C, fit$solver_msg$row_dual[seq_len(q)]))
        box <- optimal_box(lines, price, h)
        # Nearly parallel supporting lines can give distant argmins with
        # indistinguishable objectives. Certify the primal-dual gap in loss
        # units, rather than demanding identical breakpoint indices.
        nearest <- pmax(box$lo, pmin(box$hi, x))
        value <- function(z) risk(z) / (100 * sum(w))
        dual <- value(nearest) + sum(price * (x - nearest))
        tol <- 1e-8 * max(1, abs(fit$objective_value))
        check(abs(value(x) - dual) <= tol, "The WAPE solution failed its dual check")
        # Resolve ties only on the optimal face. There is no penalty in
        # the WAPE objective that could trade accuracy for smoothness.
        if (any(box$hi > box$lo)) {
            # Include the certified LP point in case the active lines agree
            # only to machine precision. Recheck both objectives afterwards.
            box$lo <- pmin(box$lo, x)
            box$hi <- pmax(box$hi, x)
            Q <- Matrix::sparseMatrix(i = seq_len(n), j = seq_len(n), x = 1)
            tie <- solve_highs(Q = Q, L = -reference,
                               lower = box$lo, upper = box$hi, A = h$C,
                               lhs = h$b, rhs = h$b)
            x <- tie$primal_solution
        }
        check(max(abs(value(x) - c(dual, fit$objective_value))) <= tol,
              "WAPE optimality check failed")
        method <- "joint linear program"
    }
    check(all(feasible(matrix(x, 1L), h, 1e-8)), "The decision is infeasible")
    score <- c(estimate = risk(x), posterior_mean = risk(reference))
    check(score[1] <= score[2] + 1e-7 * max(1, score[2]),
          "The posterior mean has lower loss. Check the numerical scale")
    list(x = x, risk = score, method = method)
}
