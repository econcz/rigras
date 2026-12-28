# Work in units of the largest cell of the prediction. Restrict standard
# normal coordinates to the affine space of exact observations.
condition_coordinates <- function(B, residual, target) {
    n <- ncol(B)
    active <- rowSums(abs(B)) > 0
    check(all(abs(residual[!active]) <= 1e-9 * pmax(1, abs(target[!active]))),
          "Exact restrictions conflict with the support of the prior")
    if (!any(active)) return(list(center = numeric(n), basis = diag(n)))
    B <- B[active, , drop = FALSE]
    scales <- apply(abs(B), 1L, max)
    # A full right basis is needed, including the null space.
    S <- svd(B / scales, nv = n)
    used <- which(S$d > 1e-12 * max(S$d))
    V <- S$v[, used, drop = FALSE]
    w <- crossprod(S$u[, used, drop = FALSE], residual[active] / scales)
    # SVD implementations can rotate the null space. Project the coordinate
    # axes in cell order so that every port integrates along the same axes.
    N <- S$v[, setdiff(seq_len(n), used), drop = FALSE]
    Q <- matrix(numeric(), n, 0)
    if (ncol(N)) for (i in seq_len(n)) {
        a <- drop(N %*% N[i, ])
        for (pass in 1:2) a <- a - drop(Q %*% crossprod(Q, a))
        size <- sqrt(sum(a*a))
        if (size > 1e-10) Q <- cbind(Q, a / size)
        if (ncol(Q) == ncol(N)) break
    }
    check(ncol(Q) == ncol(N), "Unstable free coordinates")
    list(center = drop(V %*% (w / S$d[used])), basis = Q)
}

# Each column of D describes how one standard normal shock moves the table.
# Only the small coordinates are conditioned, even for a large table.
direction_normal <- function(m, D, h) {
    fixed <- h$lo == h$hi
    B <- h$C %*% D
    # Preserve sums that cancel algebraically in the supplied directions.
    B[abs(B) <= 1e-13 * (abs(h$C) %*% abs(D))] <- 0
    rhs <- c(h$b, h$lo[fixed])
    delta <- c(h$b - drop(h$C %*% m), h$lo[fixed] - m[fixed])
    cond <- condition_coordinates(rbind(B, D[fixed, , drop = FALSE]), delta, rhs)
    m <- m + drop(D %*% cond$center)
    D <- D %*% cond$basis
    check(all(abs(drop(h$C %*% m) - h$b) <= 1e-9 * pmax(1, abs(h$b))) &&
          all(abs(m[fixed] - h$lo[fixed]) <= 1e-9),
          "Inconsistent or ill-conditioned exact restrictions")
    m[fixed] <- h$lo[fixed]
    D[fixed, ] <- 0
    list(m = m, D = D)
}

# Diagonal cell variances are the default, with no dense n by n factor.
affine_normal <- function(m, sd, h) {
    fixed <- h$lo == h$hi
    active <- which(!fixed)
    m[fixed] <- h$lo[fixed]
    check(all(sd[active] > 0), "Use exact bounds to fix a cell; otherwise sd must be positive")
    C <- h$C[, active, drop = FALSE]
    n <- length(active)
    q <- nrow(C)
    check(n - q <= 4L, "Over four free dimensions: supply a scenario_prior()")
    residual <- h$b - drop(h$C %*% m)
    B <- if (n) sweep(C, 2L, sd[active], "*") else C
    cond <- condition_coordinates(B, residual, h$b)
    m[active] <- m[active] + sd[active] * cond$center
    N <- cond$basis
    check(ncol(N) <= 4L, "Over four free dimensions: supply a scenario_prior()")
    check(all(abs(drop(h$C %*% m) - h$b) <= 1e-9 * pmax(1, abs(h$b))),
          "Inconsistent or ill-conditioned exact restrictions")
    D <- matrix(0, length(m), ncol(N))
    D[active, ] <- N * sd[active]
    list(m = m, D = D)
}

# Align the grid with the information in the reports and the proximity of
# the bounds. A relabeling of cells permutes these rows, preserving their
# cross-product. Orthogonal rotation leaves a standard normal unchanged.
orient <- function(m, D, h, blocks) {
    if (ncol(D) < 2L) return(list(D))
    v <- rowSums(D^2)
    i <- v > 0
    Z <- do.call(rbind, c(list(D), lapply(blocks, function(b) b$A %*% D),
        lapply(list(h$lo, h$hi), function(e)
            D[i, , drop = FALSE] / sqrt(v[i] + (m[i] - e[i])^2))))
    if (!max(abs(Z))) return(list(D))
    E <- eigen(crossprod(Z / max(abs(Z))), symmetric = TRUE)
    # Inside a tied eigenspace, use projected cell axes. Keep every distinct
    # tied choice, identifying opposite rays (the quadrature is symmetric).
    # First use the shortest well-resolved rows, then the best pivot in
    # that group. A row permutation merely permutes the resulting grids.
    groups <- cumsum(c(1L, -diff(E$values) > 1e-7 * E$values[1L]))
    bases <- list(matrix(0, nrow(D), 0L))
    for (g in unique(groups)) {
        B <- D %*% E$vectors[, groups == g, drop = FALSE]
        if (ncol(B) == 1L) {
            bases <- lapply(bases, cbind, B)
            next
        }
        scale <- sqrt(rowSums(B^2))
        axes <- list(matrix(0, ncol(B), 0L))
        for (j in seq_len(ncol(B))) {
            more <- list()
            for (Q in axes) {
                P <- B
                for (pass in 1:2) P <- P - tcrossprod(P %*% Q, Q)
                len <- sqrt(rowSums(P^2))
                usable <- len >= max(len) / 4
                take <- usable & scale <= min(scale[usable]) + 1e-9 * max(scale)
                ids <- which(take & len >= (1 - 1e-9) * max(len[take]))
                rays <- matrix(0, ncol(B), 0L)
                for (i in ids) {
                    u <- P[i, ] / len[i]
                    if (any(abs(crossprod(rays, u)) > 1 - 1e-12)) next
                    rays <- cbind(rays, u)
                    more[[length(more)+1L]] <- cbind(Q, u)
                    check(length(more)*length(bases) <= 64L, "Over 64 tied grids")
                }
            }
            axes <- more
        }
        more <- list()
        for (U in bases) for (Q in axes)
            more[[length(more)+1L]] <- cbind(U, B %*% Q)
        bases <- more
    }
    bases
}

log_sum <- function(x) {
    peak <- max(x)
    if (peak == -Inf) return(-Inf)
    check(is.finite(peak), "Likelihood is outside numerical range")
    peak + log(sum(exp(x - peak)))
}

# Fourier-Motzkin elimination gives the feasible interval of each coordinate
# conditional on all earlier ones. This avoids dropping quadrature points
# simply because a later cell has a narrow admissible range.
regions <- function(m, D, h) {
    d <- ncol(D)
    left <- rbind(D, -D)
    right <- c(h$hi - m, m - h$lo)
    take <- which(is.finite(right))
    left <- left[take, , drop = FALSE]
    right <- right[take]
    out <- vector("list", d)
    for (j in rev(seq_len(d))) {
        if (nrow(left)) {
            # A row with zero coefficients is a check on a determined cell.
            mag <- apply(abs(left), 1L, max)
            use <- mag > 1e-13 * max(abs(D))
            check(all(right[!use] >= -1e-10), "Infeasible bounds on a determined cell")
            left <- left[use, , drop = FALSE] / mag[use]
            right <- right[use] / mag[use]
        }
        a <- left[, j]
        up <- which(a > 1e-13)
        down <- which(a < -1e-13)
        zero <- which(abs(a) <= 1e-13)
        R <- left[, -j, drop = FALSE]
        line <- function(i) cbind(right[i], -R[i, , drop = FALSE]) / a[i]
        upper <- line(up)
        lower <- line(down)
        out[[j]] <- list(upper = upper, lower = lower)
        if (j == 1L) break
        left <- R[zero, , drop = FALSE]
        right <- right[zero]
        if (length(up) && length(down)) {
            check(length(up) * length(down) <= 10000,
                  "Too many projected bounds: supply a scenario_prior()")
            delta <- upper[rep(seq_along(up), each = length(down)), , drop = FALSE] -
                     lower[rep(seq_along(down), length(up)), , drop = FALSE]
            left <- rbind(left, -delta[, -1L, drop = FALSE])
            right <- c(right, delta[, 1L])
        }
    }
    out
}

# Gauss-Legendre on (0,1), in probability rather than table units.
legendre <- function(order) {
    j <- seq_len(order - 1L)
    a <- j / sqrt(4 * j^2 - 1)
    G <- matrix(0, order, order)
    G[cbind(j, j + 1L)] <- a
    e <- eigen(G + t(G), symmetric = TRUE)
    list(u = (1 + e$values) / 2, log_w = 2 * log(abs(e$vectors[1L, ])))
}

normal_grid <- function(m, D, h, rule) {
    d <- ncol(D)
    if (!d) {
        check(all(m >= h$lo - 1e-10 & m <= h$hi + 1e-10),
              "The unique exact table contradicts the bounds")
        return(list(T = matrix(m, 1L), log_w = 0, log_mass = 0))
    }
    limits <- regions(m, D, h)
    Z <- matrix(numeric(), 1L, 0L)
    w <- 0
    for (j in seq_len(d)) {
        bound <- function(A, limit, combine) {
            x <- rep(limit, nrow(Z))
            for (i in seq_len(nrow(A)))
                x <- combine(x, A[i, 1L] + drop(Z %*% A[i, -1L]))
            x
        }
        lo <- bound(limits[[j]]$lower, -Inf, pmax)
        hi <- bound(limits[[j]]$upper, Inf, pmin)
        check(all(hi > lo),
              "Bounds leave no interior. Express forced cells as equal bounds")
        # Reflect the right tail before differencing probabilities.
        flip <- lo > 0
        a <- pnorm(ifelse(flip, -hi, lo), log.p = TRUE)
        b <- pnorm(ifelse(flip, -lo, hi), log.p = TRUE)
        width <- -expm1(a - b)
        check(all(is.finite(b) & width > 0),
              "A feasible interval is too narrow for quadrature")
        if (d == 1L && is.null(rule)) {
            # The entire truncated mass is known from the two endpoints.
            # Keep one entry per component until we know if a grid is needed.
            log_mass <- b + log(width)
            return(list(log_w = log_mass, log_mass = log_mass))
        }
        ii <- rep(seq_along(w), each = length(rule$u))
        logp <- b[ii] + log1p(-width[ii] * (1 - rule$u))
        z <- qnorm(logp, log.p = TRUE) * ifelse(flip[ii], -1, 1)
        check(all(is.finite(z)), "Nonfinite quadrature coordinate")
        Z <- cbind(Z[ii, , drop = FALSE], z)
        w <- (w + b + log(width))[ii] + rule$log_w
    }
    T <- sweep(tcrossprod(Z, D), 2L, m, "+")
    list(T = T, log_w = w, log_mass = log_sum(w))
}

# QR of [W; I] has R'R = I + W'W. This avoids squaring the condition
# number when a precise report measures only one of several directions.
update_normal <- function(g, W, h) {
    d <- ncol(g$D)
    if (!d) return(list(m = g$m, D = g$D, log_lik = -sum(h^2) / 2))
    qr_fit <- qr(rbind(W, diag(d)), tol = 0)
    U <- qr.R(qr_fit)
    a <- backsolve(U, qr.qty(qr_fit, c(h, numeric(d)))[seq_len(d)])
    U <- U * sign(diag(U))
    loss <- sum((h - W %*% a)^2) + sum(a^2)
    list(m = g$m + drop(g$D %*% a), D = g$D %*% backsolve(U, diag(d)),
         log_lik = -sum(log(abs(diag(U)))) - loss / 2)
}
