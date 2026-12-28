# The same whitening is used for both kinds of prior. Normalizing constants
# common to every state cancel. Inflation of a source's SD by k additionally
# contributes -m log(k) to its log likelihood, where m is the block size.
whiten <- function(o, amounts, errors) {
    lapply(o$blocks, function(block) {
        i <- block$index
        data <- cbind(o$b[i], o$A[i, , drop = FALSE]) / o$s[i]
        z <- forwardsolve(t(block$U), data)
        list(y = z[, 1L], A = z[, -1L, drop = FALSE],
             p = block$p, scale = block$scale, n = length(i),
             mask = o$A[i, , drop = FALSE], amount = amounts[i],
             error = errors[i], U = block$U)
    })
}

feasible <- function(T, h, tol = 1e-9) {
    ok <- rep(TRUE, nrow(T))
    for (i in seq_len(ncol(T))) {
        ok <- ok & T[, i] >= h$lo[i] - tol & T[, i] <= h$hi[i] + tol
        if (h$lo[i] > 0) ok <- ok & T[, i] > 0
        if (h$hi[i] < 0) ok <- ok & T[, i] < 0
        if (h$lo[i] == 0 && h$hi[i] == 0) ok <- ok & T[, i] == 0
    }
    for (i in seq_len(nrow(h$C)))
        ok <- ok & abs(drop(T %*% h$C[i, ]) - h$b[i]) <= tol * max(1, abs(h$b[i]))
    ok
}

# For supplied discrete tables, integrate out each source flag separately.
# This needs no enumeration of the joint combinations of source flags.
discrete <- function(prior, dims, unit, h, blocks) {
    raw <- t(vapply(prior$tables, function(x) {
        cell_values(x, dims, "Scenario", FALSE)
    }, numeric(prod(dims))))
    if (prod(dims) == 1L) raw <- matrix(raw, ncol = 1L)
    T <- raw / unit
    check(all(is.finite(T)), "Scenario outside numerical range")
    possible <- feasible(T, h)
    prob <- prior$prob * possible
    check(sum(prob) > 0, "No positive prior mass satisfies all exact restrictions")
    prob <- prob / sum(prob)
    i <- which(prob > 0)
    x <- T[i, , drop = FALSE]
    changed <- prior$changed[i]
    log_w <- log(prob[i])
    bad <- matrix(0, length(i), length(blocks))
    for (j in seq_along(blocks)) {
        s <- blocks[[j]]
        # Form differences before whitening. An exact tie in the input units
        # must survive division by a very small reported standard error.
        delta <- s$amount - tcrossprod(s$mask, raw[i, , drop = FALSE])
        r <- forwardsolve(t(s$U), delta / s$error)
        p <- s$p[1L + changed]
        a <- colSums(r^2) / 2
        d <- colSums((r / s$scale)^2) / 2
        offset <- min(a[p < 1], d[p > 0])
        check(is.finite(offset), "Source likelihood outside numerical range")
        good <- log1p(-p) - (a - offset)
        gross <- log(p) - s$n * log(s$scale) - (d - offset)
        peak <- pmax(good, gross)
        check(all(is.finite(peak)), "Source likelihood outside numerical range")
        # Work relative to the larger log density for each candidate.
        bad[, j] <- plogis(gross - good)
        log_w <- log_w + (peak - max(peak)) +
                 log(exp(good - peak) + exp(gross - peak))
    }
    w <- exp(log_w - log_sum(log_w))
    w <- w / sum(w)
    table <- data.frame(scenario = prior$label, changed = prior$changed,
                        feasible = possible, prior = prior$prob,
                        conditional = prob, posterior = 0)
    table$posterior[i] <- w
    list(T = x, w = w, bad = bad, changed = changed,
         p_change = sum(prob[prior$changed]), scenarios = table,
         diagnostic = list(integration = "finite prior", approximate = FALSE,
                           nodes = nrow(x)))
}

normal_mixture <- function(prior, g, h, blocks, order, compact = FALSE) {
    # g holds the center and SD in internal units. The table prior is
    # conditional on the hard facts, so each regime is truncated separately.
    states <- vector("list", 0L)
    for (changed in c(FALSE, TRUE)) {
        mass <- if (changed) prior$p else 1 - prior$p
        if (mass == 0) next
        m <- if (changed) g$mean + g$shift else g$mean
        scale <- if (changed) g$inflation else 1
        normal <- if (!is.null(h$space)) reduced_normal(m, g$sd * scale, h$space) else
                  if (is.null(g$D)) affine_normal(m, g$sd * scale, h) else
                  direction_normal(m, g$D * scale, h)
        grids <- orient(normal$m, normal$D, h, blocks)
        p <- vapply(blocks, function(b) b$p[1L + changed], numeric(1L))
        flags <- which(p > 0 & p < 1)
        check(length(flags) <= 10L,
              "Over ten uncertain source flags: supply a scenario_prior()")
        for (D in grids) {
            normal$D <- D
            states[[length(states) + 1L]] <- list(changed = changed, mass = mass/length(grids),
                 normal = normal, p = p, flags = flags, count = 2^length(flags),
                 grids = length(grids))
        }
    }
    d <- ncol(states[[1L]]$normal$D)
    check(all(vapply(states, function(s) ncol(s$normal$D) == d, logical(1))),
          "The rank of exact restrictions is numerically unstable")
    if (is.null(order)) order <- c(1L, 121L, 25L, 11L, 7L)[1L + d]
    if (d) {
        order <- scalar(order, "order", 3, 301)
        check(order == floor(order), "order must be an integer")
    }
    count <- sum(vapply(states, function(s) s$count, numeric(1)))
    compact <- compact && d == 1L
    size <- count * if (d && !compact) order^d else 1
    check(size <= 250000 && size * (length(g$mean) + length(blocks)) <= 3000000,
          "Quadrature too large. Reduce order or supply a scenario_prior()")
    rule <- if (d && !compact) legendre(order)
    pieces <- vector("list", count)
    pos <- 0L
    for (state in states) {
        normal <- state$normal
        base <- normal_grid(normal$m, normal$D, h, rule)
        design <- lapply(blocks, function(s) {
            cbind(s$y - drop(s$A %*% normal$m), s$A %*% normal$D)
        })
        for (f in seq_len(state$count) - 1L) {
            bad <- state$p == 1
            bad[state$flags] <- as.logical(intToBits(f)[seq_along(state$flags)])
            k <- vapply(seq_along(blocks), function(j)
                if (bad[j]) blocks[[j]]$scale else 1, numeric(1L))
            lengths <- vapply(blocks, function(s) s$n, integer(1L))
            log_p <- log(state$mass) +
                     sum(log(ifelse(bad, state$p, 1 - state$p))) -
                     sum(lengths * log(k))
            if (length(blocks)) {
                obs <- do.call(rbind, design) / rep(k, lengths)
                fit <- update_normal(normal, obs[, -1L, drop = FALSE], obs[, 1L])
                nodes <- normal_grid(fit$m, fit$D, h, rule)
                log_p <- log_p + fit$log_lik
            } else {
                fit <- normal
                nodes <- base
            }
            # The prior's truncation probability is a divisor. The posterior's
            # is already included in the unnormalized quadrature weights.
            pos <- pos + 1L
            pieces[[pos]] <- list(T = nodes$T,
                log_w = log_p + nodes$log_w - base$log_mass,
                changed = state$changed, bad = as.numeric(bad),
                line = if (d == 1L) list(m = fit$m, delta = fit$D[, 1L],
                                         log_mass = log_p + nodes$log_mass - base$log_mass))
        }
    }
    log_w <- unlist(lapply(pieces, `[[`, "log_w"), use.names = FALSE)
    w <- exp(log_w - log_sum(log_w))
    w <- w / sum(w)
    ii <- rep(seq_len(count), vapply(pieces, function(s) length(s$log_w), integer(1L)))
    T <- do.call(rbind, lapply(pieces, `[[`, "T"))
    if (!compact) check(all(feasible(T, h)), "Quadrature left the feasible set")
    bad <- do.call(rbind, lapply(pieces, `[[`, "bad"))
    changed <- vapply(pieces, `[[`, logical(1L), "changed")
    list(T = T, w = w, bad = bad[ii, , drop = FALSE], changed = changed[ii],
         lines = if (d == 1L) lapply(pieces, `[[`, "line"),
         p_change = prior$p,
         diagnostic = list(integration = "constrained normal mixture",
                            approximate = d > 0, dimensions = d, grids = length(states),
                            patterns = sum(vapply(states, function(s) s$count/s$grids, numeric(1))),
                            order = if (compact) NULL else if (d) order else 1L,
                            nodes = if (compact) 0L else nrow(T)))
}

source_results <- function(post, blocks) {
    pa <- vapply(blocks, function(s) s$p[1L], numeric(1L))
    pb <- vapply(blocks, function(s) s$p[2L], numeric(1L))
    group <- function(change, bad)
        drop(crossprod(post$w * (post$changed == change),
                       if (bad) post$bad else 1 - post$bad))
    bad_only <- group(FALSE, TRUE)
    both <- group(TRUE, TRUE)
    data.frame(source = as.character(names(blocks)), observations = vapply(blocks, function(s)
        s$n, integer(1L)), prior_bad = (1 - post$p_change) * pa + post$p_change * pb,
        p_bad = bad_only + both, ordinary = group(FALSE, FALSE),
        bad_only = bad_only, change_only = group(TRUE, FALSE),
        both = both, row.names = NULL)
}
