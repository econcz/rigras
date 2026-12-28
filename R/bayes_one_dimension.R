# When T = offset + v*z on the same line in every state, all the cell
# medians for the WAPE weights occur at the same z. They balance. With
# fixed gross the weights are the ordinary posterior probabilities.
# Otherwise the extra factor is the reciprocal of an affine function.
variable_gross <- function(mu, sd, p, a, z, mass, intercept, slope,
                           range, tol, center, size) {
    # Integrate in standard deviations of each component to keep small
    # modes visible. The tails outside +/-12 have mass below 4e-33 before
    # truncation. A change in the WAPE denominator affects the action only.
    integral <- function(t, loss = FALSE) {
        part <- function(i) {
            if (p[i] == 0) return(0)
            lo <- max(a[i], -12)
            hi <- min(z[i], 12)
            cut <- min(hi, max(lo, (t - mu[i]) / sd[i]))
            f <- function(u) {
                y <- mu[i] + sd[i] * u
                g <- intercept + slope * y
                if (any(g <= 0)) stop("Nonpositive gross amount")
                dnorm(u) / g * if (loss) abs(y - t) else 1
            }
            area <- function(l, r) {
                if (l >= r) return(0)
                integrate(f, l, r, rel.tol = 1e-10, abs.tol = 0)$value
            }
            p[i] / mass[i] * (area(lo, cut) + if (loss) area(cut, hi) else 0)
        }
        sum(vapply(seq_along(mu), part, numeric(1)))
    }
    total <- integral(Inf)
    if (!is.finite(total) || total <= 0) return(NULL)
    eq <- function(t) integral(t) / total - 0.5
    med <- uniroot(eq, range, tol = tol, f.lower = -0.5, f.upper = 0.5)$root
    if (abs(eq(med)) > 1e-8) return(NULL)
    list(median = med, risk = 100 * size *
             c(estimate = integral(med, TRUE), posterior_mean = integral(center, TRUE)))
}

on_one_line <- function(lines, h, A, level) {
    if (is.null(lines)) return(NULL)
    first <- lines[[1L]]
    j <- which.max(abs(first$delta))
    if (!length(j) || first$delta[j] == 0) return(NULL)
    v <- first$delta / first$delta[j]
    b <- first$m - v * first$m[j]
    # A shift may put the two regimes on different parallel lines. A
    # cell-specific variance change may also change the direction.
    for (s in lines) {
        if (s$delta[j] == 0 || max(abs(s$delta / s$delta[j] - v)) > 1e-11 ||
            max(abs(s$m - v * s$m[j] - b)) > 1e-11) return(NULL)
    }
    sign_cell <- as.numeric(h$lo > 0) - as.numeric(h$hi < 0)
    slope <- sum(sign_cell * v)
    gross <- sum(sign_cell * b)
    if (!is.finite(gross)) return(NULL)
    free <- which(v != 0)
    e1 <- (h$lo[free] - b[free]) / v[free]
    e2 <- (h$hi[free] - b[free]) / v[free]
    lo <- max(pmin(e1, e2))
    hi <- min(pmax(e1, e2))
    if (hi <= lo) return(NULL)
    constant <- is.finite(lo) && is.finite(hi) &&
                abs(slope) * max(abs(lo), abs(hi)) <= 1e-12 * gross
    mu <- vapply(lines, function(s) s$m[j], numeric(1L))
    sd <- vapply(lines, function(s) abs(s$delta[j]), numeric(1L))
    logp <- vapply(lines, `[[`, numeric(1L), "log_mass")
    p <- exp(logp - log_sum(logp))
    p <- p / sum(p)
    a <- (lo - mu) / sd
    z <- (hi - mu) / sd
    mass <- pnorm(z) - pnorm(a)
    # Extreme truncation causes cancellation in the moment formulas. The
    # log-probability quadrature is safer there and is marked approximate.
    if (any(mass < 1e-5) || anyNA(c(a, z))) return(NULL)
    alpha <- (dnorm(a) - dnorm(z)) / mass
    moment <- function(u) ifelse(is.infinite(u), 0, u * dnorm(u))
    variance <- 1 + (moment(a) - moment(z)) / mass - alpha^2
    # On a narrow interval the variance formula subtracts nearly equal
    # numbers. Integrate the density about the midpoint on [-1,1] instead.
    # q[k] is the coefficient of x^k in exp(-t*d*x - d^2*x^2/2).
    for (i in which(z-a < .1)) {
        t <- (a[i]+z[i])/2
        d <- (z[i]-a[i])/2
        prev <- first <- 0
        cur <- total <- 1
        second <- 1/3
        for (k in 1:16) {
            step <- -d*(t*cur+d*prev)/k
            prev <- cur
            cur <- step
            if (k %% 2) first <- first + step/(k+2)
            else {
                total <- total + step/(k+1)
                second <- second + step/(k+3)
            }
        }
        alpha[i] <- t+d*first/total
        variance[i] <- d^2*(second/total-(first/total)^2)
    }
    if (any(variance < 1e-8)) return(NULL)
    avg <- mu + sd * alpha
    center <- sum(p * avg)
    spread <- sqrt(sum(p * ((avg-center)^2 + sd^2 * variance)))
    portion <- function(t) (pnorm((t-mu)/sd) - pnorm(a)) / mass
    span <- c(max(lo, min(mu - 12 * sd)), min(hi, max(mu + 12 * sd)))
    if (any(!is.finite(span)) || diff(span) <= 0) return(NULL)
    tol <- 1e-14 * max(1, abs(span))
    quant <- function(prob, upper = FALSE) {
        cdf <- if (upper) function(t)
            prob - sum(p * (pnorm((mu-t)/sd) - pnorm(-z)) / mass)
        else function(t) sum(p * portion(t)) - prob
        uniroot(cdf, span, f.lower = if (upper) prob - 1 else -prob,
                f.upper = if (upper) prob else 1 - prob, tol = tol)$root
    }
    tail <- (1 - level) / 2
    lower <- quant(tail)
    upper <- quant(tail, TRUE)
    summarize <- function(intercept, slope) {
        low <- intercept + slope * lower
        high <- intercept + slope * upper
        list(mean = intercept + slope * center, sd = abs(slope) * spread,
             lower = pmin(low, high), upper = pmax(low, high))
    }
    # E|Z-t| = E(Z)-t + 2 E[(t-Z) I(Z<t)] for each component.
    risk <- function(t) {
        below <- (t-mu) * portion(t) + sd * (dnorm((t-mu)/sd) - dnorm(a)) / mass
        # Near the lower bound the two terms cancel. Integrate (1-x)
        # times the series for phi(a + h*x)/phi(a) from 0 to 1.
        for (i in which(z-a < .1)) {
            h <- (t-mu[i])/sd[i]-a[i]
            prev <- 0
            cur <- 1
            area <- .5
            for (k in 1:16) {
                step <- -h*(a[i]*cur+h*prev)/k
                prev <- cur
                cur <- step
                area <- area + step/((k+1)*(k+2))
            }
            below[i] <- sd[i]*dnorm(a[i])*h^2*area/mass[i]
        }
        100 * sum(abs(v)) / gross * sum(p * (avg - t + 2 * below))
    }
    if (constant) {
        if (gross <= 0) return(NULL)
        med <- quant(0.5)
        if (abs(sum(p * portion(med)) - 0.5) > 1e-8) return(NULL)
        scores <- c(estimate = risk(med), posterior_mean = risk(center))
    } else {
        weighted <- tryCatch(variable_gross(mu, sd, p, a, z, mass, gross, slope,
                                            span, tol, center, sum(abs(v))),
                             error = function(e) NULL)
        if (is.null(weighted)) return(NULL)
        med <- weighted$median
        scores <- weighted$risk
    }
    x <- b + v * med
    if (!all(is.finite(scores)) || min(scores) < 0 ||
        scores[1L] > scores[2L] + 1e-9 ||
        !all(feasible(matrix(x, 1L), h, 1e-10))) return(NULL)
    list(stats = summarize(b, v), sums = summarize(drop(A %*% b), drop(A %*% v)),
         approximate = !constant,
         integration = if (constant) "normal CDF and truncated moments"
                       else "normal CDF and adaptive WAPE integration",
         decision = list(x = x, risk = scores,
                         method = if (constant) "truncated mixture median"
                                  else "inverse-gross weighted mixture median"))
}
