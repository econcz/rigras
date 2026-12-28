test_that("Bayesian estimates, intervals, priors and bounds agree with known solutions", {
    libraries <- .libPaths()
    count <- 0L
    ok <- function(x) {
        if (!isTRUE(x)) stop(paste("Check failed:", deparse(substitute(x))))
        count <<- count + 1L
    }
    equal <- function(actual, expected, tolerance = 1e-9) {
        if (length(actual) != length(expected) || !all(is.finite(actual)) ||
            max(abs(actual - expected)) > tolerance)
            stop(sprintf("%s: expected %s, obtained %s", deparse(substitute(actual)),
                         toString(expected), toString(actual)))
        count <<- count + 1L
    }
    reject <- function(expr, pattern) {
        msg <- tryCatch({force(expr); ""}, error = conditionMessage)
        if (!grepl(pattern, msg, fixed = TRUE)) stop("Expected ", pattern, "; got ", msg)
        count <<- count + 1L
    }

    M <- c(100, 100)
    A <- matrix(c(60, 40, 40, 60), 2)
    B <- matrix(c(70, 30, 30, 70), 2)
    L <- c(1, 0, 0, 0)
    P <- scenario_prior(list(A = A, B = B), c(6, 4), c(FALSE, TRUE))
    fit <- function(...) igras_bayes(M, M, A, ...)

    # Finite prior: expected WAPE of A is 40% of 20 percentage points.
    f <- fit(prior = P, keep = TRUE)
    equal(f$x, A)
    equal(f$mean, 0.6 * A + 0.4 * B)
    equal(f$expected_wape, c(8, 9.6))
    equal(f$sd, rep(sqrt(24), 4))
    equal(f$p_change, 0.4)
    ok(!f$diagnostics$approximate && nrow(f$sources) == 0L)
    equal(f$support$probability, c(0.6, 0.4))
    equal(fit(prior = P, sub = L, b_sub = 70)$x, B)
    equal(fit(prior = P, bounds = rbind(c(65, NA), matrix(NA, 3, 2)))$x, B)
    reject(fit(prior = P, sub = L, b_sub = 65), "No positive prior mass")

    # The smaller signed table has 45% probability but more than half of
    # the WAPE weight. Both have row and column totals of ten.
    S <- matrix(c(11, -1, -1, 11), 2)
    H <- matrix(c(30, -20, -20, 30), 2)
    signed <- igras_bayes(c(10, 10), c(10, 10), S,
        prior = scenario_prior(list(S, H), c(0.45, 0.55), c(FALSE, TRUE)))
    equal(signed$x, S)
    equal(signed$expected_wape[1], 100 * 0.55 * 76 / 100)
    equal(signed$p_change, 0.55)

    # Every cell median is 5, infeasible. Each extra unit is cheapest on
    # the diagonal. The three equal probability case tests the tie rule.
    cycle <- lapply(0:2, function(j) {
        a <- matrix(5, 3, 3)
        a[cbind(1:3, (0:2 + j) %% 3 + 1)] <- 20
        a
    })
    three <- function(prob) igras_bayes(rep(30, 3), rep(30, 3), matrix(10, 3, 3),
        prior = scenario_prior(cycle, prob, c(FALSE, TRUE, TRUE)))
    g <- three(c(4, 3, 3))
    ok(g$diagnostics$decision == "joint linear program")
    equal(g$x, cycle[[1]])
    equal(g$expected_wape, c(60, 66))
    equal(three(rep(1, 3))$x, rep(10, 9))

    # Independent calculation of the four joint state probabilities.
    reliability <- source_prior(p_bad = 0.1, p_bad_change = 0.35, bad_scale = 6)
    r <- fit(prior = P, b_sub = 73, se_sub = 2, sub = L, reliability = reliability)
    weights <- c(.6 * .9, .6 * .1, .4 * .65, .4 * .35) *
               dnorm(73, c(60, 60, 70, 70), c(2, 12, 2, 12))
    weights <- weights / sum(weights)
    equal(unlist(r$sources[5:8]), weights)
    equal(r$p_change, sum(weights[3:4]))
    equal(r$sources$p_bad, sum(weights[c(2, 4)]))
    equal(r$sources$prior_bad, 0.2)
    equal(r$scenarios$posterior, c(sum(weights[1:2]), sum(weights[3:4])))

    # Exact copies, independent readings and correlated readings.
    one <- fit(prior = P, sub = L, b_sub = 66, se_sub = 4,
               reliability = source_prior(p_bad = 0))
    twice <- function(group, rho = 0, id = NULL, corr = list(), y = c(66, 66))
        fit(prior = P, sub = rbind(L, L), b_sub = y, se_sub = 4,
            source = group, report_id = id,
            reliability = source_prior(p_bad = 0, rho = rho, correlation = corr))
    copies <- twice(c("a", "a"))
    equal(copies$p_change, one$p_change)
    ok(copies$diagnostics$copies == 1L && copies$sources$observations == 1L)
    equal(twice(c("a", "b"))$p_change, plogis(log(2/3) + 2 * 20/32))
    ids <- c("first", "second")
    correlated <- twice(c("a", "a"), .5, ids)
    equal(correlated$p_change, plogis(log(2/3) + 2 * 20/32 / 1.5))
    equal(twice(c("a", "a"), id = ids, corr = list(a = matrix(c(1,.5,.5,1),2)))$p_change,
          correlated$p_change)
    reject(twice(c("a", "a"), id = c("same", "same"), y = c(65,66)),
           "Inconsistent copies")
    reject(twice(c("a", "a"), id = ids, corr = list(a = matrix(1, 2, 2))),
           "positive definite")
    reject(fit(prior = P, b_sub = 66, sub = L, se_sub = 4,
               reliability = source_prior(p_bad = c(other = .1))), "every source")

    # For four independent SDs of 4 and fixed margins, the free diagonal
    # has SD 2. A report 64 +/- 2 gives posterior mean 62 and variance 2.
    # The nearest sign limit is over 26 posterior SDs away.
    trusted <- source_prior(p_bad = 0)
    normal <- table_prior(sd = 4, p_change = 0)
    z <- fit(prior = normal, sub = L, b_sub = 64, se_sub = 2, reliability = trusted)
    equal(z$x, c(62, 38, 38, 62))
    equal(z$mean, z$x)
    equal(z$sd[1], sqrt(2))
    equal(z$expected_wape[1], 4 / sqrt(pi))
    equal(c(z$lower[1], z$upper[1]), 62 + sqrt(2) * qnorm(c(.025,.975)))
    ok(!z$diagnostics$approximate && z$diagnostics$dimensions == 1)
    equal(z$totals$sd[1:4], rep(0, 4))
    equal(z$totals$sd[5], z$sd[1])
    u <- fit(prior = normal, sub = L, b_sub = 64)
    equal(u$x, c(64, 36, 36, 64))
    equal(u$sd, rep(0, 4))
    ok(!u$diagnostics$approximate)
    bounded <- fit(prior = normal, bounds = rbind(c(60, 64), matrix(NA,3,2)))
    equal(bounded$x[1], 60 + 2 * qnorm((pnorm(2) + .5)/2))
    ok(all(bounded$lower[1] >= 60 & bounded$upper[1] <= 64))

    # Probability of a change uses the ratio of posterior and prior truncation
    # masses. Verify separately with the closed-form densities on [60,64].
    bounded_mix <- fit(prior = table_prior(sd = 4, p_change = .25,
        shift = B-A, inflation = 2), bounds = rbind(c(60,64), matrix(NA,3,2)),
        sub = L, b_sub = 62, se_sub = 2, reliability = trusted)
    means <- c(60,70)
    s <- c(2,4)
    mass <- function(m, sd) pnorm(64, m, sd) - pnorm(60, m, sd)
    v <- 1/(1/s^2 + 1/4)
    evidence <- c(.75,.25) * dnorm(62, means, sqrt(s^2 + 4)) *
        mass(v * (means/s^2 + 62/4), sqrt(v)) / mass(means,s)
    equal(bounded_mix$p_change, evidence[2] / sum(evidence))
    mix_cdf <- (pnorm(bounded_mix$x[1],v*(means/s^2+62/4),sqrt(v)) -
                pnorm(60,v*(means/s^2+62/4),sqrt(v))) / mass(v*(means/s^2+62/4),sqrt(v))
    equal(sum(mix_cdf * evidence) / sum(evidence),.5)
    ok(!bounded_mix$diagnostics$approximate)

    # The two diagonal cells have the same true value. For a common source
    # with correlation .6 the mean report (70) has variance 3.2 and the
    # difference (4) has variance 3.2. The difference informs source risk.
    joint_fit <- function(n, keep = FALSE) fit(
        prior = table_prior(sd = 4, p_change = .1, shift = B-A, inflation = 2),
        sub = rbind(L, rev(L)), b_sub = c(72,68), se_sub = 2,
        source = c("survey","survey"), order = n, keep = keep,
        reliability = source_prior(p_bad = .05, p_bad_change = .15, rho = .6))
    joint <- joint_fit(3)
    jlong <- joint_fit(241, TRUE)
    equal(joint$x, jlong$x)
    equal(joint$expected_wape, jlong$expected_wape)
    equal(joint$p_change, jlong$p_change)
    ok(joint$diagnostics$nodes == 0L && jlong$support$quadrature)
    variance <- rep(c(3.2, 320), 2)
    jmass <- c(.9*.95,.9*.05,.1*.85,.1*.15) * dnorm(4, 0, sqrt(variance)) *
        dnorm(70, rep(c(60,70), each = 2), sqrt(variance + rep(c(4,16), each = 2)))
    equal(unlist(joint$sources[5:8]), jmass/sum(jmass))
    equal(joint$p_change, joint$sources$change_only + joint$sources$both)

    # A noisy margin enters only once. The historical cell is 100 +/- 4.
    # With two independent measurements 104 and 108, also +/- 4, the posterior
    # mean is 104. Allow the WAPE action to differ from the mean.
    noisy <- igras_bayes(104, 108, matrix(100,1), se_row = 4, se_col = 4,
                         prior = normal, reliability = trusted)
    equal(noisy$prediction, 100)
    equal(noisy$mean, 104)
    equal(noisy$sd, 4 / sqrt(3))
    ok(noisy$x < noisy$mean && noisy$expected_wape[1] < noisy$expected_wape[2])
    ok(noisy$diagnostics$approximate)

    # CLSP-PI completion, structural zeros, signed bounds and scale.
    partial <- A
    partial[1,1] <- NA
    completed <- igras_bayes(M, M, partial, a_row = M, a_col = M,
                             history = list(matrix(50,2,2)), sub = L, b_sub = 63, se_sub = 1)
    equal(completed$x_seed, A)
    ok(completed$diagnostics$prior_sd == "historical phi")
    diag0 <- matrix(c(0,100,100,0),2)
    equal(igras_bayes(M,M,diag0,zero_diagonal = "exact")$x,diag0)
    signed2 <- igras_bayes(c(70,60),c(60,70),matrix(c(80,-10,-20,80),2,byrow=TRUE),
                           bounds = rbind(c(NA,82),matrix(NA,3,2)))
    ok(signed2$x[1,1] <= 82 && signed2$x[1,2] < 0 && signed2$x[2,1] < 0)
    # For a signed table (t,70-t;60-t,t), the gross amount is 4t-130.
    # Integrate directly in cell units to check the inverse-gross median
    # and the expected ratio, including the floor on the cell 70-t.
    variable <- igras_bayes(c(70,60),c(60,70),matrix(c(80,-10,-20,80),2,byrow=TRUE),
        bounds = rbind(c(NA,82),matrix(NA,3,2)), prior = normal, order = 3)
    weighted_density <- function(t) dnorm(t,80,2)/(4*t - 130)
    cost <- function(t) 400*abs(t-variable$x[1])*weighted_density(t)
    halves <- function(fun) c(integrate(fun,70.001,variable$x[1])$value,
                             integrate(fun,variable$x[1],82)$value)
    equal(diff(halves(weighted_density)),0,1e-12)
    equal(variable$expected_wape[1], sum(halves(cost))/(pnorm(82,80,2)-pnorm(70.001,80,2)))
    ok(variable$diagnostics$approximate && variable$diagnostics$nodes == 0L)
    scaled <- igras_bayes(M*1000,M*1000,A*1000,sub=L,b_sub=64000,se_sub=2000,
                          prior=table_prior(sd=4000,p_change=0),reliability=trusted)
    equal(scaled$x/1000,z$x)
    equal(scaled$expected_wape,z$expected_wape)

    # More than one dimension and an LP with nearly coincident breakpoints.
    square <- igras_bayes(rep(30,3),rep(30,3),matrix(10,3,3),
                          sub=c(1,rep(0,8)),b_sub=12,se_sub=1,keep=TRUE)
    equal(rowSums(square$x),rep(30,3))
    equal(colSums(square$x),rep(30,3))
    U <- square$support$tables
    loss <- rowSums(abs(sweep(U,2,as.vector(t(square$x)),"-"))) / rowSums(abs(U))
    equal(square$expected_wape[1],100 * sum(square$support$probability * loss))
    ok(square$expected_wape[1] <= square$expected_wape[2])

    # One known, balanced direction in a 44 by 44 table, then fix its size.
    large <- matrix(50,44,44)
    D <- large * 0
    D[1:2,1:2] <- (B-A)/5
    direction <- table_prior(directions = list(D), p_change = 0)
    big <- function(se) igras_bayes(rowSums(large), colSums(large), large,
        sub = c(1,rep(0,length(large)-1)), b_sub = 54, se_sub = se,
        prior = direction, reliability = trusted)
    updated <- big(2)
    equal(updated$x, large+D)
    equal(updated$sd[1],sqrt(2))
    equal(updated$sd[3], 0, 0)
    equal(big(0)$x,large+2*D)
    reject(igras_bayes(rep(40,4),rep(40,4),matrix(10,4,4)), "four free dimensions")
    reject(fit(sub = L, b_sub = 70, se_sub = -1), "Negative standard error")
    reject(fit(sub = c(0,0,0,0), b_sub = 2), "nonempty 0/1")
    reject(fit(level = 1), "strictly between")
    reject(fit(prior = table_prior(sd = -2)), "Prior SD")
    reject(fit(prior = table_prior(sd = 1, directions = list(A))), "either sd")
    reject(fit(prior = table_prior(p_change = 1.1)), "allowed range")
    reject(fit(sub = rbind(L,L), b_sub = c(61,62)), "exact restrictions")
    ok(identical(libraries, .libPaths()))
    expect_equal(count, 83)
})
