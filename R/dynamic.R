# Historical increments, oldest first. A group random effect induces a
# rank-one term in the predictive covariance, even after shrinkage.
dynamic_learn <- function(H, groups, discount, sigma, tau, kappa, fallback) {
  n <- ncol(H)
  t <- nrow(H)-1L
  I <- split(seq_len(n), groups)
  m <- lengths(I)
  w <- discount^rev(seq_len(t)-1)
  a <- sum(w)
  D <- H[-1,, drop=FALSE]-H[-nrow(H),, drop=FALSE]
  d <- if (t) drop(crossprod(w, D))/a else numeric(n)
  if (is.null(sigma)) {
    # Equivalent to a - sum(w^2)/a, even when the last weight dominates.
    den <- if (t>1) 2*sum(w[-1]*cumsum(w)[-t])/a else 0
    s <- if (t>1) sqrt(sum(w*sweep(D, 2, d)^2)/(n*den)) else 0
    sigma <- if (s>1e-10*fallback) s else fallback
  }
  z <- vapply(I, function(i) mean(d[i]), 0.)
  e <- if (t) sigma^2/a else 0
  if (is.null(tau)) {
    ss <- sum(vapply(I, function(i) sum((d[i]-mean(d[i]))^2), 0.))
    tau <- sqrt(max(0, ss/max(1, n-length(I))-e))
  }
  r <- e+tau^2
  if (is.null(kappa)) kappa <- sqrt(max(0, mean(z^2-r/m)))
  alpha <- if (t) tau^2/r else 0
  beta <- if (t) m*kappa^2/(r+m*kappa^2) else rep(0, length(I))
  # Compute the complementary weights before rounding alpha or beta to one.
  rest <- if (t) e/r else 1
  left <- if (t) r/(r+m*kappa^2) else rep(1, length(I))
  v <- sigma^2+rest*tau^2
  u <- rest^2*left*kappa^2
  drift <- sd <- numeric(n)
  for (j in seq_along(I)) {
    i <- I[[j]]
    drift[i] <- alpha*d[i]+rest*beta[j]*z[j]
    sd[i] <- sqrt(v+u[j])
  }
  score <- function(delta) {
    R <- sweep(delta, 2, drift)
    cost <- numeric(nrow(delta))
    for (j in seq_along(I)) {
      X <- R[, I[[j]], drop=FALSE]
      avg <- rowMeans(X)
      cost <- cost+rowSums((X-avg)^2)/v+m[j]*avg^2/(v+m[j]*u[j])
    }
    -cost/2
  }
  list(drift=drift, sd=sd, hyper=c(sigma, tau, kappa, a, alpha), score=score,
    last=if (t) D[t,] else numeric(n))
}

# Reports within a source share a scale state and equicorrelated noise.
dynamic_update <- function(T, p, mask, b, se, ids, bad, scale, rho, logw,
  penalty) {
  keys <- unique(ids[se>0])
  flag <- matrix(0, nrow(T), length(keys))
  counts <- numeric(length(keys))
  # Keep large quadratic penalties separate from moderate log odds. For
  # opposing sources, even the sum of the penalties may lose small terms.
  lost <- numeric(length(p))
  for (j in seq_along(keys)) {
    i <- which(ids==keys[j] & se>0)
    i <- i[!duplicated(cbind(mask[i,, drop=FALSE], b[i], se[i]))]
    m <- counts[j] <- length(i)
    r <- rho[j]
    check(abs(r)<1 && 1+(m-1)*r>0, "Invalid source correlation")
    res <- (b[i]-tcrossprod(mask[i,, drop=FALSE], T))/se[i]
    avg <- colMeans(res)
    q <- (colSums(sweep(res, 2, avg)^2)/(1-r)+m*avg^2/(1+(m-1)*r))/2
    small <- if (bad[j]==0) q else q/scale[j]^2
    term <- pmax(0, small-min(small[p>0]))
    total <- penalty+term
    check(all(is.finite(total)), "Source outside numerical range")
    lost <- lost+((pmax(penalty, term)-total)+pmin(penalty, term))
    penalty <- total
    g <- log1p(-bad[j])-(q-small)
    h <- log(bad[j])-m*log(scale[j])
    peak <- pmax(g, h)
    check(all(is.finite(peak)), "Source outside numerical range")
    flag[, j] <- plogis(h-g)
    logw <- logw+(peak-max(peak[p>0]))+log(exp(g-peak)+exp(h-peak))
  }
  logw <- logw-((penalty-min(penalty[p>0]))+lost)
  w <- exp(logw-max(logw))
  w <- w/sum(w)
  list(w=w, sources=if (length(keys)) cbind(keys, counts, bad, drop(w%*%flag)))
}

#' Estimate a table from historical changes and rank new measurements
#'
#' Uses a finite predictive model with exact current margins. Conditional
#' risks and measurement values refer to the supplied candidate model.
#' @param ival Latest complete numeric matrix.
#' @param b_row,b_col Exact current row and column totals.
#' @param history List of strictly earlier complete matrices, oldest first.
#' @param groups Matrix of cell group labels for pooling historical changes.
#' @param discount Weight decay for older changes.
#' @param innovation,individual,pooled Innovation, cell and group standard
#'   deviations. Omit to estimate from the historical changes.
#' @param robust Fraction of the base prior retained after historical updating.
#' @param reserve Fraction of prior mass distributed over eligible candidates.
#' @param tables Optional list of complete balanced candidate matrices.
#' @param prob Nonnegative relative candidate weights.
#' @param mutable Mask of cells allowed to open, close or change sign.
#' @param moves Matrix of balanced transfers: two row indices, two column
#'   indices and the signed amount for each transfer.
#' @param sub Matrix with one subtotal mask per row, cells in row order.
#' @param b_sub,se_sub Reported subtotals and their standard errors.
#' @param source Identifiers linking reports from a common source.
#' @param p_bad,bad_scale,rho Error probabilities, scale multipliers and
#'   within-source error correlations.
#' @param query Matrix with one prospective measurement mask per row.
#' @param resolution,mistake,cost Measurement rounding step, probability of
#'   uniform replacement of the signal, and positive cost.
#' @param level Marginal credible interval probability.
#' @param reduced Optional block sizes including margins for prediction.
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
#' @return A list with the decision \code{x}, posterior summaries, candidate
#'   \code{weights}, \code{expected_wape} and measurement values in
#'   \code{acquisition}.
#' @seealso \code{\link{igras_bayes}}, \code{\link{igras_reduced}}
#' @examples
#' old <- matrix(c(60,40,40,60), 2)
#' new <- matrix(c(70,30,30,70), 2)
#' igras_dynamic(old, c(100,100), c(100,100), tables = list(old,new),
#'               prob = c(.6,.4), query = matrix(c(1,0,0,0),1))$acquisition
#' @export
igras_dynamic <- function(ival, b_row, b_col, history=NULL, groups=NULL,
                          discount=.9, innovation=NULL, individual=NULL,
                          pooled=NULL, robust=.05, reserve=0, tables=NULL,
                          prob=NULL, mutable=NULL, moves=NULL, sub=NULL,
                          b_sub=NULL, se_sub=NULL, source=NULL, p_bad=.02,
                          bad_scale=10, rho=0, query=NULL, resolution=0,
                          mistake=0, cost=1, level=.95, reduced=NULL) {
  num <- function(x, n, replicate=FALSE) {
    check(is.numeric(x) && all(is.finite(x)) &&
       (length(x)==n || (replicate && length(x)==1)),
         "Invalid number or length")
    rep_len(as.numeric(x), n)
  }
  check(is.matrix(ival) && length(ival)>0, "Invalid table")
  nr <- nrow(ival); nc <- ncol(ival); n <- nr*nc
  flat <- function(x) as.vector(t(x))
  matrixof <- function(x) matrix(x, nr, nc, byrow=TRUE)
  raw <- num(flat(ival), n)
  unit <- max(abs(raw))
  check(unit>0, "Zero baseline")
  v <- raw/unit
  rows <- function(x) {
    if (is.null(x)) return(matrix(0, 0, n))
    if (is.list(x)) x <- do.call(rbind, lapply(x, function(a) {
      check(identical(dim(a), dim(ival)), "Invalid table shape")
      flat(a)
    }))
    check(is.matrix(x) && is.numeric(x) && ncol(x)==n && nrow(x)>0 &&
       all(is.finite(x)), "Invalid matrix")
    x
  }
  labels <- function(x, k) {
    x <- num(x, k)
    check(all(x>=1 & x==floor(x)), "Invalid group labels")
    x
  }
  prior_sd <- function(x, pos=FALSE) {
    if (is.null(x)) return(NULL)
    x <- num(x, 1)/unit
    check(if (pos) x>0 else x>=0, "Invalid prior scale")
    x
  }
  discount <- num(discount, 1); robust <- num(robust, 1); level <- num(level, 1)
  reserve <- num(reserve, 1)
  check(discount>0 && discount<=1 && robust>=0 && robust<=1 &&
     reserve>=0 && reserve<=1 && level>0 && level<1,
     "Invalid controls")
  r <- num(b_row, nr); c <- num(b_col, nc)
  H <- rbind(rows(history)/unit, v)
  group <- if (is.null(groups)) rep(1, n) else labels(flat(groups), n)
  change <- if (is.null(mutable)) numeric(n) else num(flat(mutable), n)
  check(all(change %in% 0:1), "Invalid mutable mask")
  a <- dynamic_learn(H, group, discount, prior_sd(innovation, TRUE),
    prior_sd(individual),
       prior_sd(pooled), .1*mean(abs(v)))
  if (is.null(tables)) {
    if (is.null(reduced)) reduced <- c(33, 33)
    T <- matrix(0, 0, n)
    for (delta in list(numeric(n), a$drift, a$last)) {
      seed <- sign(v)*pmax(abs(v)*.05, sign(v)*(v+delta))
      y <- flat(igras_reduced(r, c, matrixof(unit*seed), reduced)$x)
      if (!nrow(T) || all(apply(abs(sweep(T, 2, y)), 1, max)>1e-10*unit))
        T <- rbind(T, y)
    }
    # A local 2 by 2 transfer preserves both sets of margins.
    if (!is.null(moves)) {
      check(is.matrix(moves) && ncol(moves)==5 && nrow(moves)>0 &&
         is.numeric(moves) && all(is.finite(moves)), "Invalid move")
      for (l in seq_len(nrow(moves))) {
        u <- moves[l, 1:2]; z <- moves[l, 3:4]; q <- moves[l, 5]
        check(all(c(u, z)==floor(c(u, z))) && min(u, z)>=1 && max(u)<=nr &&
           max(z)<=nc && u[1]!=u[2] && z[1]!=z[2] && q!=0, "Invalid move")
        Y <- matrixof(T[1,])
        block <- Y[u, z]+matrix(c(q, -q, -q, q), 2)
        block[abs(block)<1e-13*abs(q)] <- 0
        Y[u, z] <- block
        T <- rbind(T, flat(Y))
      }
    }
  } else {
    check(is.null(reduced) && is.null(moves),
      "Moves and reduced require automatic tables")
    T <- rows(tables)
  }
  k <- nrow(T)
  check(k*n<=3000000 && (nr+nc+length(b_sub))*n<=32000000, "Design too large")
  check(all(rowSums(abs(T))>0), "Zero candidate")
  check(all(sweep(sign(T), 2, sign(v))==0 | rep(change==1, each=k)),
     "Undeclared structural change")
  S <- rows(sub); j <- nrow(S)
  check(all(S %in% 0:1) && all(rowSums(S)>0), "Invalid report mask")
  b <- if (j || !is.null(b_sub)) num(b_sub, j) else numeric()
  se <- if (is.null(se_sub)) numeric(j) else num(se_sub, j, TRUE)
  check(all(se>=0), "Invalid report error")
  ids <- if (is.null(source)) seq_len(j) else labels(source, j)
  l <- length(unique(ids[se>0]))
  bad <- num(p_bad, l, TRUE); scale <- num(bad_scale, l, TRUE); rho <- num(rho,
    l, TRUE)
  check(all(bad>=0 & bad<=1 & scale>=1), "Invalid reliability")
  C <- rbind(kronecker(diag(nr), matrix(1, 1, nc)), kronecker(matrix(1, 1, nr),
    diag(nc)))
  Y <- T/unit
  check(max(abs(sweep(tcrossprod(Y, C), 2, c(r, c)/unit)))<=1e-10,
    "Inconsistent margins")
  exact <- se==0
  C <- rbind(C, S[exact,, drop=FALSE])
  target <- c(r, c, b[exact])/unit
  ok <- apply(abs(sweep(tcrossprod(Y, C), 2, target)), 1, max)<=1e-10
  p <- if (is.null(prob)) rep(1, k) else num(prob, k)
  check(all(p>=0) && any(ok & p>0), "No feasible prior")
  # Only exact constraints and explicit zeros remove support. A rounded
  # history probability must still be able to recover after a new report.
  live <- ok & p>0
  standardize <- function(x) {
    z <- x-max(x[live])
    z-log(sum(exp(z[live])))
  }
  lp <- standardize(log(p*ok))
  p <- exp(lp)
  score <- if (nrow(H)>1) a$score(sweep(T, 2, raw)/unit) else numeric(k)
  check(all(is.finite(score)), "History outside numerical range")
  penalty <- pmax(0, max(score[live])-score)
  model_log <- standardize(lp-penalty)
  model <- exp(model_log)
  if (robust==0 && reserve==0) {
    prior <- model
  } else {
    terms <- cbind(log1p(-reserve)+log1p(-robust)+model_log,
           log1p(-reserve)+log(robust)+lp, log(reserve)-log(sum(live)))
    top <- apply(terms[live,, drop=FALSE], 1, max)
    lp[live] <- top+log(rowSums(exp(terms[live,, drop=FALSE]-top)))
    prior <- exp(lp)
    penalty[] <- 0
  }
  post <- dynamic_update(T, live, S, b, se, ids, bad, scale, rho, lp, penalty)
  w <- post$w
  hard <- list(C=C, b=target, lo=ifelse(change==0 & v>=0, 0, -Inf),
        hi=ifelse(change==0 & v<=0, 0, Inf))
  solve <- function(q) choose_table(list(T=Y, w=q), hard, drop(q%*%Y))
  z <- solve(w)
  stats <- summarize_columns(Y, w, level)
  event <- function(z) matrixof(drop(w%*%z))
  old <- matrix(v, k, n, byrow=TRUE)
  out <- list(x=matrixof(unit*z$x), mean=matrixof(unit*stats$mean),
    sd=matrixof(unit*stats$sd), lower=matrixof(unit*stats$lower),
    upper=matrixof(unit*stats$upper), expected_wape=unname(z$risk),
    drift=matrixof(unit*a$drift), forecast_sd=matrixof(unit*a$sd),
    hyper=a$hyper*c(unit, unit, unit, 1, 1), candidates=T,
    weights=cbind(p, model, prior, w), sources=post$sources,
    opened=event(old==0 & T!=0), closed=event(old!=0 & T==0),
    flipped=event(sign(old)*sign(T)<0))
  Q <- rows(query); m <- nrow(Q)
  if (m) {
    check(all(Q %in% 0:1) && all(rowSums(Q)>0), "Invalid query mask")
    width <- num(resolution, m, TRUE)/unit
    err <- num(mistake, m, TRUE); price <- num(cost, m, TRUE)
    check(all(width>=0 & err>=0 & err<=1 & price>0), "Invalid query controls")
    out$acquisition <- t(vapply(seq_len(m), function(i) {
      y <- drop(Y%*%Q[i,])
      if (width[i]>0) y <- floor(y/width[i]+.5+1e-12)
      bins <- integer(k); g <- 0L
      for (s in order(y)) if (w[s]>0) {
        if (!g || y[s]>anchor+1e-10) { g <- g+1L; anchor <- y[s] }
        bins[s] <- g
      }
      loss <- 0
      for (h in seq_len(g)) {
        q <- w*((1-err[i])*(bins==h)+err[i]/g)
        loss <- loss+sum(q)*solve(q/sum(q))$risk[1]
      }
      gain <- max(0, z$risk[1]-loss)
      check(loss<=z$risk[1]+1e-8, "Negative information value")
      c(g, loss, gain, gain/price[i])
    }, numeric(4)))
    out$acquisition <- cbind(out$acquisition, 1+vapply(out$acquisition[, 4],
      function(x) sum(out$acquisition[, 4]>x+1e-10), 0.))
    colnames(out$acquisition) <- c("outcomes", "remaining", "gain", "per_cost",
      "rank")
  }
  if (l) colnames(out$sources) <- c("source", "reports", "prior_bad",
    "posterior_bad")
  colnames(out$weights) <- c("base", "history", "prior", "posterior")
  names(out$hyper) <- c("innovation", "individual", "pooled", "history_weight",
    "own_share")
  out
}
