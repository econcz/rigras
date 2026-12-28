# Expectation propagation (EP) for the cell limits. The only dense
# factorizations live in the space of the margins and other reports.
large_space <- function(h) {
    fixed <- h$lo == h$hi
    v <- numeric(length(fixed))
    v[fixed] <- h$lo[fixed]
    repeat {
        i <- which(!fixed)
        C <- h$C[, i, drop=FALSE]
        b <- h$b - drop(h$C %*% v)
        d <- sqrt(rowSums(C^2))
        take <- d > 0
        E <- matrix(0, 0, length(i))
        y <- numeric()
        if (any(take)) {
            B <- C[take,,drop=FALSE] / d[take]
            S <- eigen(tcrossprod(B), symmetric=TRUE)
            k <- which(S$values > 1e-12 * S$values[1L])
            U <- t(S$vectors[,k,drop=FALSE]) / sqrt(S$values[k])
            E <- U %*% B
            y <- drop(U %*% (b[take] / d[take]))
        }
        z <- drop(crossprod(E,y))
        check(all(abs(drop(C%*%z) - b) <= 1e-9*pmax(1,abs(b))),
              "Inconsistent exact observations")
        pin <- which(colSums(E^2) >= 1 - 1e-12)
        if (!length(pin)) break
        v[i[pin]] <- z[pin]
        fixed[i[pin]] <- TRUE
        check(all(v >= h$lo-1e-10 | !fixed) && all(v <= h$hi+1e-10 | !fixed),
              "An exact amount contradicts a bound")
    }
    list(i=i, v=v, E=E, y=y, lo=h$lo[i], hi=h$hi[i])
}

# A point or a line needs no approximation to the bound factors. Obtain
# the one possible direction from a column of I - E'E without forming it.
reduced_normal <- function(m, sd, space) {
    i <- space$i
    E <- space$E
    v <- space$v
    if (!length(i)) return(list(m=v,D=matrix(0,length(v),0)))
    check(all(sd[i]>0), "Nonpositive prior SD")
    j <- which.max(1-colSums(E^2))
    ray <- -drop(crossprod(E,E[,j]))
    ray[j] <- ray[j]+1
    ray <- ray/sqrt(sum((ray/sd[i])^2))
    a <- drop(crossprod(E,space$y))
    v[i] <- a+ray*sum((ray/sd[i])*((m[i]-a)/sd[i]))
    D <- matrix(0,length(v),1L)
    D[i,1L] <- ray
    list(m=v,D=D)
}

# Site natural parameters (precision and linear term) use standardized
# prior units. Condition the current diagonal Gaussian by a Schur complement.
large_ep <- function(m, sd, space, A, b, noise, totals) {
    i <- space$i
    u <- m[i]
    d <- sd[i]
    check(all(d>0), "Nonpositive prior SD")
    lo <- (space$lo-u)/d
    hi <- (space$hi-u)/d
    B <- sweep(A,2,d,"*")
    r <- b-drop(A%*%u)
    tau <- eta <- numeric(length(i))
    for (iter in 1:150) {
        v <- 1/(1+tau)
        a <- v*eta
        D <- sweep(B,2,sqrt(v),"*")
        if (nrow(B)) {
            K <- tcrossprod(D)
            diag(K) <- diag(K)+noise
            L <- t(chol(K))
            Z <- forwardsolve(L,cbind(r-drop(B%*%a),D))
            z <- Z[,1]
            U <- Z[,-1,drop=FALSE]
            mu <- a + sqrt(v)*drop(crossprod(U,z))
            var <- v*(1-colSums(U^2))
            logZ <- -sum(log(diag(L))) - .5*sum(z*z)
        } else {
            U <- D
            mu <- a
            var <- v
            logZ <- 0
        }
        den <- 1-tau*var
        check(all(var>0 & den>0), "Singular Gaussian conditioning")
        t <- (mu-eta*var)/den
        s <- sqrt(var/den)
        l <- (lo-t)/s
        h <- (hi-t)/s
        mass <- pnorm(h)-pnorm(l)
        check(all(mass>1e-9), "EP encountered severe truncation; use a more informative prior or scenarios")
        f <- dnorm(l)
        g <- dnorm(h)
        delta <- (f-g)/mass
        factor <- 1+(ifelse(is.finite(l),l*f,0)-ifelse(is.finite(h),h*g,0))/mass-delta^2
        check(all(factor>1e-7), "EP encountered a very narrow bound")
        prec <- pmax(0,1/factor-1)/s^2
        lin <- prec*t+delta/(s*factor)
        residual <- max(abs((t+s*delta-mu)/s),abs(factor-den))
        if (residual<1e-13) break
        tau <- tau+.65*(prec-tau)
        eta <- eta+.65*(lin-eta)
    }
    check(residual<1e-13, "Bound approximation did not converge")
    # Integral of each Gaussian site is matched to the mass inside the box.
    c0 <- log(mass)-.5*log(factor)+.5*((t/s)^2-((t/s+delta)^2)/factor)
    logZ <- logZ+sum(c0+.5*(log(v)+eta*a))
    out <- list(logZ=logZ, iter=iter)
    if (is.null(totals)) return(out)
    x <- space$v
    x[i] <- u+d*mu
    out <- c(out,list(x=x, sigma=d*sqrt(var), loc=u+d*t, scale=d*s, l=l, mass=mass))
    if (!nrow(totals)) return(out)
    X <- sweep(totals[,i,drop=FALSE],2,d*sqrt(v),"*")
    P <- tcrossprod(X,U)
    size <- rowSums(X^2)
    vv <- size-rowSums(P^2)
    # A noisy report can repeat an exact sum. Evaluate small variances
    # as a sum of squares to avoid loss of all significant digits.
    k <- which(vv < 1e-7*size)
    if (length(k)) {
        Q <- P[k,,drop=FALSE]
        z <- backsolve(t(L),t(Q))
        vv[k] <- rowSums((X[k,,drop=FALSE]-Q%*%U)^2)+colSums(noise*z^2)
    }
    c(out,list(sums=drop(totals%*%x), sumsd=sqrt(pmax(0,vv))))
}

large_table <- function(p,g,h,blocks,A,level,space,soft) {
    i <- space$i
    E <- space$E
    s <- space$v
    # Only propagate uncertainty to sums that vary on the affine space.
    # Keep every distinct reading in B, including reports of a known sum.
    if (length(soft)) {
        X <- A[soft,i,drop=FALSE]
        residual <- X-(X%*%t(E))%*%E
        soft <- soft[rowSums(residual^2)>1e-24*pmax(1,rowSums(X^2))]
    }
    varying <- A[soft,,drop=FALSE]
    B <- do.call(rbind,c(list(E),lapply(blocks,function(b) b$A[,i,drop=FALSE])))
    y <- c(space$y,unlist(lapply(blocks,function(b) b$y-drop(b$A%*%s))))
    sizes <- vapply(blocks, `[[`, integer(1), "n")
    states <- list()
    logs <- numeric()
    flags <- matrix(0,0,length(blocks))
    change <- logical()
    for (reg in which(c(1-p,p)>0)) {
        m <- g$mean+(reg-1)*g$shift
        sd <- if (reg==2) g$sd*g$inflation else g$sd
        prob <- vapply(blocks,function(b) b$p[reg],numeric(1))
        j <- which(prob>0 & prob<1)
        check(length(j)<=10L, "Over ten uncertain sources")
        check((length(states)+2^length(j))*as.double(max(dim(A)))<=3000000, "Too many cells times source patterns")
        prior <- large_ep(m,sd,space,E,space$y,numeric(nrow(E)),if (!length(blocks)) varying)
        for (r in 0:(2^length(j)-1)) {
            bad <- prob==1
            bad[j] <- as.logical(intToBits(r)[seq_along(j)])
            k <- ifelse(bad,vapply(blocks,`[[`,numeric(1),"scale"),1)
            fit <- if (!length(blocks)) prior else
                large_ep(m,sd,space,B,y,c(numeric(nrow(E)),rep(k^2,sizes)),varying)
            logs <- c(logs,log(c(1-p,p)[reg])+sum(log(ifelse(bad,prob,1-prob)))+
                           (fit$logZ-prior$logZ))
            states[[length(states)+1L]] <- fit
            flags <- rbind(flags,as.numeric(bad))
            change <- c(change,reg==2L)
        }
    }
    w <- exp(logs-log_sum(logs))
    w <- w/sum(w)
    stack <- function(key) do.call(cbind,lapply(states,`[[`,key))
    X <- stack("x")
    mean <- drop(X%*%w)
    sigma <- stack("sigma")
    loc <- stack("loc")
    scale <- stack("scale")
    base <- pnorm(stack("l"))
    mass <- stack("mass")
    check(all(is.finite(w)), "Invalid pattern weights")
    # For variable gross use the conditional mean gross within each pattern.
    gross <- colSums(abs(X))
    weight <- w/gross
    q <- weight/sum(weight)
    mixture <- function(x) pmin(pmax((pnorm((x-loc)/scale)-base)/mass,0),1)
    abs_loss <- function(x) {
        z <- (x-loc)/scale
        F <- mixture(x)
        (X[i,,drop=FALSE]-x)+2*((x-loc)*F+scale*(dnorm(z)-dnorm(stack("l")))/mass)
    }
    quant <- function(M,S,cdf) {
        tail <- (1-level)/2
        a <- apply(M-14*S,1,min)
        b <- apply(M+14*S,1,max)
        solve <- function(u) {
            l <- a; r <- b
            for (step in 1:52) {
                t <- (l+r)/2
                left <- drop(cdf(t)%*%w)<u
                l[left] <- t[left]; r[!left] <- t[!left]
            }
            (l+r)/2
        }
        list(lower=solve(tail),upper=solve(1-tail))
    }
    cells <- quant(loc,scale,mixture)
    stats <- list(mean=mean,sd=0*mean,lower=mean,upper=mean)
    stats$sd[i] <- sqrt(drop((sigma^2+(X[i,,drop=FALSE]-mean[i])^2)%*%w))
    stats$lower[i] <- cells$lower
    stats$upper[i] <- cells$upper
    known <- drop(A%*%mean)
    sums <- list(mean=known,sd=0*known,lower=known,upper=known)
    if (length(soft)) {
        M <- stack("sums"); S <- stack("sumsd")
        limits <- quant(M,S,function(t) matrix(pnorm(t,M,S),nrow(M)))
        sums$lower[soft] <- limits$lower
        sums$upper[soft] <- limits$upper
        sums$mean[soft] <- drop(M%*%w)
        sums$sd[soft] <- sqrt(drop((S^2+(M-sums$mean[soft])^2)%*%w))
    }
    x <- mean[i]
    risk <- function(y) 100*sum(abs_loss(y)%*%weight)
    initial <- risk(x)
    for (step in 1:70) {
        z <- (x-loc)/scale
        grad <- drop(mixture(x)%*%q)-.5
        w2 <- 1/pmax(drop((dnorm(z)/scale/mass)%*%q),1e-7)
        proj <- sweep(E,2,sqrt(w2),"*")
        dir <- -w2*grad
        if (nrow(E)) dir <- dir-w2*drop(crossprod(E,solve(tcrossprod(proj),E%*%dir)))
        err <- max(abs(dir/w2))
        if (err<1e-13) break
        alpha <- min(1,.995*min(c((space$lo-x)[dir<0]/dir[dir<0],
                                   (space$hi-x)[dir>0]/dir[dir>0],Inf)))
        slope <- 200*sum(grad*dir)*sum(weight)
        old <- risk(x)
        while (alpha>1e-12 && risk(x+alpha*dir)>old+.01*alpha*slope+1e-13*max(1,old))
            alpha <- alpha/2
        check(alpha>1e-12, "Unstable WAPE step")
        x <- x+alpha*dir
    }
    check(err<1e-13, "WAPE approximation did not converge")
    action <- mean
    action[i] <- x
    check(all(feasible(rbind(action,mean),h,1e-9)), "Infeasible approximate action")
    fit <- c(estimate=risk(x),posterior_mean=initial)
    check(fit[1]<=fit[2]+1e-9, "Approximation increased loss")
    list(stats=stats, sums=sums, decision=list(x=action,risk=fit,method="constrained Newton"),
         integration="expectation propagation", approximate=TRUE,
         post=list(w=w,changed=change,bad=flags,p_change=p,
              diagnostic=list(dimensions=length(i)-nrow(E),patterns=length(w),
                  iterations=max(vapply(states,`[[`,integer(1),"iter")),steps=step,
                  projected_gradient=err)))
}
