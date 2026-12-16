# Fixed-size SRSWOR confidence intervals for populations in [0,1].
# Base R only. Input y in random extraction order for sequential methods.
# BM: Bardenet & Maillard (2015), doi:10.3150/14-BEJ605.
# WSR: Waudby-Smith & Ramdas (2020), Cor. 3.1 and 3.2;
#      Waudby-Smith & Ramdas (2024), Theorem 4 and Remark 4.
# Audited/refactored version: individual interval functions, shared refinement.
# The v3 simulation and random-number order are retained for valid inputs.
# All generic spacing calculations use the same MC rule, including ties.
# exact_special is for a priori restricted binary/constant experiments only.
# Normal FPC: asymptotic only. BS oracle: true population SD is required.
# Spacing MC coverage integrates over auxiliary randomness.

rho_fpc <- function(N, n) {
  if (n <= N/2) 1 - (n-1)/N else (1-n/N)*(1+1/n)
}

# Generalized inverse of the auxiliary rank distribution W_h / N.
qW <- function(h, N, n, gamma) {
  if (h == 0L) return(0)
  # Minimum possible rank gap is h. Lower the probability cutoff by a
  # few ulps to avoid choosing the next lattice point at a CDF tie.
  # In exact arithmetic this guard is conservative for a lower bound.
  lo <- h-1; hi <- N
  cutoff <- gamma*(1-32*.Machine$double.eps)
  while (hi-lo > 1) {
    mid <- floor((lo+hi)/2)
    if (phyper(h-1, mid, N-mid, n, lower.tail=FALSE) >= cutoff)
      hi <- mid else lo <- mid
  }
  hi/N
}

# Exact binary-population equal-tail inversion (binary support must be known).
ci_hypergeom <- function(y, N, alpha=.05) {
  stopifnot(all(y %in% c(0,1)))
  n <- length(y); h <- sum(y)
  c(qW(h,N,n,alpha/2), 1-qW(n-h,N,n,alpha/2))
}

# Both marginal auxiliary quantiles.
# mode='mc': use rank-based MC for EVERY sample (joint design/MC guarantee).
# mode='exact_special': choose in advance, only when every possible sample
# is binary or constant, or for checking exact endpoints of a fixed sample.
# Never automatically switch modes based on the realized sample.
spacing_quantiles <- function(y, N, alpha=.05, B=1999L,
                              discrete=TRUE, block=128L,
                              mode=c('mc','exact_special')) {
  mode <- match.arg(mode)
  y <- sort(y); n <- length(y); v <- 1-rev(y); g <- alpha/2
  qb <- function(h) if (h==0L) 0 else qbeta(g,h,n-h+1)
  if (mode=='exact_special' && all(y %in% c(0,1))) {
    h <- sum(y)
    return(list(C=c(qb(h),qb(n-h)),
                D=if(discrete) c(qW(h,N,n,g),qW(n-h,N,n,g)) else NULL))
  }
  if (mode=='exact_special' && all(y==y[1])) {
    return(list(C=c(y[1],1-y[1])*g^(1/n),
                D=if(discrete) c(y[1],1-y[1])*qW(n,N,n,g) else NULL))
  }
  if (mode=='exact_special')
    stop('exact_special requires a binary or constant sample.')
  stopifnot(length(B)==1L, is.finite(B), B == floor(B), B >= 1,
            length(block)==1L, is.finite(block),
            block == floor(block), block >= 1)
  r <- floor((B+1)*g)
  if (r<1 || r>B) stop('Choose B so that 1 <= floor((B+1)*alpha/2) <= B')
  # For binary or constant samples, draw the MC order statistic
  # directly, using U_(r) ~ Beta(r,B+1-r) and the generalized inverse.
  # Each endpoint has exactly the same conditional marginal law as
  # the r-th smallest of B auxiliary draws. This is NOT an exact/MC
  # switch: the MC coverage proof still applies to every sample.
  # The two tails need not use shared randomness for Bonferroni.
  if (all(y %in% c(0,1))) {
    h <- c(sum(y),n-sum(y))
    u <- rbeta(2L,r,B+1-r)
    qc <- vapply(seq_len(2L),function(j)
      if(h[j]==0) 0 else qbeta(u[j],h[j],n-h[j]+1),numeric(1))
    qd <- NULL
    if(discrete) {
      u <- rbeta(2L,r,B+1-r)
      qd <- vapply(seq_len(2L),function(j)
        qW(h[j],N,n,u[j]),numeric(1))
    }
    return(list(C=qc,D=qd))
  }
  if (all(y==y[1])) {
    scales <- c(y[1],1-y[1])
    qc <- scales*rbeta(2L,r,B+1-r)^(1/n)
    qd <- if(discrete) scales*vapply(rbeta(2L,r,B+1-r),
      function(u) qW(n,N,n,u),numeric(1)) else NULL
    return(list(C=qc,D=qd))
  }
  TC <- matrix(NA_real_, B, 2L)
  if (discrete) TD <- matrix(NA_real_, B, 2L)
  for (start in seq.int(1L,B,by=block)) {
    ids <- start:min(B,start+block-1L); b <- length(ids)
    E <- matrix(rexp((n+1)*b), nrow=b, ncol=n+1)
    EC <- E[,-1L,drop=FALSE]
    TC[ids,] <- cbind(drop(EC %*% y),drop(EC %*% v))/rowSums(E)
    if (discrete) {
      for (i in ids) {
        J <- sort(sample.int(N,n))
        w <- diff(c(J,N+1))/N
        TD[i,] <- c(sum(w*y),sum(w*v))
      }
    }
  }
  qmc <- function(a) apply(a,2L,function(x) sort(x,partial=r)[r])
  list(C=qmc(TC), D=if(discrete) qmc(TD) else NULL)
}

# Bardenet-Maillard (2015), Cor. 3.6.
kappa_fpc <- function(N,n) {
  if (n <= N/2) 4/3 + sqrt((n/N)*((n-1)/(N-n+1))) else
    4/3 + sqrt(((N-n-1)/(n+1))*((N-n)/N))
}

# Refined two-sided EBS: one common variance event for both tails.
# delta_m=alpha/7, delta_v=3*alpha/7; fixed before sampling.
ci_ebs_refined <- function(y,N,alpha=.05) {
  n <- length(y); m <- mean(y); rho <- rho_fpc(N,n)
  if(n==N) return(rep(m,2L))
  if(n==1L) return(m+c(-1,1)*sqrt(rho*log(2/alpha)/(2*n)))
  s0 <- sqrt(mean((y-m)^2))
  L <- log(7/alpha)
  sigma_upper <- min(.5,s0+(1+sqrt(1+rho))*sqrt(L/(2*n)))
  rad <- sigma_upper*sqrt(2*rho*L/n)+kappa_fpc(N,n)*L/n
  m+c(-rad,rad)
}

# WSR (2020): a_i, b_i in our manuscript.
wsr_terms <- function(y,N) {
  i <- seq_along(y)
  past_sum <- c(0,head(cumsum(y),-1L))
  rem <- N-i+1
  list(a=N/rem,b=y+past_sum/rem,past_sum=past_sum,rem=rem)
}

# Convert a sequence of symmetric intervals to a fixed-n interval.
# Running intersection is permitted by time-uniform coverage.
wsr_interval <- function(center,rad,running=TRUE) {
  if(running) c(max(center-rad),min(center+rad)) else
    c(tail(center-rad,1L),tail(center+rad,1L))
}

# WSR (2020), Cor. 3.1: constant lambda optimized at fixed n.
ci_wsr_h <- function(y,N,alpha=.05,running=TRUE) {
  n <- length(y); z <- wsr_terms(y,N)
  lambda <- sqrt(8*log(2/alpha)/n)
  den <- lambda*cumsum(z$a)
  center <- lambda*cumsum(z$b)/den
  rad <- (log(2/alpha)+seq_len(n)*lambda^2/8)/den
  wsr_interval(center,rad,running)
}

# WSR (2020), Cor. 3.2: original tuning, plus running intersection.
# The initial predictor 1/2 and variance 1/4 are fixed a priori.
ci_wsr_eb <- function(y,N,alpha=.05,running=TRUE) {
  n <- length(y); i <- seq_len(n); z <- wsr_terms(y,N)
  running_mean <- cumsum(y)/i
  past_mean <- c(.5,head(running_mean,-1L))
  past_var <- (.25+c(0,head(cumsum((y-running_mean)^2),-1L)))/i
  lambda <- pmin(.5,sqrt(2*log(2/alpha)/(n*past_var)))
  den <- cumsum(lambda*z$a)
  center <- cumsum(lambda*z$b)/den
  rad <- (cumsum((y-past_mean)^2*(-log1p(-lambda)-lambda))+
            log(2/alpha))/den
  wsr_interval(center,rad,running)
}

# WSR (2024), Eq. (26), Remark 4: fixed-n untruncated bets.
# In contrast to the 2020 EB interval, the regularized mean
# includes a pseudo-observation of 1/2.
betting_terms <- function(y,N,alpha=.05) {
  n <- length(y); i <- seq_len(n); z <- wsr_terms(y,N)
  reg_mean <- (.5+cumsum(y))/(i+1)
  past_var <- (.25+c(0,head(cumsum((y-reg_mean)^2),-1L)))/i
  z$lambda <- sqrt(2*log(2/alpha)/(n*past_var))
  z
}

# Maximum cumulative log capital in a given direction.
# Restrict m to I_det. Clamping q only protects against roundoff.
betting_logmax <- function(m,y,N,z,positive=TRUE,cB=.5,running=TRUE) {
  q <- pmax(0,pmin(1,(N*m-z$past_sum)/z$rem))
  if(positive) {
    lam <- pmin(z$lambda,cB/q)
    ell <- cumsum(log1p(lam*(y-q)))
  } else {
    lam <- pmin(z$lambda,cB/(1-q))
    ell <- cumsum(log1p(lam*(q-y)))
  }
  if(running) max(ell) else tail(ell,1L)
}

# WSR (2024), Theorem 4 and Remark 4: Hedged-WoR-CI.
# Invert each monotone log-capital on I_det by bisection.
# Return outward bracket endpoints, so numerical inversion is conservative.
# Empty sets use c(Inf,-Inf); ci_all then applies the common fallback.
ci_wsr_betting <- function(y,N,alpha=.05,cB=.5,running=TRUE,tol=1e-10) {
  n <- length(y)
  stopifnot(n>=1,N>=n,alpha>0,alpha<1,cB>0,cB<1,tol>0)
  L0 <- sum(y)/N; U0 <- L0+(N-n)/N
  if(n==N) return(rep(L0,2L))
  z <- betting_terms(y,N,alpha)
  threshold <- log(2/alpha)
  hp <- function(m) betting_logmax(m,y,N,z,TRUE,cB,running)
  hm <- function(m) betting_logmax(m,y,N,z,FALSE,cB,running)

  # Nonincreasing positive capital: accepted on the right.
  if(hp(L0)<threshold) {
    lower <- L0
  } else if(hp(U0)>=threshold) {
    return(c(Inf,-Inf))
  } else {
    lo <- L0; hi <- U0
    while(hi-lo>tol) {
      mid <- lo+(hi-lo)/2
      if(mid==lo || mid==hi) break
      if(hp(mid)>=threshold) lo <- mid else hi <- mid
    }
    lower <- lo
  }

  # Nondecreasing negative capital: accepted on the left.
  if(hm(U0)<threshold) {
    upper <- U0
  } else if(hm(L0)>=threshold) {
    return(c(Inf,-Inf))
  } else {
    lo <- L0; hi <- U0
    while(hi-lo>tol) {
      mid <- lo+(hi-lo)/2
      if(mid==lo || mid==hi) break
      if(hm(mid)<threshold) lo <- mid else hi <- mid
    }
    upper <- hi
  }
  c(lower,upper)
}

# ---- Common interval formulas and direct, user-facing API -------------------
# Low-level ci_* functions return raw endpoints. The interval_* functions
# below also apply I_det and the same empty-intersection fallback as ci_all.
# All inputs y are a single SRSWOR sample of values in [0,1], in extraction order
# for the WSR methods. N is the population size, not the sample size.

validate_sample <- function(y,N,alpha) {
  stopifnot((is.numeric(y) || is.logical(y)), !is.complex(y),
            is.null(dim(y)), length(y)>=1L, all(is.finite(y)),
            all(y>=0 & y<=1), length(N)==1L, is.finite(N),
            N==floor(N), N>=length(y), length(alpha)==1L,
            is.finite(alpha), alpha>0, alpha<1)
  invisible(TRUE)
}

deterministic_bounds <- function(y,N) {
  c(sum(y)/N,sum(y)/N+(N-length(y))/N)
}

# Apply the identical final refinement to one or more rows of raw endpoints.
# The sentinel c(Inf,-Inf) is permitted for an empty acceptance set.
finalize_intervals <- function(ans,y,N) {
  det <- deterministic_bounds(y,N)
  if (length(y)==N) {
    ans[,1L] <- det[1L]
    ans[,2L] <- det[2L]
    bad <- rep(FALSE,nrow(ans))
  } else {
    if (anyNA(ans)) stop('An interval calculation returned NA.')
    ans[,1L] <- pmax(ans[,1L],det[1L])
    ans[,2L] <- pmin(ans[,2L],det[2L])
    bad <- ans[,1L]>ans[,2L]
    if(any(bad)) ans[bad,] <- matrix(rep(det,each=sum(bad)),ncol=2L)
  }
  colnames(ans) <- c('lower','upper')
  ans <- cbind(ans,length=ans[,2L]-ans[,1L])
  attr(ans,'fallback') <- setNames(bad,rownames(ans))
  ans
}

# Return a named numeric vector; attribute fallback indicates whether I_det
# replaced an empty intersection.
finalize_one <- function(raw,y,N) {
  a <- finalize_intervals(matrix(raw,nrow=1L,
                                 dimnames=list('interval',NULL)),y,N)
  ans <- a[1L,]
  attr(ans,'fallback') <- unname(attr(a,'fallback')[1L])
  ans
}
extract_interval <- function(a,method) {
  ans <- a[method,]
  attr(ans,'fallback') <- unname(attr(a,'fallback')[method])
  ans
}

# Raw endpoints of the remaining closed-form procedures.
ci_hs <- function(y,N,alpha=.05) {
  n <- length(y); m <- mean(y)
  rad <- sqrt(rho_fpc(N,n)*log(2/alpha)/(2*n))
  m+c(-rad,rad)
}
ci_bs_oracle <- function(y,N,sigma_N,alpha=.05) {
  stopifnot(length(sigma_N)==1L,is.finite(sigma_N),sigma_N>=0)
  n <- length(y); m <- mean(y)
  if(n==N) return(rep(m,2L))
  if(n==1L) return(ci_hs(y,N,alpha))
  rad <- sigma_N*sqrt(2*rho_fpc(N,n)*log(4/alpha)/n)+
    kappa_fpc(N,n)*log(4/alpha)/n
  m+c(-rad,rad)
}
ci_ebs <- function(y,N,alpha=.05) {
  n <- length(y); m <- mean(y)
  if(n==N) return(rep(m,2L))
  if(n==1L) return(ci_hs(y,N,alpha))
  s0 <- sqrt(mean((y-m)^2))
  rad <- s0*sqrt(2*rho_fpc(N,n)*log(10/alpha)/n)+
    (7/3+3/sqrt(2))*log(10/alpha)/n
  m+c(-rad,rad)
}
ci_normal_fpc <- function(y,N,alpha=.05) {
  n <- length(y); m <- mean(y)
  if(n==N) return(rep(m,2L))
  rad <- if(n>1L) qnorm(1-alpha/2)*sqrt((1-n/N)*var(y)/n) else Inf
  m+c(-rad,rad)
}

# Convert a pair of marginal auxiliary quantiles to the raw spacing intervals.
# q$C and q$D are computed only once; the uncorrected diagnostic shares q$C.
spacing_endpoints <- function(y,N,q,discrete=TRUE,diagnostic_raw=FALSE) {
  n <- length(y); f <- n/N; cn <- (N-n+1)/N
  ans <- rbind(spacing_C=c(cn*q$C[1L],1-cn*q$C[2L]))
  if(discrete) ans <- rbind(ans,spacing_D=c(q$D[1L]-f*max(y),
                                           1-q$D[2L]+f*(1-min(y))))
  if(diagnostic_raw)
    ans <- rbind(ans,spacing_C_uncorrected=c(q$C[1L],1-q$C[2L]))
  ans
}

# Corrected C/D and (optionally) the uncorrected diagnostic, using a single MC
# calculation. Coverage of MC intervals is joint over design and simulation.
# mode='exact_special' is only for a prespecified restricted binary/constant
# population experiment or a check of a fixed sample's exact endpoints.
interval_spacings <- function(y,N,alpha=.05,B=1999L,discrete=TRUE,
                              diagnostic_raw=FALSE,
                              mode=c('mc','exact_special')) {
  validate_sample(y,N,alpha)
  mode <- match.arg(mode)
  methods <- c('spacing_C',if(discrete) 'spacing_D',
               if(diagnostic_raw) 'spacing_C_uncorrected')
  if(length(y)==N) {
    ans <- matrix(0,nrow=length(methods),ncol=2L,
                  dimnames=list(methods,NULL))
  } else {
    q <- spacing_quantiles(y,N,alpha,B,discrete,mode=mode)
    ans <- spacing_endpoints(y,N,q,discrete,diagnostic_raw)
  }
  finalize_intervals(ans,y,N)
}

# Individual spacing procedures (the paired API above is preferable when
# comparing corrected and uncorrected C using identical auxiliary draws).
interval_spacing_C <- function(y,N,alpha=.05,B=1999L,
                               mode=c('mc','exact_special')) {
  a <- interval_spacings(y,N,alpha,B,discrete=FALSE,mode=match.arg(mode))
  extract_interval(a,'spacing_C')
}
interval_spacing_D <- function(y,N,alpha=.05,B=1999L,
                               mode=c('mc','exact_special')) {
  a <- interval_spacings(y,N,alpha,B,discrete=TRUE,mode=match.arg(mode))
  extract_interval(a,'spacing_D')
}

interval_hs <- function(y,N,alpha=.05) {
  validate_sample(y,N,alpha)
  finalize_one(ci_hs(y,N,alpha),y,N)
}
interval_bs_oracle <- function(y,N,sigma_N,alpha=.05) {
  validate_sample(y,N,alpha)
  finalize_one(ci_bs_oracle(y,N,sigma_N,alpha),y,N)
}
interval_ebs <- function(y,N,alpha=.05) {
  validate_sample(y,N,alpha)
  finalize_one(ci_ebs(y,N,alpha),y,N)
}
interval_ebs_refined <- function(y,N,alpha=.05) {
  validate_sample(y,N,alpha)
  finalize_one(ci_ebs_refined(y,N,alpha),y,N)
}
interval_wsr_h <- function(y,N,alpha=.05,running=TRUE) {
  validate_sample(y,N,alpha)
  finalize_one(ci_wsr_h(y,N,alpha,running),y,N)
}
interval_wsr_eb <- function(y,N,alpha=.05,running=TRUE) {
  validate_sample(y,N,alpha)
  finalize_one(ci_wsr_eb(y,N,alpha,running),y,N)
}
interval_wsr_betting <- function(y,N,alpha=.05,cB=.5,running=TRUE,
                                 tol=1e-10) {
  validate_sample(y,N,alpha)
  finalize_one(ci_wsr_betting(y,N,alpha,cB,running,tol),y,N)
}
interval_normal_fpc <- function(y,N,alpha=.05) {
  validate_sample(y,N,alpha)
  finalize_one(ci_normal_fpc(y,N,alpha),y,N)
}
# Call only when the population support {0,1} is KNOWN in advance.
interval_hypergeom <- function(y,N,alpha=.05) {
  validate_sample(y,N,alpha)
  finalize_one(ci_hypergeom(y,N,alpha),y,N)
}

# Compute all CIs, with identical deterministic intersection.
# y must be in extraction order, or set randomize_order=TRUE.
# Known binary population is an explicit flag, not inferred from sample.
# sigma_N denotes sqrt(mean((population - population_mean)^2)) if known.
ci_all <- function(y,N,alpha=.05,B=1999L,discrete=TRUE,
                   sigma_N=NULL,binary_population=FALSE,
                   randomize_order=FALSE,diagnostic_raw=FALSE,
                   spacing_mode=c('mc','exact_special'),
                   betting=TRUE,legacy=FALSE) {
  spacing_mode <- match.arg(spacing_mode)
  n <- length(y)
  validate_sample(y,N,alpha)
  if (binary_population) stopifnot(all(y %in% c(0,1)))
  if (!is.null(sigma_N)) stopifnot(length(sigma_N)==1,
                                  is.finite(sigma_N),sigma_N>=0)
  if (randomize_order) y <- y[sample.int(n)]
  det <- deterministic_bounds(y,N)
  names_methods <- c('spacing_C',if(discrete) 'spacing_D',
                    'Hoeffding_Serfling',
                    'Empirical_Bernstein_Serfling_refined',
                    'WSR_Hoeffding_RI','WSR_empirical_Bernstein_RI',
                    if(betting) 'WSR_betting_RI',
                    if(legacy) c('Empirical_Bernstein_Serfling',
                                 'WSR_empirical_Bernstein'),
                    'Normal_FPC',
                    if(!is.null(sigma_N)) 'Bernstein_Serfling_oracle',
                    if(binary_population) 'Hypergeom_exact',
                    if(diagnostic_raw) 'spacing_C_uncorrected')
  if (n==N) {
    ans <- matrix(rep(det,each=length(names_methods)),ncol=2,
                  dimnames=list(names_methods,c('lower','upper')))
    ans <- cbind(ans,length=rep(0,nrow(ans)))
    attr(ans,'fallback') <- setNames(rep(FALSE,nrow(ans)),rownames(ans))
    return(ans)
  }
  q <- spacing_quantiles(y,N,alpha,B,discrete,mode=spacing_mode)
  sp <- spacing_endpoints(y,N,q,discrete,diagnostic_raw)
  ans <- rbind(sp,
               Hoeffding_Serfling=ci_hs(y,N,alpha),
               Empirical_Bernstein_Serfling_refined=ci_ebs_refined(y,N,alpha),
               WSR_Hoeffding_RI=ci_wsr_h(y,N,alpha,running=TRUE),
               WSR_empirical_Bernstein_RI=ci_wsr_eb(y,N,alpha,running=TRUE),
               Normal_FPC=ci_normal_fpc(y,N,alpha))
  if(betting) ans <- rbind(ans,WSR_betting_RI=ci_wsr_betting(y,N,alpha))
  if(legacy) ans <- rbind(ans,
    Empirical_Bernstein_Serfling=ci_ebs(y,N,alpha),
    WSR_empirical_Bernstein=ci_wsr_eb(y,N,alpha,running=FALSE))
  if(!is.null(sigma_N))
    ans <- rbind(ans,Bernstein_Serfling_oracle=ci_bs_oracle(y,N,sigma_N,alpha))
  if(binary_population) ans <- rbind(ans,Hypergeom_exact=ci_hypergeom(y,N,alpha))
  ans <- ans[names_methods,,drop=FALSE]
  finalize_intervals(ans,y,N)
}

# Deterministic finite populations: no superpopulation resampling.
make_population <- function(N,type) {
  u <- (seq_len(N)-.5)/N
  switch(type,
    binary_30=as.numeric(u>0.7),
    binary_01=as.numeric(u>0.99),
    beta_symmetric=qbeta(u,2,2),
    beta_skewed=qbeta(u,.5,3),
    beta_concentrated=qbeta(u,30,30),
    rare_high=ifelse(u>0.99,1,.2),
    near_constant=.5+.01*(2*u-1),
    constant=rep(.5,N),
    stop('Unknown population type'))
}

# Evaluate methods on the same R independently drawn samples from ONE population.
# MC SE is reported for coverage and mean length.
run_scenario <- function(N,n,type,R=200L,B=1999L,alpha=.05,
                         discrete=FALSE,oracle=FALSE,diagnostic_raw=TRUE,
                         spacing_mode=c('mc','exact_special'),
                         betting=TRUE,legacy=FALSE) {
  spacing_mode <- match.arg(spacing_mode)
  stopifnot(R>=1,R==floor(R))
  if(spacing_mode=='exact_special' &&
     !(type %in% c('binary_30','binary_01','constant')))
    stop('Use spacing_mode=mc for general population scenarios.')
  pop <- make_population(N,type); mu <- mean(pop)
  binary <- type %in% c('binary_30','binary_01')
  sig <- if(oracle) sqrt(mean((pop-mu)^2)) else NULL
  once <- function() {
    y <- pop[sample.int(N,n)] # unsorted: extraction order
    ci <- ci_all(y,N,alpha,B,discrete,sigma_N=sig,
                 binary_population=binary,diagnostic_raw=diagnostic_raw,
                 spacing_mode=spacing_mode,betting=betting,legacy=legacy)
    data.frame(method=rownames(ci),
               covered=(ci[,1]<=mu+1e-14 & ci[,2]>=mu-1e-14),
               length=ci[,3],fallback=unname(attr(ci,'fallback')),row.names=NULL)
  }
  all <- do.call(rbind,lapply(seq_len(R),function(j) once()))
  out <- do.call(rbind,lapply(split(all,all$method),function(a) {
    p <- mean(a$covered); z <- a$length
    data.frame(N=N,n=n,f=n/N,type=type,mu=mu,method=a$method[1],
               R=R,B=B,coverage=p,coverage_mcse=sqrt(p*(1-p)/R),
               mean_length=mean(z),length_mcse=sd(z)/sqrt(R),
               median_length=median(z),q90_length=unname(quantile(z,.9)),
               fallback_rate=mean(a$fallback),spacing_mode=spacing_mode)
  }))
  rownames(out) <- NULL; out
}

# Pilot: deliberately vary n and f separately. Includes the unfavorable fixed-f regime.
pilot_grid <- function() {
  sizes <- data.frame(N=c(100000,100000,10000,10000,1000,1000),
                      n=c(100,500,100,500,100,500))
  merge(sizes,data.frame(type=c('binary_30','binary_01','beta_symmetric',
          'beta_skewed','beta_concentrated','rare_high','constant')),by=NULL)
}
# Exact grid from the paper, in the original expand.grid order.
paper_grid <- function() {
  grid <- expand.grid(n=c(10,30,50,100,500),
                      f=c(.001,.005,.01,.05,.10),
                      type=c('binary_30','binary_01','beta_symmetric',
                             'beta_skewed','beta_concentrated','rare_high',
                             'constant'),
                      stringsAsFactors=FALSE)
  grid$N <- round(grid$n/grid$f)
  grid
}
run_study <- function(grid=pilot_grid(),R=200L,B=1999L,alpha=.05,
                      discrete=FALSE,oracle=FALSE,diagnostic_raw=TRUE,
                      seed=123,spacing_mode=c('mc','exact_special'),
                      betting=TRUE,legacy=FALSE,checkpoint=NULL) {
  spacing_mode <- match.arg(spacing_mode)
  set.seed(seed)
  out <- vector('list',nrow(grid))
  for(i in seq_len(nrow(grid))) {
    message(sprintf('%d/%d: %s N=%d n=%d',i,nrow(grid),
                    grid$type[i],grid$N[i],grid$n[i]))
    out[[i]] <- run_scenario(grid$N[i],grid$n[i],as.character(grid$type[i]),
                             R,B,alpha,discrete,oracle,diagnostic_raw,
                             spacing_mode=spacing_mode,betting=betting,legacy=legacy)
    if(!is.null(checkpoint))
      write.csv(do.call(rbind,out[seq_len(i)]),checkpoint,row.names=FALSE)
  }
  do.call(rbind,out)
}

# Exact checks from the manuscript (no Monte Carlo).
check_binary <- function() {
  y <- c(rep(0,35),rep(1,15))
  a <- ci_all(y,1000,binary_population=TRUE,spacing_mode='exact_special')
  stopifnot(max(abs(a['spacing_C',1:2]-c(.1698655712,.4732242917)))<1e-8,
            max(abs(a['spacing_D',1:2]-c(.132,.492)))<1e-8,
            max(abs(a['Hypergeom_exact',1:2]-c(.182,.442)))<1e-8)
  a
}
# Smoke tests and algebraic checks (not executed on source).
check_intervals <- function() {
  check_binary()
  # Independently calculated root values for constant sample.
  bet <- ci_wsr_betting(rep(.5,100),10000)
  stopifnot(max(abs(bet-c(.4649265159978055,.5350734840021946)))<1e-8)
  set.seed(312)
  for(N in c(10L,100L,10000L)) {
    for(y in list(0,1,.5,rep(.5,5),c(0,1,0,1,0),rbeta(5,2,5))) {
      n <- length(y)
      if(n>N) next
      a <- ci_all(y,N,B=199L,discrete=TRUE,legacy=TRUE)
      det <- c(sum(y)/N,sum(y)/N+(N-n)/N)
      stopifnot(all(is.finite(a)),all(a[,3]>=-1e-12),
                all(a[,1]>=det[1]-1e-12),all(a[,2]<=det[2]+1e-12))
      # RI dominates the final-time interval before common fallback.
      eb <- ci_wsr_eb(y,N,running=TRUE)
      eb0 <- ci_wsr_eb(y,N,running=FALSE)
      stopifnot(eb[1]>=eb0[1]-1e-12,eb[2]<=eb0[2]+1e-12)
      if(n<N) {
        z <- betting_terms(y,N)
        m <- seq(det[1],det[2],length.out=101L)
        hp <- vapply(m,betting_logmax,numeric(1),y=y,N=N,z=z,positive=TRUE)
        hm <- vapply(m,betting_logmax,numeric(1),y=y,N=N,z=z,positive=FALSE)
        stopifnot(all(diff(hp)<=1e-10),all(diff(hm)>=-1e-10))
        accepted <- m[hp<log(40) & hm<log(40)]
        bet <- ci_wsr_betting(y,N)
        if(length(accepted)) stopifnot(all(accepted>=bet[1]-1e-10),
                                       all(accepted<=bet[2]+1e-10))
      }
    }
  }
  a <- ci_all(c(.1,.5,.9),3)
  stopifnot(all(abs(a[,1:2]-.5)<1e-12),all(a[,3]==0))
  message('All smoke tests passed.')
  invisible(TRUE)
}

# Suggested calls (not executed on source):
# check_binary()
# one <- run_scenario(10000,100,'beta_skewed',R=200,B=1999)
# res <- run_study(R=200,B=1999)
# write.csv(res,'interval_pilot.csv',row.names=FALSE)
# Full paper study (875,000 sample configurations; may take substantial time):
# res <- run_study(grid=paper_grid(),R=5000L,B=1999L,alpha=.05,
#                  discrete=FALSE,oracle=TRUE,diagnostic_raw=TRUE,
#                  seed=123,spacing_mode='mc',betting=TRUE,legacy=FALSE,
#                  checkpoint='interval_checkpoint.csv')
# write.csv(res,'interval_final.csv',row.names=FALSE)
