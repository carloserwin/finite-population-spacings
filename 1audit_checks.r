# Independent integration tests for the public interfaces and the study grid.
# Run from the directory containing finite_population_intervals_audited.R.
# These tests do NOT run the full numerical study.
my_dir <- "/path/to/finite-population-spacings/"
source(file.path(my_dir, "R", "0extras.r"))

# Original manuscript benchmarks, interval bounds, RI and betting checks.
check_intervals()

same_interval <- function(a,b,tol=1e-12) {
  stopifnot(length(a)==3L,length(b)==3L,
            all(abs(as.numeric(a)-as.numeric(b))<=tol))
}

# Each stand-alone function should return the same refined interval as
# ci_all; the paired spacing call should consume the same random numbers.
set.seed(9001)
cases <- list(c(0,1,0,1,0), rep(.5,5), rep(0,5),
              c(0,.1,.1,.8,1), rbeta(5,.5,3), .3, 0, 1)
for(y in cases) {
  for(N in unique(c(length(y), 10L, 100L))) {
    n <- length(y)
    binary <- all(y %in% c(0,1))
    # Construct one compatible population only for the oracle SD.
    pop <- c(y,rep(if(binary) 0 else .5,N-n))
    sig <- sqrt(mean((pop-mean(pop))^2))
    seed <- 2401
    set.seed(seed)
    a <- ci_all(y,N,B=199L,discrete=TRUE,sigma_N=sig,
                binary_population=binary,diagnostic_raw=TRUE,legacy=TRUE)
    set.seed(seed)
    sp <- interval_spacings(y,N,B=199L,discrete=TRUE,diagnostic_raw=TRUE)
    stopifnot(isTRUE(all.equal(sp,a[rownames(sp),,drop=FALSE],
                                check.attributes=FALSE,tolerance=1e-12)))
    stopifnot(identical(unname(attr(sp,'fallback')),
                        unname(attr(a,'fallback')[rownames(sp)])))
    # A C-only call omits rank simulations, so its RNG stream can differ
    # from a paired C/D call after the first block.
    set.seed(seed)
    a_c <- ci_all(y,N,B=199L,discrete=FALSE)
    set.seed(seed)
    same_interval(interval_spacing_C(y,N,B=199L),a_c['spacing_C',])
    set.seed(seed)
    same_interval(interval_spacing_D(y,N,B=199L),a['spacing_D',])
    same_interval(interval_hs(y,N),a['Hoeffding_Serfling',])
    same_interval(interval_bs_oracle(y,N,sig),a['Bernstein_Serfling_oracle',])
    same_interval(interval_ebs(y,N),a['Empirical_Bernstein_Serfling',])
    same_interval(interval_ebs_refined(y,N),
                  a['Empirical_Bernstein_Serfling_refined',])
    same_interval(interval_wsr_h(y,N),a['WSR_Hoeffding_RI',])
    same_interval(interval_wsr_eb(y,N),a['WSR_empirical_Bernstein_RI',])
    same_interval(interval_wsr_eb(y,N,running=FALSE),
                  a['WSR_empirical_Bernstein',])
    same_interval(interval_wsr_betting(y,N),a['WSR_betting_RI',])
    same_interval(interval_normal_fpc(y,N),a['Normal_FPC',])
    if(binary) same_interval(interval_hypergeom(y,N),a['Hypergeom_exact',])
  }
}
message("Direct API comparisons passed.")

# Reconstruct the generic MC calculation independently for one block.
# Use a sample with ties that is neither constant nor binary.
y <- c(.1,.1,.7,.9)
N <- 12L
n <- length(y)
B <- 199L
r <- floor((B+1)*.05/2)
set.seed(117)
q <- spacing_quantiles(y,N,B=B,discrete=TRUE,block=B)
set.seed(117)
E <- matrix(rexp(B*(n+1L)),nrow=B)
C <- cbind(rowSums(sweep(E[,-1L],2L,sort(y),'*')),
           rowSums(sweep(E[,-1L],2L,sort(1-y),'*')))/rowSums(E)
D <- t(vapply(seq_len(B),function(i) {
  R <- sort(sample.int(N,n,replace=FALSE))
  w <- (c(R[-1L],N+1L)-R)/N
  c(sum(w*sort(y)),sum(w*sort(1-y)))
},numeric(2L)))
stopifnot(max(abs(q$C-apply(C,2L,function(z) sort(z)[r])))<1e-12,
          max(abs(q$D-apply(D,2L,function(z) sort(z)[r])))<1e-12)
message("Generic MC order-statistic reconstruction passed.")

# Exact discrete auxiliary quantiles against enumeration of every rank set.
# This deliberately checks CDF ties, e.g., gamma = .5.
for(N in 2:9) for(n in seq_len(N)) {
  ranks <- combn(seq_len(N),n)
  for(h in seq_len(n)) {
    values <- sort((N+1-ranks[n-h+1L,])/N)
    for(g in c(.025,.5,.975)) {
      expected <- values[ceiling(g*length(values))]
      stopifnot(abs(qW(h,N,n,g)-expected)<1e-12)
    }
  }
}
message("Discrete auxiliary quantile enumeration passed.")

# Exhaustive binary design-based coverage of exact-quantile C, D and HG
# for small populations. This is not a simulation.
min_cov <- c(C=1,D=1,HG=1)
number_cases <- 0L
for(N in 2:14) for(n in seq_len(N)) {
  intervals <- array(NA_real_,dim=c(n+1L,3L,2L))
  for(h in 0:n) {
    y <- c(rep(0,n-h),rep(1,h))
    sp <- interval_spacings(y,N,mode='exact_special')
    intervals[h+1L,,] <- rbind(sp[,1:2],interval_hypergeom(y,N)[1:2])
    stopifnot(sp['spacing_C','lower']>=sp['spacing_D','lower']-1e-12,
              sp['spacing_C','upper']<=sp['spacing_D','upper']+1e-12)
  }
  for(m in 0:N) {
    mu <- m/N
    ph <- dhyper(0:n,m,N-m,n)
    covered <- intervals[,,1L]<=mu+1e-12 &
               intervals[,,2L]>=mu-1e-12
    cov <- drop(crossprod(ph,1*covered))
    names(cov) <- names(min_cov)
    stopifnot(all(cov>=.95-1e-12))
    min_cov <- pmin(min_cov,cov)
    number_cases <- number_cases+1L
  }
}
cat("Exact binary coverage across",number_cases,"configurations:\n")
print(min_cov)

# Verify the main study design, without running the expensive study.
grid <- paper_grid()
stopifnot(nrow(grid)==175L, sum(grid$n<=100 & grid$f<=.01)==84L,
          sum(grid$type %in% c('binary_30','binary_01'))==50L,
          all(abs(grid$n/grid$N-grid$f)<1e-14))
set.seed(9002)
small <- run_scenario(N=100L,n=10L,type='beta_skewed',R=5L,B=199L,
                      discrete=FALSE,oracle=TRUE,diagnostic_raw=TRUE)
stopifnot(nrow(small)==9L, all(is.finite(small$coverage)),
          all(is.finite(small$mean_length)),
          all(small$coverage>=0 & small$coverage<=1),
          all(small$mean_length>=0))
message("All additional audit checks passed.")
