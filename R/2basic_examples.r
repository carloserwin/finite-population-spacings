# Basic examples for nonasymptotic finite-population confidence intervals.
# Run from the directory containing this file and
# extras.r
# All code uses base R only.
my_dir <- "/path/to/finite-population-spacings/"
source(file.path(my_dir, "R", "0extras.r"))
# Example 1: one finite population, one SRSWOR sample.
set.seed(20261216)
N <- 300
n <- 20
alpha <- 0.05
B <- 1999L

# Generate the population once; condition on these fixed values.
population <- rbeta(N, shape1=0.5, shape2=3)
y <- population[sample.int(N, n, replace=FALSE)]
# Do NOT sort y: the WSR procedures require extraction order.
mu_N <- mean(population)
sigma_N <- sqrt(mean((population-mu_N)^2)) # known only in this example

# Our continuous and discrete spacing intervals, obtained in one call.
# Both use the valid Monte Carlo order-statistic rule.
# The uncorrected diagnostic shares the continuous auxiliary quantiles.
spacing <- interval_spacings(y, N, alpha, B, discrete=TRUE,
                             diagnostic_raw=TRUE)
spacing

# The two corrected procedures can also be called INDIVIDUALLY.
# Separate calls use fresh auxiliary simulations, so their Monte Carlo
# endpoints need not agree with the paired call above.
IC <- interval_spacing_C(y, N, alpha, B)
ID <- interval_spacing_D(y, N, alpha, B)
cat("\nIndividual spacing calls (fresh auxiliary draws):\n")
round(rbind(spacing_C=IC, spacing_D=ID), 6)

# Concentration inequalities: explicit, individual function calls.
HS       <- interval_hs(y, N, alpha)
BS       <- interval_bs_oracle(y, N, sigma_N, alpha)
EBS      <- interval_ebs(y, N, alpha)
EBS_star <- interval_ebs_refined(y, N, alpha)

# Predictable methods, with running intersection at the fixed target n.
WH <- interval_wsr_h(y, N, alpha, running=TRUE)
WE <- interval_wsr_eb(y, N, alpha, running=TRUE)
WB <- interval_wsr_betting(y, N, alpha, cB=0.5, running=TRUE)

# Classical normal interval with finite-population correction.
# Asymptotic benchmark; unlike the corrected spacing intervals, it does
# not have a uniform nonasymptotic coverage guarantee.
normal <- interval_normal_fpc(y, N, alpha)

results <- rbind(spacing,
                 Hoeffding_Serfling=HS,
                 Bernstein_Serfling_oracle=BS,
                 Empirical_Bernstein_Serfling=EBS,
                 Empirical_Bernstein_Serfling_refined=EBS_star,
                 WSR_Hoeffding_RI=WH,
                 WSR_empirical_Bernstein_RI=WE,
                 WSR_betting_RI=WB,
                 Normal_FPC=normal)
results <- cbind(results,
                 covers_mean=results[,"lower"]<=mu_N+1e-14 &
                             results[,"upper"]>=mu_N-1e-14)
cat("\nExample 1: fixed finite population, mean =", mu_N, "\n")
print(round(results, 6))

# Example 2: a population KNOWN to be binary.
set.seed(20261217)
N_bin <- 1000L
n_bin <- 50L
population_bin <- sample(c(rep(0, 700L), rep(1, 300L)))
y_bin <- population_bin[sample.int(N_bin, n_bin, replace=FALSE)]

# Here exact auxiliary quantiles are available; the exact-special rule
# was chosen in advance because the support is known to be binary.
spacing_bin <- interval_spacings(y_bin, N_bin, alpha,
                                 discrete=TRUE, mode="exact_special")
HG <- interval_hypergeom(y_bin, N_bin, alpha)
binary_results <- rbind(spacing_bin, Hypergeom_exact=HG)
cat("\nExample 2: known binary support, mean =", mean(population_bin), "\n")
print(round(binary_results, 6))

# A binary-looking SAMPLE alone does not justify Hypergeom_exact, nor
# choosing exact_special adaptively. For general populations use mode="mc",
# including when the realized observations happen to be all zero or one.

# Example 3: known bounds [a,b] other than [0,1].
# Transform the sample using the known support, not its observed extrema.
a <- 10
b <- 50
y_ab <- a+(b-a)*y
I01 <- interval_spacing_C((y_ab-a)/(b-a), N, alpha, B)
Iab <- c(lower=a+(b-a)*unname(I01["lower"]),
         upper=a+(b-a)*unname(I01["upper"]),
         length=(b-a)*unname(I01["length"]))
cat("\nExample 3: known support [10,50]\n")
print(round(Iab, 6))
