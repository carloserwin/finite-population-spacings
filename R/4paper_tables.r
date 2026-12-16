# Reproduce the numerical tables and summary statistics in the manuscript.
# This script prints results to the console and does not write any files.
# Set the root directory of the downloaded repository.
my_dir <- "/path/to/finite-population-spacings/"
source(file.path(my_dir, "R", "0extras.r"))

alpha <- 0.05

# Exact binary-population assessment (Section 6; no Monte Carlo).
exact_binary <- function(N, n, mu = .3) {
  m <- round(N * mu)
  stopifnot(abs(m / N - mu) < 1e-12)
  methods <- c("Continuous", "Discrete", "Hypergeometric")
  coverage <- expected_length <- setNames(numeric(3L), methods)
  for (h in 0:n) {
    ph <- dhyper(h, m, N - m, n)
    if (ph == 0) next
    y <- c(rep(0, n-h), rep(1, h))
    a <- rbind(interval_spacings(y, N, alpha = alpha,
                                 discrete = TRUE, mode = "exact_special"),
               interval_hypergeom(y, N, alpha = alpha))
    coverage <- coverage + ph * (a[, "lower"] <= mu + 1e-12 &
                                  a[, "upper"] >= mu - 1e-12)
    expected_length <- expected_length + ph * a[, "length"]
  }
  out <- rbind(sprintf("%.6f", coverage),
               sprintf("%.4f", expected_length))
  colnames(out) <- methods
  data.frame(N = N, n = n, Quantity = c("Coverage", "Length"),
             out, row.names = NULL, check.names = FALSE)
}

# Print table rows in LaTeX format.
latex_rows <- function(x) {
  for (i in seq_len(nrow(x))) {
    cat(paste(as.character(unlist(x[i, ], use.names = FALSE)),
              collapse = " & "), " ", "\\\\", "\n", sep = "")
  }
}

cat("\nExact binary assessment (mu = 0.3):\n")
tab_binary <- rbind(exact_binary(100, 10),
                    exact_binary(1000, 50),
                    exact_binary(1000, 100))
print(tab_binary, row.names = FALSE)

# Read summary records produced by R/3run_sim1.r.
d <- read.csv(file.path(my_dir, "RES", "interval_final.csv"),
              stringsAsFactors = FALSE)

# Check the study design and completeness of the results.
keys <- c("N", "n", "f", "type")
grid <- paper_grid()
binary <- c("binary_30", "binary_01")
labels <- c(
  spacing_C = "Corrected spacing",
  WSR_betting_RI = "WB",
  WSR_empirical_Bernstein_RI = "WE",
  WSR_Hoeffding_RI = "WH",
  Hoeffding_Serfling = "HS",
  Bernstein_Serfling_oracle = "BS (oracle)",
  Empirical_Bernstein_Serfling_refined = "EBS$^\\star$",
  Hypergeom_exact = "Hypergeometric",
  spacing_C_uncorrected = "Uncorrected spacing",
  Normal_FPC = "Normal with FPC"
)
general <- names(labels)[2:7]
stopifnot(nrow(d) == 1625L, !anyNA(d),
          !anyDuplicated(d[c(keys, "method")]),
          nrow(unique(d[keys])) == nrow(grid),
          all(d$R == 5000L), all(d$B == 1999L),
          all(d$spacing_mode == "mc"),
          all(d$coverage >= 0 & d$coverage <= 1),
          all(is.finite(d$mean_length) & d$mean_length >= 0),
          all(abs(d$coverage_mcse -
                    sqrt(d$coverage * (1-d$coverage) / d$R)) < 1e-12),
          setequal(d$method, names(labels)))
scenario_id <- function(x) paste(x$N, x$n, x$type, sep = ":")
for (method in names(labels)) {
  z <- d[d$method == method, ]
  target <- if (method == "Hypergeom_exact")
    grid[grid$type %in% binary, ] else grid
  stopifnot(nrow(z) == nrow(target),
            setequal(scenario_id(z), scenario_id(target)),
            all(abs(z$f - z$n/z$N) < 1e-12))
}
cat("\nStudy checks passed:", nrow(grid), "scenarios;",
    nrow(d), "scenario-method records.\n")

# Table: empirical coverage.
tab_coverage <- do.call(rbind, lapply(names(labels), function(method) {
  z <- d[d$method == method, "coverage"]
  data.frame(Procedure = unname(labels[method]),
             Minimum = sprintf("%.2f", 100 * min(z)),
             Average = sprintf("%.3f", 100 * mean(z)),
             Below = paste0(sum(z < 1-alpha), "/", length(z)))
}))
cat("\nEmpirical coverage (%):\n")
print(tab_coverage, row.names = FALSE)
cat("\nLaTeX rows:\n")
latex_rows(tab_coverage)

# Combine the estimated expected lengths by scenario.
wide <- reshape(d[c(keys, "method", "mean_length")],
                idvar = keys, timevar = "method", direction = "wide")
names(wide) <- sub("^mean_length\\.", "", names(wide))
stopifnot(nrow(wide) == 175L,
          !anyNA(wide[c("spacing_C", "spacing_C_uncorrected", general)]))
competitors <- as.matrix(wide[general])
wide$best_length <- apply(competitors, 1L, min)
stopifnot(all(wide$best_length > 0))
wide$best_method <- general[max.col(-competitors, ties.method = "first")]
wide$gain <- 100 * (1 - wide$spacing_C / wide$best_length)
wide$gain_raw <- 100 * (1 - wide$spacing_C_uncorrected / wide$best_length)

# Table: favorable scenarios and average percentage reductions.
ns <- sort(unique(grid$n))
fs <- sort(unique(grid$f))
cells <- matrix("", length(ns), length(fs),
                dimnames = list(ns, sprintf("%.3g", fs)))
for (i in seq_along(ns)) for (j in seq_along(fs)) {
  z <- wide[wide$n == ns[i] & wide$f == fs[j], ]
  stopifnot(nrow(z) == 7L)
  cells[i, j] <- sprintf("%d (%.1f)", sum(z$gain > 0), mean(z$gain))
}
tab_gain <- data.frame(n = ns, cells, check.names = FALSE,
                       row.names = NULL)
cat("\nFavorable scenarios (average percentage reduction):\n")
print(tab_gain, row.names = FALSE)
cat("\nLaTeX rows:\n")
latex_rows(tab_gain)

# Table: cost of the correction when n = 500 and f = 0.10.
population_labels <- c(
  binary_30 = "Binary (30\\%)",
  binary_01 = "Binary (1\\%)",
  beta_symmetric = "Symmetric beta",
  beta_skewed = "Skewed beta",
  beta_concentrated = "Concentrated beta",
  rare_high = "Rare high values",
  constant = "Constant"
)
z <- wide[wide$n == 500 & wide$f == .1, ]
z <- z[match(names(population_labels), z$type), ]
tab_cost <- data.frame(
  Population = unname(population_labels),
  Uncorrected = sprintf("%.5f", z$spacing_C_uncorrected),
  Corrected = sprintf("%.5f", z$spacing_C),
  WB = sprintf("%.5f", z$WSR_betting_RI))
cat("\nExpected lengths for n = 500, f = 0.10:\n")
print(tab_cost, row.names = FALSE)
cat("\nLaTeX rows:\n")
latex_rows(tab_cost)

# Additional statistics reported in the text.
cat("\nBest general competitor across scenarios:\n")
print(table(wide$best_method))
cat("\nScenarios where corrected spacing is shorter than every competitor:",
    sum(wide$gain > 0), "out of", nrow(wide), "\n")

g <- wide$gain[wide$n <= 100 & wide$f <= .01]
cat("\nRestricted regime (n <= 100, f <= 0.01):\n")
cat("Favorable scenarios:", sum(g > 0), "out of", length(g), "\n")
print(round(c(minimum = min(g), maximum = max(g),
              mean = mean(g), median = median(g)), 2))

cat("\nUncorrected spacing: favorable scenarios =",
    sum(wide$gain_raw > 0), "; mean gain =",
    sprintf("%.2f%%", mean(wide$gain_raw)), "\n")

z <- wide[wide$type %in% binary, ]
cat("Hypergeometric shorter than corrected spacing:",
    sum(z$Hypergeom_exact < z$spacing_C), "out of", nrow(z), "\n")
cat("Records with nonzero fallback rate:", sum(d$fallback_rate > 0), "\n")

z <- d[d$method == "spacing_C", ]
cat("\nMinimum empirical coverage for corrected spacing:\n")
print(z[which.min(z$coverage),
        c(keys, "coverage", "coverage_mcse")], row.names = FALSE)
