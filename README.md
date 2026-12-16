# Nonasymptotic confidence intervals for finite population means using spacings

This repository contains R code accompanying the manuscript *Nonasymptotic confidence intervals for finite population means using spacings* by Carlos E. Rodríguez (IIMAS, Universidad Nacional Autónoma de México).

The proposed methodology constructs confidence intervals for the mean of a fixed finite population under simple random sampling without replacement. It uses corrected continuous and discrete spacing statistics and provides finite-sample coverage guarantees. The Monte Carlo implementation preserves these guarantees jointly over the sampling design and the auxiliary simulations.

The repository also contains implementations of the competing intervals considered in the manuscript, basic examples, numerical checks, and the code for the simulation study, its final summary results, and a script for reproducing the numerical tables in the manuscript.

## Requirements

- R
- No additional R packages are required for the interval calculations, examples, numerical checks, simulation study, or table reproduction.

## Repository structure

```text
finite-population-spacings/
├── README.md
├── LICENSE
├── R/
│   ├── 0extras.r
│   ├── 1audit_checks.r
│   ├── 2basic_examples.r
│   ├── 3run_sim1.r
│   └── 4paper_tables.r
└── RES/
    └── interval_final.csv
```

| File | Description |
| --- | --- |
| `R/0extras.r` | Functions for constructing confidence intervals, generating finite populations and conducting the simulation study. |
| `R/1audit_checks.r` | Numerical checks, exact enumeration for small binary populations, and tests of the individual interval functions. |
| `R/2basic_examples.r` | Stand-alone examples for general bounded populations, known binary populations, and populations with known bounds other than [0,1]. |
| `R/3run_sim1.r` | Code for the simulation study described in the manuscript. |
| `R/4paper_tables.r` | Reproduces the numerical tables and summary statistics in the manuscript from the final CSV; also computes the exact binary-population table. |
| `RES/interval_final.csv` | Final scenario-level simulation summaries (1,625 records). |

## Getting started

Download or clone the repository, and specify its location on your computer. For example, in R:

```r
# Path to the downloaded repository (modify accordingly)
my_dir <- "/path/to/finite-population-spacings/"

source(file.path(my_dir, "R", "0extras.r"))
```

The variable `my_dir` must refer to the project root, which contains the `R/` directory. When running the other scripts, modify the corresponding path at the beginning of each script. No change of the R working directory is required.

### A simple example

Generate a finite population once, then draw a simple random sample without replacement:

```r
set.seed(123)

N <- 10000
n <- 100
alpha <- 0.05
B <- 1999

population <- rbeta(N, shape1 = 0.5, shape2 = 3)
y <- sample(population, n, replace = FALSE)

IC <- interval_spacing_C(y, N, alpha, B)
ID <- interval_spacing_D(y, N, alpha, B)

rbind(IC, ID)
```

Here, `N` is the known population size, `length(y)` is the sample size, `alpha` is the nominal error probability, and `B` is the number of auxiliary Monte Carlo draws. Each individual interval function returns the lower endpoint, upper endpoint and interval length, after deterministic refinement.

The following call computes both spacing intervals and the uncorrected continuous-spacing diagnostic in a single calculation:

```r
interval_spacings(
  y, N, alpha, B,
  discrete = TRUE,
  diagnostic_raw = TRUE
)
```

The uncorrected interval is included for diagnostic comparison only; it does not have the general design-based validity guarantee of the corrected intervals.

### Competing intervals

The functions are available individually and can be applied to the same observed sample.

| Method | R function |
| --- | --- |
| Corrected continuous spacing | `interval_spacing_C(y, N, alpha, B)` |
| Corrected discrete spacing | `interval_spacing_D(y, N, alpha, B)` |
| Hoeffding–Serfling | `interval_hs(y, N, alpha)` |
| Bernstein–Serfling (oracle) | `interval_bs_oracle(y, N, sigma_N, alpha)` |
| Empirical Bernstein–Serfling | `interval_ebs(y, N, alpha)` |
| Refined empirical Bernstein–Serfling | `interval_ebs_refined(y, N, alpha)` |
| Predictable Hoeffding | `interval_wsr_h(y, N, alpha)` |
| Predictable empirical Bernstein | `interval_wsr_eb(y, N, alpha)` |
| Hedged betting without replacement | `interval_wsr_betting(y, N, alpha)` |
| Normal approximation with finite-population correction | `interval_normal_fpc(y, N, alpha)` |
| Exact hypergeometric (known binary population) | `interval_hypergeom(y, N, alpha)` |

Keep the sample in its random order of extraction when using the sequential methods. The oracle interval requires the true population standard deviation `sigma_N`; the normal interval is an asymptotic benchmark, and the hypergeometric interval should be used only when the population is known in advance to be binary.

The functions assume that the population values belong to the known interval [0,1]. For known bounds [a,b] with a < b, transform the observations by `(y-a)/(b-a)`, construct an interval on [0,1], and transform its endpoints back by `a+(b-a)*endpoint`.

For additional examples, see `R/2basic_examples.r`.

## Numerical checks

Set the project path at the beginning of `R/1audit_checks.r` and run the script. It checks the numerical examples in the manuscript, the agreement between the individual interval functions and the aggregate interface, discrete auxiliary quantiles against enumeration, and exact coverage for small binary populations.

To run the examples or the checks from R after setting the project path in the respective scripts:

```r
source(file.path(my_dir, "R", "1audit_checks.r"))
source(file.path(my_dir, "R", "2basic_examples.r"))
```

## Reproducing the numerical results

There are two ways to reproduce the numerical results: use the supplied simulation summaries to reproduce the manuscript tables, or rerun the full simulation study from scratch.

### 1. Reproduce the manuscript tables (without rerunning the simulation)

The repository includes the final results in [`RES/interval_final.csv`](RES/interval_final.csv). Set the project path at the beginning of `R/4paper_tables.r`, then run:

```r
source(file.path(my_dir, "R", "4paper_tables.r"))
```

This script checks the completeness of the results, reproduces the three simulation tables (empirical coverage, relative expected length, and the cost of the threshold correction), and reports the corresponding summary statistics, including the comparison with the shortest general competitor. It also computes the exact coverage and expected length for the binary-population examples by summing over the hypergeometric sampling distribution, independently of the CSV. The tables and statistics are printed to the R console, with LaTeX rows for the three simulation tables. No new files are written and no Monte Carlo simulations are required.

### 2. Rerun the full simulation study

The simulation study considers 175 scenarios obtained by combining five sample sizes, five sampling fractions, and seven finite-population configurations. Each scenario uses 5,000 independent simple random samples without replacement, with nominal confidence level 95% and 1,999 auxiliary Monte Carlo draws for the spacing interval.

The full study is computationally intensive. To reproduce it, specify the project path in `R/3run_sim1.r`, ensure that the `RES/` directory exists, and run the script:

```r
dir.create(file.path(my_dir, "RES"), showWarnings = FALSE,
           recursive = TRUE)

source(file.path(my_dir, "R", "3run_sim1.r"))
```

The script uses seed 123 and generates `RES/interval_final.csv`, replacing the supplied CSV if it already exists. A checkpoint file, `RES/interval_checkpoint.csv`, is updated during the simulation; it is an intermediate file and is not needed for analysing the final results. Once the full run is complete, execute `R/4paper_tables.r` again to reproduce the tables from the new results.

The full experiment is expected to produce 1,625 scenario-method summary records. The output includes estimated coverage, mean and median interval length, the 90th percentile of interval length, Monte Carlo standard errors, and the proportion of fallback intervals.

The populations in the simulation are constructed deterministically. No external datasets or confidential data are required.

## Data and code availability

All code needed to reproduce the numerical results is provided in this repository. The supplied CSV contains only aggregated results of the simulation study; it does not contain any external or confidential data.

## Citation

If you use the code or methodology, please cite the accompanying manuscript:

Carlos E. Rodríguez (2026). *Nonasymptotic confidence intervals for finite population means using spacings*. Manuscript.

