# Directory where the file R is
my_dir <- "/path/to/finite-population-spacings/"
source(file.path(my_dir, "R", "0extras.r"))

res_dir <- file.path(my_dir, "RES")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

res <- run_study(
  grid = paper_grid(),
  R = 5000,
  B = 1999,
  alpha = 0.05,
  discrete = FALSE,
  oracle = TRUE,
  diagnostic_raw = TRUE,
  seed = 123,
  spacing_mode = "mc",
  betting = TRUE,
  legacy = FALSE,
  checkpoint = file.path(res_dir, "interval_checkpoint.csv")
)

write.csv(res, file.path(res_dir, "interval_final.csv"), row.names = FALSE)