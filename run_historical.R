# Run from the repository root with Rscript run_historical.R or source("run_historical.R").
source("R/pipeline.R")
source("docs/illustrate.R")
example_result <- run_pipeline(
  manifest = "data/example/images.csv", profile = "agroecodiv",
  output_dir = "out/example", preview_id = "Godet_Florido_T60_x40_p1"
)
illustrate_pipeline(example_result)
print(example_result$groups)
