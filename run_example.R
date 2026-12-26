# Run the complete synthetic example from the repository root.
# Usage: Rscript run_example.R    or    source("run_example.R")
source("R/pipeline.R")
source("R/05_ImportMorphology.R")
source("docs/illustrate.R")
example_result <- run_pipeline("data/example/images.csv", "data/example/labels.csv",
                               output_dir = "out/example")
illustrate_pipeline(example_result)

# Provide the same synthetic objects in the older semicolon-separated format.
# This lets readers try the table-only route using base R.
example_table <- with(example_result$granules, data.frame(
  Year = "simulated", Experiment = "demo", Loc = "virtual", Var = genotype,
  TuberNo = tuber, Zoom = "fixed", PicNo = image_id, s.area = area_um2,
  s.radius.min = radius_min_um, s.radius.max = radius_max_um,
  m.eccentricity = eccentricity, CoefApl = radius_ratio
))
write.table(example_table, "data/example/morphology.csv", sep = ";", row.names = FALSE)
table_result <- summarize_morphology("data/example/morphology.csv", "out/example/morphology")
stopifnot(isTRUE(all.equal(table_result$genotypes$median_area,
                          example_result$genotypes$median_tuber_area_um2)))
print(example_result$genotypes)
print(example_result$confusion)
