# Run the Florido diagnostic separately from the historical analysis.
# Usage: Rscript compare_objectives.R
source("R/06_CompareObjectives.R")
source("R/plot_objectives.R")

objective_diagnostic <- function(manifest = "data/example/images.csv",
                                 registration = "data/example/registration.csv",
                                 output_dir = "out/example/objectives", workers = 1L) {
  images <- read_manifest(manifest, "agroecodiv")
  fits <- read.csv(registration, stringsAsFactors = FALSE)
  accepted <- fits[fits$status == "accepted", ]
  stopifnot(nrow(accepted) > 0L, all(accepted$image_id_40 %in% images$image_id),
            all(accepted$image_id_10 %in% images$image_id))
  mask_dir <- tempfile("objective_masks_")
  candidates <- scan_objectives(images, workers, mask_dir)
  result <- write_objective_results(images, candidates, output_dir, fits, mask_dir)
  extra <- c(list(common_granules = common_measurements(images, candidates)),
             florido_check(images, candidates, mask_dir))
  for (key in names(extra))
    write.csv(extra[[key]], file.path(output_dir, paste0(key, ".csv")), row.names = FALSE)
  objective_evidence(images, candidates, fits, result$matches, mask_dir,
                     file.path(output_dir, "florido.png"))
  invisible(c(result, extra))
}

if (sys.nframe() == 0L) {
  result <- objective_diagnostic()
  print(subset(result$comparisons, genotype == "Florido" & method %in%
                 c("historical", "fixed_100", "strict_100", "common_100"),
               select = c(method, median_um2_10, median_um2_40, delta_pct)), row.names = FALSE)
  print(result$windows)
}
