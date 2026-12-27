# Run from the repository root. Additional options are available in run_robust().
source("R/07_RobustSegmentation.R")
args <- if (sys.nframe() == 0L) commandArgs(trailingOnly = TRUE) else character()
if (!length(args)) {
  robust_result <- run_robust()
} else if (length(args) == 2L) {
  robust_result <- run_robust(args[1], args[2])
} else if (length(args) %in% 3:4 && args[3] %in% c("standard", "agroecodiv")) {
  if (length(args) == 4L && args[3] == "agroecodiv")
    stop("Annotations require the standard profile and a manifest with tuber IDs.")
  robust_result <- run_robust(args[1], args[2], profile = args[3],
                              annotations = if (length(args) == 4L) args[4] else NULL)
} else {
  stop("Usage: Rscript run_robust.R [manifest output_dir [standard [annotations.csv] | agroecodiv]]")
}
message("Use 10x to compare varieties. Use 40x to inspect contacts and boundaries.")
if (nrow(robust_result$phenotypes)) {
  print(head(robust_result$phenotypes[c("genotype", "unit", "n_units", "n_granules",
                                       "median_area_um2", "n_assigned", "coverage_pct")]))
  print(robust_result$shape_run)
  if (!is.null(robust_result$shape_metrics)) {
    print(robust_result$shape_metrics)
  } else {
    message("No labelled test set. Accuracy is unknown.")
  }
} else {
  message("Inspection only. No 10x fields in this run.")
  print(head(robust_result$visual_checks_40x))
}
