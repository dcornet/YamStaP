# Run from the repository root. Additional options are available in run_robust().
source("R/07_RobustSegmentation.R")
args <- if (sys.nframe() == 0L) commandArgs(trailingOnly = TRUE) else character()
if (!length(args)) {
  robust_result <- run_robust()
} else if (length(args) == 2L) {
  robust_result <- run_robust(args[1], args[2])
} else stop("Usage: Rscript run_robust.R [manifest output_dir]")
message("Use 10x to compare varieties. Use 40x to inspect contacts and boundaries.")
print(robust_result$comparison_10x)
print(robust_result$shape_counts)
print(robust_result$shape_run)
if (!is.null(robust_result$shape_metrics)) {
  print(robust_result$shape_metrics)
} else {
  message("No labelled test set. Coverage is available, accuracy is unknown.")
}
