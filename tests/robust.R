# Run from the repository root with Rscript tests/robust.R.
# Read the bundled real photographs and compare results to the example tables.
source("R/07_RobustSegmentation.R")
check_robust <- function() {
  output <- tempfile("robust_results")
  warned <- FALSE
  z <- withCallingHandlers(run_robust(output_dir = output), warning = function(w) {
    if (grepl("Cluster alert", conditionMessage(w), fixed = TRUE)) {
      warned <<- TRUE
      invokeRestart("muffleWarning")
    }
  })
  expected <- read.csv("out/example/robust/fields.csv")
  q <- z$quality
  g <- z$granules
  stopifnot(warned, sum(q$cluster_objects) == nrow(z$clusters),
            all(q$status[q$cluster_objects > 0] == "review"),
            all(is.na(g$shape_call[g$cluster_alert != "none"])),
            all(is.na(g$shape_call[g$objective == "x40"])),
            all(g$shape_status[g$objective == "x40"] == "visual_only"),
            nrow(z$comparison_10x) == 2, all(z$comparison_10x$objective == "x10"),
            all(z$visual_checks_40x$objective == "x40"),
            all(z$shape_counts$objective == "x10"),
            all(rowSums(z$shape_counts[names(shape_colors)]) == z$shape_counts$n_assigned),
            all(with(z$shape_counts, n_granules == n_assigned + n_ambiguous + n_clusters_or_irregular)),
            setequal(na.omit(g$shape_call), names(shape_colors)))
  stopifnot(nrow(q) == 12, all(q$kept > 0), sum(q$kept) == nrow(z$granules),
            all(q$working_um_per_px == 0.44), all(q$channel == "green"),
            all(q$width_px == ifelse(grepl("x40", q$image_id), 640, 2560)),
            all(z$granules$area_um2 >= 100), all(z$groups$n_fields == 3),
            all(z$groups$n_empty == 0), nrow(z$review) > 0,
            all(z$review$sf1 > 1.12))
  # Permit tiny differences across JPEG decoders and library builds.
  actual <- z$fields[match(expected$image_id, z$fields$image_id), ]
  stopifnot(all(abs(actual$n_granules - expected$n_granules) <= 1),
            all(abs(actual$median_area_um2 / expected$median_area_um2 - 1) < 0.02))
  for (id in q$image_id) {
    labels <- png::readPNG(file.path(output, "masks", paste0(id, ".png")), info = TRUE)
    stopifnot(attr(labels, "info")$bit.depth == 16)
    sizes <- tabulate(round(labels * 65535))
    measured <- z$granules[z$granules$image_id == id, ]
    stopifnot(all(sizes > 0), identical(seq_along(sizes), measured$object_id),
              all(abs(sizes * 0.44^2 - measured$area_um2) < 1e-8))
  }
  # Check the alternative manifest format and a higher size floor.
  manifest <- read.csv("data/example/images.csv")[c(7, 10), c("image_id", "file", "genotype", "um_per_px", "objective")]
  manifest$objective <- c("10x", "40X")
  manifest$file <- normalizePath(file.path("data/example", manifest$file), winslash = "/")
  manifest$tuber <- "unit_test"
  tmp <- tempfile(fileext = ".csv")
  write.csv(manifest, tmp, row.names = FALSE)
  result <- run_robust(tmp, tempfile("standard"), jobs = 1L, min_area_um2 = 200,
                       profile = "standard")
  stopifnot(all(result$granules$area_um2 >= 200), result$genotypes$n_tubers == 1,
            nrow(result$visual_checks_40x) == 1L, result$tubers$n_images == 1L,
            result$phenotypes$n_granules == sum(result$granules$objective == "x10"),
            all(result$granules$shape_status[result$granules$objective == "x40"] == "visual_only"))
  message("Robust segmentation, label maps and measurements passed.")
}
check_robust()
