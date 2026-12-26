# Run from the project root with Rscript tests/objectives.R.
# Keep the historical demo intact and exercise the extra analysis in tempdir().
source("compare_objectives.R")
out <- tempfile("comparison_")
d <- objective_diagnostic(output_dir = out)
a <- subset(d$comparisons, genotype == "Florido")
observed <- subset(a, method == "historical")
contrast <- subset(a, method == "common_100")
close_to <- function(x, y) isTRUE(all.equal(x, y, tolerance = 1e-6))
stopifnot(observed$n_objects_10 == 301, observed$n_objects_40 == 27,
          close_to(observed$median_um2_10, 765.1072),
          close_to(observed$median_um2_40, 623.9728),
          contrast$n_objects_10 == 351, contrast$n_objects_40 == 27,
          close_to(contrast$median_um2_10, 674.5024),
          all(d$common_granules$area_um2 >= 100),
          all(d$common_granules$um_per_px == 0.44),
          !anyDuplicated(d$common_granules[c("image_id", "candidate")]),
          d$windows$n_triplets == 4096L, nrow(d$tiles) == 48L,
          close_to(d$windows$fraction_at_or_below_40, 0.40625),
          sum(!duplicated(d$splits[c("image_id", "parent")]) & d$splits$children > 1) == 20,
          file.exists(file.path(out, "florido.png")))

# Confirm that the transform maps the same eleven interior regions, even if a
# stronger overlap criterion is applied. Field numbers differ across objectives.
p <- subset(d$matches, grid == "archive")
stopifnot(nrow(p) == 11L, all(p$iou > 0.85 & p$iou <= 1),
          all(p$image_id_10 == "Godet_Florido_T60_x10_p3"),
          all(p$image_id_40 == "Godet_Florido_T60_x40_p1"),
          !anyDuplicated(p$candidate_10), !anyDuplicated(p$candidate_40),
          close_to(median(p$delta_pct), 4.041353),
          close_to(median(p$area_10), 523.4944),
          close_to(median(p$area_40), 556.6))
# Both endpoint medians matter. Increasing the area floor cannot add objects.
for (zoom in c("10","40")) {
  k <- match(paste0("common_", c(0, 50, 100, 150, 200, 250, 300)), a$method)
  stopifnot(all(diff(a[[paste0("n_objects_", zoom)]][k]) <= 0))
}
for (file in list.files(out, pattern = "[.]csv$")) {
  new <- read.csv(file.path(out, file))
  saved <- read.csv(file.path("out/example/objectives", file))
  stopifnot(close_to(new, saved))
}
message("Objective comparison checks passed.")
