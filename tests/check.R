# From the project root, run Rscript tests/check.R.
# Exercise the real fields first. Temporary fixtures test the optional classifier.
source("tests/real_fields.R")
source("tests/generate_fixture.R")
source("R/pipeline.R")
source("R/05_ImportMorphology.R")

scratch <- tempfile("YamStaP-")
dir.create(scratch)
tmp <- function(...) file.path(scratch, ...)
expect_error <- function(expr, pattern) {
  msg <- tryCatch({ force(expr); NULL }, error = conditionMessage)
  if (is.null(msg) || !grepl(pattern, msg, ignore.case = TRUE))
    stop("Expected an error matching '", pattern, "' in ", deparse(substitute(expr)),
         ". Received ", if (is.null(msg)) "no error" else msg)
}
equal <- function(x, y) isTRUE(all.equal(x, y, check.attributes = FALSE))

generate_fixture(tmp("fixture"))
image_file <- tmp("fixture", "images.csv")
label_file <- tmp("fixture", "labels.csv")
# All annotated centres should survive segmentation, unlike the cut-off objects.
result <- run_pipeline(image_file, label_file,
                       output_dir = tmp("example"))
g <- result$granules
q <- result$quality
stopifnot(nrow(q) == 32, all(q$kept == 16), all(q$border_removed == 1),
          all(q$small_removed == 0), nrow(g) == 512, !anyNA(g$shape),
          !anyDuplicated(g[c("image_id", "object_id")]),
          all(file.exists(tmp("example", c("granules.csv", "quality.csv", "tubers.csv",
                                            "genotypes.csv", "confusion.csv",
                                            "segmentation.png", "area_by_tuber.png")))))
labels <- read.csv(label_file, stringsAsFactors = FALSE)
# Match by image and position independently of the ordering of watershed regions.
pairs <- merge(g, labels, by = "image_id", suffixes = c("", "_label"))
pairs <- subset(pairs, abs(x_px - x_px_label) < 5 & abs(y_px - y_px_label) < 5)
stopifnot(nrow(pairs) == 512, all(pairs$shape == pairs$shape_label),
          !anyDuplicated(pairs[c("image_id", "object_id")]))

# Calibration is linear for lengths and quadratic for areas. Ratios stay fixed.
features <- c("area_um2", "perimeter_um", "radius_min_um", "radius_max_um",
              "radius_mean_um", "radius_sd_um", "major_um", "minor_um",
              "eccentricity", "radius_ratio", "axis_ratio", "sf1", "sf2_um2")
stopifnot(all(is.finite(as.matrix(g[features]))), all(g$um_per_px == 0.44),
          all(g$major_um >= g$minor_um & g$minor_um > 0),
          equal(g$radius_ratio, g$radius_min_um / g$radius_max_um),
          equal(g$axis_ratio, g$minor_um / g$major_um),
          equal(g$sf1, pi * g$major_um * g$minor_um / (4 * g$area_um2)),
          equal(g$sf2_um2, (g$sf1 - 1) * g$area_um2))
preview <- g[g$image_id == result$preview_id, ]
pixels <- measure_granules(result$field$labels, 1)
for (key in features) {
  power <- if (endsWith(key, "_um2")) 2 else as.integer(endsWith(key, "_um"))
  stopifnot(equal(preview[[key]], pixels[[key]] * 0.44^power))
}
stopifnot(equal(pixels$area_um2, tabulate(EBImage::imageData(result$field$labels))))
expect_error(measure_granules(result$field$labels, 0), "positive calibration")

# Check the sampling unit and the actual rows used for training and evaluation.
train <- g$split == "train"
test <- g$split == "test"
stopifnot(all(table(g$shape[train]) == 96), all(table(g$shape[test]) == 32),
          length(unique(g$tuber[train])) == 6, length(unique(g$tuber[test])) == 2,
          !length(intersect(g$tuber[train], g$tuber[test])),
          identical(as.character(result$model$y), g$shape[train]),
          all(g$predicted %in% g$shape), all(g$vote_fraction >= 0.25 & g$vote_fraction <= 1),
          sum(result$confusion) == 128, all(rowSums(result$confusion) == 32),
          nrow(result$tubers) == 8, all(result$tubers$n_images == 4),
          all(result$tubers$n_granules == 64), nrow(result$genotypes) == 2,
          all(result$genotypes$n_tubers == 4), all(result$genotypes$n_granules == 256),
          all(rowSums(result$tubers[paste0("pct_", names(shape_colors))]) == 100))
# Replacing all held-out labels must leave the fitted trees unchanged.
changed <- g
changed$shape[test] <- "round"
refit <- classify_granules(changed)
stopifnot(identical(result$model$forest, refit$model$forest))
expect_error(classify_granules(g[g$shape != "round", ]), "four shapes")

# Reuse one held-out field without labels, with and without the trained model.
images <- read_manifest(image_file)
one <- images[images$image_id == result$preview_id, ]
stopifnot(file.copy(one$file, tmp("field.png")))
one$file <- "field.png"
one$split <- NULL
manifest <- tmp("images.csv")
write.csv(one, manifest, row.names = FALSE)
plain <- run_pipeline(manifest, output_dir = tmp("plain"), plots = FALSE)
pred <- run_pipeline(manifest, output_dir = tmp("predict"), model = result$model,
                     plots = FALSE)
stopifnot(is.null(plain$model), is.null(plain$confusion), all(is.na(plain$granules$shape)),
          !"predicted" %in% names(plain$granules), equal(plain$granules[features], preview[features]),
          all(pred$granules$split == "predict"), is.null(pred$confusion),
          identical(pred$granules$predicted, preview$predicted))

# Invalid splits, annotations and coordinates should fail with actionable errors.
two <- rbind(one, one)
two$split <- c("train", "test")
two$image_id[2] <- "other"
two$file[2] <- "other.png"
stopifnot(file.copy(tmp("field.png"), tmp("other.png")))
write.csv(two, manifest, row.names = FALSE)
expect_error(read_manifest(manifest), "same genotype and tuber")
points <- labels[labels$image_id == result$preview_id, ]
bad <- function(row) {
  write.csv(row, tmp("bad.csv"), row.names = FALSE)
  read_annotations(tmp("bad.csv"), images)
}
expect_error(bad(transform(points, image_id = "unknown")), "Unknown image_id")
expect_error(bad(transform(points, shape = "unknown")), "shape class")
check_points <- function(p) match_points(result$field$labels, p, result$preview_id)
expect_error(check_points(transform(points[1, ], x_px = 0)), "coordinates")
expect_error(check_points(transform(points[1, ], x_px = 1, y_px = 257)), "outside")
expect_error(check_points(points[c(1, 1), ]), "Multiple annotations")

# One connected foreground component should split at the neck of two discs.
discs <- outer(1:90, 1:128, function(y, x) {
  inside <- pmin((x - 44)^2, (x - 84)^2) + (y - 45)^2 <= 24^2
  ifelse(inside, 0.2, 0.9) + y / 5000
})
png::writePNG(discs, tmp("discs.png"))
pair <- segment_field(tmp("discs.png"))
stopifnot(max(EBImage::bwlabel(pair$mask)) == 1, pair$qc$kept == 2,
          pair$qc$border_removed == 0)

# Mixed decimal marks, unequal tuber sizes, separate zooms and an invalid radius.
writeLines(c(
  "Var;Loc;Year;Experiment;Zoom;TuberNo;PicNo;s.area;s.radius.min;s.radius.max;m.eccentricity",
  "A;Lab;2023;E;20;01;1;10,5;2;4;0,2",
  "A;Lab;2023;E;20;01;2;20.5;2;4;0.4",
  "A;Lab;2023;E;20;02;1;60.5;3;4;0.6",
  "A;Lab;2023;E;40;01;1;101;3;5;0.5",
  "A;Lab;2023;E;40;01;2;101;7;5;0.5"
), tmp("input.csv"))
import <- suppressWarnings(summarize_morphology(tmp("input.csv"), tmp("morphology")))
z20 <- subset(import$genotypes, Zoom == "20")
stopifnot(import$quality$retained_rows == 4, import$quality$invalid_radii == 1,
          nrow(import$tubers) == 3, nrow(import$genotypes) == 2, nrow(z20) == 1,
          z20$n_tubers == 2, z20$n_images == 3, z20$median_area == 38,
          z20$mad_area == 22.5, z20$median_radius_ratio == 0.625,
          equal(z20$median_eccentricity, 0.45))
message("YamStaP checks passed.")
