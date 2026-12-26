# From the project root, run Rscript tests/real_fields.R.
# Use only the bundled JPEGs. No external archive or fitted model is needed.
local({
  source("R/pipeline.R", local = TRUE)
  source("R/00_AgroEcoDiv.R", local = TRUE)
  manifest <- "data/example/images.csv"
  images <- read.csv(manifest, stringsAsFactors = FALSE)
  stopifnot(nrow(images) == 12L, !anyDuplicated(images$image_id),
            all(images$site == "Godet"), all(images$temperature_C == 60),
            all(images$file == paste0("images/", images$image_id, ".jpeg")),
            all(file.exists(file.path(dirname(manifest), images$file))),
            all(table(images$genotype, images$objective, images$field) == 1L))

  # Rebuild the index in another directory and check that all paths still resolve.
  index <- tempfile(fileext = ".csv")
  agroecodiv_manifest("data/example/images", index)
  rebuilt <- read_manifest(index, "agroecodiv")
  original <- read_manifest(manifest, "agroecodiv")
  rebuilt <- rebuilt[match(original$image_id, rebuilt$image_id), ]
  rownames(rebuilt) <- NULL
  stopifnot(identical(original, rebuilt))
  # A working-grid scale in place of a native calibration must be rejected.
  rebuilt$file <- normalizePath(rebuilt$file, winslash = "/", mustWork = TRUE)
  rebuilt$um_per_px[1] <- rebuilt$um_per_px[1] * 4
  write.csv(rebuilt, index, row.names = FALSE)
  err <- tryCatch(read_manifest(index, "agroecodiv"), error = conditionMessage)
  stopifnot(is.character(err), grepl("calibration", err, ignore.case = TRUE))

  result <- run_pipeline(manifest, profile = "agroecodiv", output_dir = tempdir(), plots = FALSE)
  g <- result$granules
  q <- result$quality
  f <- result$fields
  groups <- result$groups
  stopifnot(all(c("image_id", "genotype", "site", "temperature_C", "objective", "field",
                  "object_id", "x_px", "y_px", "um_per_px", "working_um_per_px",
                  "touches_border") %in% names(g)),
            all(c("image_id", "brush_px", "candidates", "kept", "border_removed",
                  "small_removed", "retained_on_border") %in% names(q)),
            all(c("image_id", "n_granules", "median_area_um2") %in% names(f)),
            all(c("genotype", "objective", "n_fields", "n_granules",
                  "median_field_area_um2") %in% names(groups)),
            all(g$site == "Godet"), all(g$temperature_C == 60),
            is.null(result$model), is.null(result$confusion), is.null(result$tubers),
            !any(c("tuber", "shape", "predicted", "vote_fraction") %in% names(g)),
            all(dim(result$field$rgb) == c(640, 480, 3)),
            all(dim(result$field$labels) == c(640, 480)))

  # Reference counts from the bundled fields, ordered by genotype, objective and field.
  ids <- with(expand.grid(field = paste0("p", 1:3), objective = c("x10", "x40"),
                          genotype = c("Belep", "Florido")),
              paste("Godet", genotype, "T60", objective, field, sep = "_"))
  kept <- c(54, 87, 105, 6, 5, 5, 84, 110, 107, 11, 7, 9)
  rim <- c(1, 0, 0, 0, 0, 0, 1, 2, 1, 0, 0, 0)
  stopifnot(setequal(ids, images$image_id), nrow(f) == 12L, nrow(q) == 12L,
            nrow(g) == sum(kept), !anyDuplicated(g[c("image_id", "object_id")]),
            is.logical(g$touches_border), !anyNA(g$touches_border),
            all(q$kept[match(ids, q$image_id)] == kept),
            all(q$brush_px[match(ids, q$image_id)] == rep(c(5, 25), each = 3, times = 2)),
            all(q$retained_on_border[match(ids, q$image_id)] == rim),
            all(q$kept + q$border_removed + q$small_removed == q$candidates),
            all(f$n_granules[match(ids, f$image_id)] == kept),
            all(tabulate(match(g$image_id[g$touches_border], ids), 12) == rim))

  # Check all thirteen descriptors and the physical units of the 640 x 480 grid.
  traits <- c("area_um2", "perimeter_um", "radius_min_um", "radius_max_um",
              "radius_mean_um", "radius_sd_um", "major_um", "minor_um",
              "eccentricity", "radius_ratio", "axis_ratio", "sf1", "sf2_um2")
  equal <- function(a, b) isTRUE(all.equal(a, b, check.attributes = FALSE))
  px <- g$area_um2 / g$working_um_per_px^2
  ellipse <- pi * g$major_um * g$minor_um / 4
  stopifnot(all(is.finite(as.matrix(g[traits]))),
            all(g$image_id == paste("Godet", g$genotype, "T60", g$objective, g$field, sep = "_")),
            all(g$um_per_px == c(x10 = 0.44, x40 = 0.11)[g$objective]),
            all(g$working_um_per_px == 4 * g$um_per_px),
            all(g$x_px >= 1 & g$x_px <= 640 & g$y_px >= 1 & g$y_px <= 480),
            all(px > 0), equal(px, round(px)), all(g$major_um >= g$minor_um & g$minor_um > 0),
            equal(g$radius_ratio, g$radius_min_um / g$radius_max_um),
            equal(g$axis_ratio, g$minor_um / g$major_um),
            equal(g$sf1, ellipse / g$area_um2), equal(g$sf2_um2, ellipse - g$area_um2))
  lab <- EBImage::imageData(result$field$labels)
  preview <- g[g$image_id == result$preview_id, ]
  edge <- c(lab[c(1, 640), ], lab[, c(1, 480)])
  stopifnot(identical(preview$touches_border, preview$object_id %in% edge),
            equal(preview$area_um2, tabulate(lab)[preview$object_id] * preview$working_um_per_px^2))

  # Each field contributes one median, independently of its number of objects.
  stopifnot(nrow(groups) == 4L, all(groups$n_fields == 3L),
            all(table(groups$genotype, groups$objective) == 1L))
  for (i in seq_along(ids)) {
    objects <- g[g$image_id == ids[i], ]
    stopifnot(identical(sort(objects$object_id), seq_len(kept[i])),
              equal(f$median_area_um2[f$image_id == ids[i]], median(objects$area_um2)))
  }
  for (i in seq_len(nrow(groups))) {
    rows <- f[f$genotype == groups$genotype[i] & f$objective == groups$objective[i], ]
    stopifnot(sum(rows$n_granules) == groups$n_granules[i],
              equal(median(rows$median_area_um2), groups$median_field_area_um2[i]))
  }
  message("AgroEcoDiv field checks passed.")
})
