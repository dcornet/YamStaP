# Run from the repository root with Rscript tests/annotation_points.R.
source("R/01_SegmentGranules.R")
source("R/08_ShapeScreening.R")
source("R/12_AnnotationPoints.R")
local({
  output <- "out/example/robust"
  g <- read.csv(file.path(output, "granules.csv"), colClasses = c(image_id = "character"))
  eligible <- with(g, objective == "x10" & sf1 <= 1.12 & cluster_alert == "none")
  points <- annotation_points(g, output)
  stopifnot(identical(names(points), c("image_id", "object_id", "x_px", "y_px", "shape")),
            identical(points$image_id, g$image_id[eligible]),
            identical(points$object_id, g$object_id[eligible]),
            any(g$shape_status[eligible] == "ambiguous"), all(points$shape == ""),
            is.integer(points$x_px), is.integer(points$y_px),
            nrow(annotation_points(g[!eligible, ], output)) == 0L)

  # In-memory row numbers let us check each match without assigning shapes.
  points$shape <- as.character(which(eligible))
  checked <- shape_points(g, points[rev(seq_len(nrow(points))), ], output)
  stopifnot(identical(checked$shape[eligible], as.character(which(eligible))),
            all(is.na(checked$shape[!eligible])))
  stale <- points[1, ]
  stale$object_id <- stale$object_id + 1L
  stopifnot(inherits(try(shape_points(g, stale, output), silent = TRUE), "try-error"))
  message("Annotation round trip passed for ", nrow(points), " eligible granules.")
})
