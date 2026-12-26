# 01. Segment starch granules in one calibrated microscope field
# Usage: source("R/pipeline.R"); field <- segment_field("data/my_field.png")
# Input: a single grayscale or RGB image with dark granules on a pale background.
# Output: grayscale, closed and thresholded images, labels and quality checks.

segment_field <- function(file, brush_px = 5L, tolerance = 2,
                          min_area_px = 25L, dark = TRUE) {
  if (!file.exists(file)) stop("Missing image: ", file)
  if (length(brush_px) != 1L || !is.finite(brush_px) || brush_px < 1 ||
      brush_px %% 2 != 1) stop("brush_px must be a positive odd integer.")
  if (length(min_area_px) != 1L || !is.finite(min_area_px) || min_area_px < 1 ||
      min_area_px %% 1 != 0) stop("min_area_px must be a positive integer.")
  if (length(tolerance) != 1L || !is.finite(tolerance) || tolerance < 0)
    stop("tolerance must be non-negative.")

  img <- EBImage::readImage(file)
  gray <- EBImage::channel(img, "luminance")
  if (length(dim(gray)) != 2L)
    stop("Use a single image plane for ", file)
  if (!dark) gray <- 1 - gray
  closed <- EBImage::closing(gray, EBImage::makeBrush(brush_px, shape = "disc"))
  if (diff(range(closed)) < 1 / 255) stop("No measurable contrast in ", file)
  threshold <- as.numeric(EBImage::otsu(closed))
  mask <- closed < threshold
  if (!any(mask) || all(mask)) stop("Check the threshold and polarity of ", file)

  # Separate touching objects before excluding incomplete granules.
  ids <- EBImage::watershed(EBImage::distmap(mask), tolerance = tolerance)
  m <- EBImage::imageData(ids)
  edge <- unique(c(m[c(1, nrow(m)), ], m[, c(1, ncol(m))]))
  edge <- edge[edge > 0L]
  tiny <- setdiff(which(tabulate(m) < min_area_px), edge)
  reject <- c(edge, tiny)
  if (length(reject)) ids <- EBImage::rmObjects(ids, reject)
  if (max(ids) == 0L) stop("No complete granules retained in ", file)
  qc <- data.frame(threshold = threshold, foreground_fraction = mean(mask),
                   border_removed = length(edge), small_removed = length(tiny),
                   kept = max(ids))
  list(gray = gray, closed = closed, mask = mask, labels = ids, qc = qc)
}

# Associate point annotations with the exact watershed region under each point.
# EBImage indexes matrices by [x, y], starting at the top left of the field.
match_points <- function(labels, points, image_id) {
  x <- points$x_px
  y <- points$y_px
  size <- dim(labels)
  if (!is.numeric(x) || !is.numeric(y) || any(!is.finite(c(x, y))) ||
      any(x < 1 | x > size[1] | x %% 1 != 0 | y < 1 | y > size[2] | y %% 1 != 0))
    stop("Check the 1-based x_px and y_px coordinates in ", image_id)
  object <- EBImage::imageData(labels)[cbind(x, y)]
  if (any(object == 0L))
    stop("An annotation falls outside the retained objects in ", image_id)
  if (anyDuplicated(object))
    stop("Multiple annotations point to one object in ", image_id)
  object
}
