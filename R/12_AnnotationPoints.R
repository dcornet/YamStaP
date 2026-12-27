# Blank annotation sheet for the 10x fields of a robust run.
# The working mask is read as [y, x], with one-based indices in both axes.
annotation_points <- function(granules, output_dir) {
  required <- c("image_id", "object_id", "objective", "shape_status")
  if (!all(required %in% names(granules)))
    stop("Expected robust granules with ", paste(required, collapse = ", "), ".")
  eligible <- granules$objective %in% "x10" &
    granules$shape_status %in% c("provisional", "predicted", "ambiguous")
  g <- granules[eligible, c("image_id", "object_id"), drop = FALSE]
  ids <- g$object_id
  if (nrow(g) && (anyNA(g) || any(!nzchar(g$image_id)) || anyDuplicated(g) ||
                  !is.numeric(ids) || any(!is.finite(ids) | ids < 1 | ids > 65535 | ids %% 1 != 0)))
    stop("Expected unique image and object IDs from the 16-bit masks.")
  points <- data.frame(image_id = as.character(g$image_id), object_id = as.integer(g$object_id),
                       x_px = integer(nrow(g)), y_px = integer(nrow(g)),
                       shape = character(nrow(g)), stringsAsFactors = FALSE)
  for (id in unique(points$image_id)) {
    mask <- png::readPNG(file.path(output_dir, "masks", paste0(id, ".png")), info = TRUE)
    if (!is.matrix(mask) || !isTRUE(attr(mask, "info")$bit.depth == 16))
      stop("Expected a 16-bit grayscale mask for ", id)
    pixels <- which(mask > 0)
    objects <- split(pixels, as.integer(round(mask[pixels] * 65535)))
    for (i in which(points$image_id == id)) {
      key <- as.character(points$object_id[i])
      index <- objects[[key]]
      if (!length(index)) stop("Missing object ", key, " in mask ", id)
      # A rounded centroid can fall in a notch or on a neighbour. Choose
      # the closest actual pixel of this label, breaking ties in scan order.
      yx <- arrayInd(index, dim(mask))
      d2 <- (yx[, 1] - mean(yx[, 1]))^2 + (yx[, 2] - mean(yx[, 2]))^2
      j <- which.min(d2)
      points$x_px[i] <- yx[j, 2]
      points$y_px[i] <- yx[j, 1]
    }
  }
  points
}
