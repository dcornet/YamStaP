# 02. Measure starch granule size and shape
# Usage: traits <- measure_granules(field$labels, um_per_px = 0.44)
# Input: a labelled EBImage mask and the linear calibration for this field.
# Output: one row per object with a pixel centroid and 13 calibrated descriptors.

measure_granules <- function(labels, um_per_px) {
  if (length(um_per_px) != 1L || !is.finite(um_per_px) || um_per_px <= 0)
    stop("Specify a positive calibration in micrometres per pixel.")
  shape <- EBImage::computeFeatures.shape(labels)
  moments <- EBImage::computeFeatures.moment(labels)
  if (is.null(shape) || is.null(moments)) stop("Empty object mask.")
  area <- shape[, "s.area"] * um_per_px^2
  major <- moments[, "m.majoraxis"] * um_per_px
  ecc <- moments[, "m.eccentricity"]
  axis_ratio <- sqrt(pmax(0, 1 - ecc^2))
  minor <- major * axis_ratio
  ellipse <- pi * major * minor / 4
  if (any(major <= 0 | minor <= 0 | shape[, "s.radius.max"] <= 0))
    stop("Degenerate object. Inspect the mask or increase min_area_px.")
  data.frame(
    object_id = as.integer(rownames(shape)),
    x_px = moments[, "m.cx"], y_px = moments[, "m.cy"],
    area_um2 = area,
    perimeter_um = shape[, "s.perimeter"] * um_per_px,
    radius_min_um = shape[, "s.radius.min"] * um_per_px,
    radius_max_um = shape[, "s.radius.max"] * um_per_px,
    radius_mean_um = shape[, "s.radius.mean"] * um_per_px,
    radius_sd_um = shape[, "s.radius.sd"] * um_per_px,
    major_um = major, minor_um = minor, eccentricity = ecc,
    radius_ratio = shape[, "s.radius.min"] / shape[, "s.radius.max"],
    axis_ratio = axis_ratio,
    sf1 = ellipse / area, sf2_um2 = ellipse - area,
    row.names = NULL
  )
}
