# Classification for calibrated masks. All classifiers work on single contours.
# No area, image ID, genotype, objective or field enters the robust shape model.
contour_features <- c("axis_ratio", "radius_ratio", "radius_cv", "sf1",
                      "solidity", "notch_depth", "triangle_fill", "box_fill",
                      "radial_cv", paste0("harmonic_", 3:6))

# Expert-free, provisional screen. Test nearby decision boundaries as well as
# the central rule. Three-way agreement measures sensitivity, not probability.
screen_shapes <- function(g) {
  angular <- sqrt(g$harmonic_4^2 + g$harmonic_5^2 + g$harmonic_6^2)
  decide <- function(d) {
    triangular <- g$harmonic_3 >= 0.070 + d * 0.008 &
      g$harmonic_3 >= 1.25 * angular & g$triangle_fill >= 0.67 + d * 0.01
    faceted <- (angular >= 0.045 + d * 0.005 & angular >= 0.8 * g$harmonic_3) |
      g$box_fill >= 0.83 + d * 0.01
    ifelse(triangular, "triangular", ifelse(faceted, "polyhedral",
           ifelse(g$axis_ratio >= 0.86 + d * 0.025, "round", "ellipsoidal")))
  }
  central <- decide(0)
  stable <- central == decide(-1) & central == decide(1)
  data.frame(candidate = central, stable = stable)
}

# Annotated points are in the one-based, working-grid coordinates of granules.csv.
shape_points <- function(g, points, output_dir) {
  g$shape <- NA_character_
  if (is.null(points)) return(g)
  for (id in unique(points$image_id)) {
    lab <- round(t(png::readPNG(file.path(output_dir, "masks", paste0(id, ".png")))) * 65535)
    p <- points[points$image_id == id, ]
    objects <- match_points(EBImage::Image(lab), p, id)
    if ("object_id" %in% names(p) && !all(as.character(objects) == as.character(p$object_id)))
      stop("Annotation and mask IDs disagree in ", id, ". Check the processing run.")
    rows <- which(g$image_id == id)
    target <- rows[match(objects, g$object_id[rows])]
    if (anyNA(target)) stop("Missing labelled object in ", id)
    g$shape[target] <- p$shape
  }
  g
}

assign_shapes <- function(g, points = NULL, output_dir = NULL, model = NULL,
                          min_vote = 0.60, min_margin = 0.20, seed = 2023L, ntree = 500L) {
  stopifnot(all(is.finite(c(min_vote, min_margin))), min_vote >= 0, min_vote <= 1,
            min_margin >= 0, min_margin <= 1)
  g$radius_cv <- g$radius_sd_um / g$radius_mean_um
  if (any(!is.finite(as.matrix(g[contour_features]))))
    stop("Non-finite contour descriptors. Review the masks.")
  g$shape_status <- "pending"
  g$shape_status[g$sf1 > 1.12] <- "irregular_contour"
  g$shape_status[g$cluster_alert != "none"] <- "cluster_review"
  if ("objective" %in% names(g)) g$shape_status[g$objective == "x40"] <- "visual_only"
  eligible <- g$shape_status == "pending"
  g$shape_candidate <- g$shape_call <- NA_character_
  confusion <- NULL
  # Test-only annotations score the geometric rule without fitting a forest.
  if (!is.null(points)) {
    g <- shape_points(g, points, output_dir)
    if (any(!eligible & !is.na(g$shape)))
      stop("A label targets a flagged contour or a visual-only image. Review the annotation.")
  }
  if (is.null(model) && (is.null(points) || !any(g$split == "train"))) {
    g$shape_method <- "geometry"
    rule <- screen_shapes(g)
    g$shape_candidate[eligible] <- rule$candidate[eligible]
    g$shape_status[eligible] <- ifelse(rule$stable[eligible], "provisional", "ambiguous")
  } else {
    if (is.null(points)) g$shape <- NA_character_
    g$shape_method <- "forest"
    if (any(eligible)) {
      z <- classify_granules(g[eligible, ], model, seed, ntree, features = contour_features,
                             balanced = TRUE)
      model <- z$model
      confusion <- z$confusion
      g$shape_candidate[eligible] <- z$granules$predicted
      for (key in grep("^vote_", names(z$granules), value = TRUE)) {
        g[[key]] <- NA_real_
        g[[key]][eligible] <- z$granules[[key]]
      }
      clear <- z$granules$vote_fraction >= min_vote & z$granules$vote_margin >= min_margin
      g$shape_status[eligible] <- ifelse(clear, "predicted", "ambiguous")
    } else if (is.null(model)) stop("No eligible objects for training.")
  }
  assigned <- g$shape_status %in% c("predicted", "provisional")
  g$shape_call[assigned] <- g$shape_candidate[assigned]
  list(granules = g, model = model, confusion = confusion)
}

shape_counts <- function(g) {
  keys <- intersect(c("image_id", "genotype", "tuber", "site", "temperature_C",
                      "objective", "field", "shape_method"), names(g))
  # The denominator of coverage includes all contours, even flagged objects.
  g <- g[g$shape_status != "visual_only", ]
  if (!nrow(g)) {
    result <- g[keys]
    for (key in c("n_granules", "n_clusters_or_irregular", "n_ambiguous", "n_assigned",
                  "coverage_pct", names(shape_colors))) result[[key]] <- numeric()
    return(result)
  }
  do.call(rbind, lapply(split(g, g$image_id), function(d) {
    row <- d[1, keys, drop = FALSE]
    row$n_granules <- nrow(d)
    row$n_clusters_or_irregular <- sum(d$shape_status %in% c("cluster_review", "irregular_contour"))
    row$n_ambiguous <- sum(d$shape_status == "ambiguous")
    row$n_assigned <- sum(!is.na(d$shape_call))
    row$coverage_pct <- 100 * row$n_assigned / nrow(d)
    for (s in names(shape_colors)) row[[s]] <- sum(d$shape_call == s, na.rm = TRUE)
    row
  }))
}
