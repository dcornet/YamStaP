# ------------------------------------------------------------------------------
# Generate the YamStaP teaching example
# Usage   From the project root, source("R/00_GenerateExample.R"), then
#         generate_example() to regenerate the example, or pass a new directory.
# Input   No photographs or study measurements. Requires the png package.
# Output  images.csv, labels.csv and 32 grayscale PNG files under images/.
#         Coordinates are one-based, with x along columns and y along rows.
# ------------------------------------------------------------------------------
generate_example <- function(directory = "data/example") {
  if (!requireNamespace("png", quietly = TRUE)) stop("Please install the png package.")
  dir.create(file.path(directory, "images"), recursive = TRUE, showWarnings = FALSE)
  set.seed(2023)

  # The two fictional genotypes differ in size. Each has three training tubers
  # and a fourth held out for testing. All four fields of a tuber stay together.
  diameter_um <- c(A = 25, B = 33)
  shapes <- c("ellipsoidal", "polyhedral", "round", "triangular")
  fields <- expand.grid(field = 1:4, tuber = 1:4, genotype = names(diameter_um),
                        stringsAsFactors = FALSE)
  tuber <- sprintf("%s%02d", fields$genotype, fields$tuber)
  id <- sprintf("%s_F%02d", tuber, fields$field)
  images <- data.frame(
    image_id = id, file = paste0("images/", id, ".png"),
    genotype = fields$genotype, tuber = tuber, um_per_px = 0.44,
    split = ifelse(fields$tuber == 4, "test", "train"),
    stringsAsFactors = FALSE
  )

  # Rotate and stretch the local coordinates while preserving area. The radial
  # harmonics give the polygons rounded corners and slightly irregular edges.
  draw_granule <- function(img, x, y, radius, shape) {
    cols <- seq.int(max(1, x - 56), min(ncol(img), x + 56))
    rows <- seq.int(max(1, y - 56), min(nrow(img), y + 56))
    patch <- img[rows, cols]
    dx <- matrix(cols - x, nrow(patch), ncol(patch), byrow = TRUE)
    dy <- matrix(rows - y, nrow(patch), ncol(patch))
    rotation <- runif(1, 0, 2 * pi)
    aspect <- switch(shape, ellipsoidal = runif(1, 1.48, 1.69),
                     polyhedral = runif(1, 1.07, 1.18), round = runif(1, 1, 1.04),
                     triangular = runif(1, 1, 1.10))
    u <- (cos(rotation) * dx + sin(rotation) * dy) / (radius * sqrt(aspect))
    v <- (cos(rotation) * dy - sin(rotation) * dx) * sqrt(aspect) / radius
    theta <- atan2(v, u)
    edge <- 1 + 0.009 * cos(4 * theta + runif(1, 0, 2 * pi))
    if (shape %in% c("triangular", "polyhedral")) {
      n <- if (shape == "triangular") 3 else sample(5:6, 1)
      edge <- edge + (1.63 * cos(n * theta) + 0.26 * cos(2 * n * theta)) / n^2
    }
    distance <- sqrt(u^2 + v^2) / edge

    # A dark rim, faint rings and an off-centre hilum mimic transmitted light.
    local_r <- sqrt((u - runif(1, 0.1, 0.23))^2 + v^2)
    intensity <- runif(1, 0.29, 0.35) + 0.05 * u - 0.025 * v +
      0.018 * cos(7 * pi * local_r) - 0.14 * exp(-80 * local_r^2) -
      0.17 * exp(-((distance - 0.95) / 0.07)^2)
    alpha <- pmin(1, pmax(0, 0.5 + radius * (1 - distance)))
    img[rows, cols] <- alpha * intensity + (1 - alpha) * patch
    img
  }

  # Each tuber supplies 16 examples of each shape across four fields.
  # The 128 px spacing leaves a gap even for the widest rotated ellipses.
  centres <- expand.grid(x = 65 + 128 * (0:3), y = 65 + 128 * (0:3))
  background <- outer(seq(-1, 1, length.out = 512), seq(-1, 1, length.out = 512),
                      function(y, x) 0.92 - 0.03 * (x^2 + y^2) + 0.012 * x)
  annotations <- vector("list", nrow(images))
  for (i in seq_len(nrow(images))) {
    if (fields$field[i] == 1) classes <- matrix(sample(rep(shapes, 16)), ncol = 4)
    points <- data.frame(
      image_id = id[i],
      x_px = centres$x + sample(-7:7, 16, replace = TRUE),
      y_px = centres$y + sample(-7:7, 16, replace = TRUE),
      shape = classes[, fields$field[i]], stringsAsFactors = FALSE
    )
    annotations[[i]] <- points
    img <- background
    base_radius <- diameter_um[images$genotype[i]] / (2 * images$um_per_px[i])
    for (j in seq_len(nrow(points))) {
      img <- draw_granule(img, points$x_px[j], points$y_px[j],
                          base_radius * runif(1, 0.92, 1.075), points$shape[j])
    }
    # This unlabelled half granule is deliberately cut by the left image edge.
    img <- draw_granule(img, 1, 257, 20, "round")
    img[] <- pmax(0, pmin(1, img + rnorm(length(img), sd = 0.009)))
    png::writePNG(img, file.path(directory, images$file[i]))
  }

  labels <- do.call(rbind, annotations)
  write.csv(images, file.path(directory, "images.csv"), row.names = FALSE)
  write.csv(labels, file.path(directory, "labels.csv"), row.names = FALSE)
  invisible(list(images = images, labels = labels))
}
