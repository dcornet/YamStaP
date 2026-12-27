# Rebuild the README plate from the bundled micrographs and robust label maps.
# Run from the repository root with Rscript docs/illustrate_objectives.R.
# The acquisition scale differs fourfold. Both masks use a 0.44 um pixel grid.

illustrate_objectives <- function(path = "docs/Objectives.png") {
  ids <- c("Godet_Florido_T60_x10_p3", "Godet_Florido_T60_x40_p1")
  manifest <- read.csv("data/example/images.csv", stringsAsFactors = FALSE)
  meta <- manifest[match(ids, manifest$image_id), ]
  stopifnot(identical(meta$image_id, ids), all(meta$um_per_px == c(0.44, 0.11)))
  labels <- lapply(ids, function(id) {
    file <- file.path("out/example/robust/masks", paste0(id, ".png"))
    if (!file.exists(file)) stop("Generate the robust example masks first: ", file)
    m <- png::readPNG(file, info = TRUE)
    stopifnot(length(dim(m)) == 2, attr(m, "info")$bit.depth == 16)
    round(m * 65535)
  })
  stopifnot(all(dim(labels[[1]]) == c(1920, 2560)), all(dim(labels[[2]]) == c(480, 640)))

  # Locate the inset from a consensus of centroid translations. Only the frame
  # is positioned this way. The photographs and outlines stay on their own grids.
  centres <- function(z) {
    xy <- which(z > 0, arr.ind = TRUE)
    totals <- rowsum(cbind(xy[, 2], xy[, 1], 1), z[xy])
    totals[, 1:2] / totals[, 3]
  }
  wide <- centres(labels[[1]])
  close <- centres(labels[[2]])
  pairs <- expand.grid(wide = seq_len(nrow(wide)), close = seq_len(nrow(close)))
  delta <- wide[pairs$wide, ] - close[pairs$close, ]
  # Allow up to four working pixels for contour displacement between views.
  neighbours <- function(i) {
    which((delta[, 1] - delta[i, 1])^2 + (delta[, 2] - delta[i, 2])^2 <= 4^2)
  }
  votes <- vapply(seq_len(nrow(delta)), function(i) length(neighbours(i)), integer(1))
  good <- neighbours(which.max(votes))
  stopifnot(length(unique(pairs$close[good])) > nrow(close) / 2,
            !anyDuplicated(pairs$wide[good]), !anyDuplicated(pairs$close[good]))
  offset <- apply(delta[good, , drop = FALSE], 2, median)
  stopifnot(all(offset > 0), all(offset + c(640, 480) <= c(2560, 1920)))

  ink <- "#132D44"
  teal <- "#007870"
  mint <- "#86FFE1"
  grey <- "#38556A"
  png(path, width = 2350, height = 1000, res = 144, pointsize = 16, bg = "white",
      type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
  on.exit(dev.off())
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "sans", col = ink)
  plot.new()
  plot.window(c(0, 1175), c(0, 500))
  left <- c(10, 617)
  width <- 548
  bottom <- 40
  top <- bottom + width * 3 / 4
  for (i in 1:2) {
    x <- left[i]
    rgb <- jpeg::readJPEG(file.path("data/example", meta$file[i]), native = TRUE)
    stopifnot(all(dim(rgb) == c(1920, 2560)))
    rasterImage(rgb, x, bottom, x + width, top)
    text(x, 476, paste0(c(10, 40)[i], "\u00d7"), adj = 0, font = 2, cex = 1.84, col = teal)
    points(x + 75, 476, pch = 16, cex = 0.61, col = teal)
    text(x + 93, 476, c("Compare varieties", "Inspect contours")[i],
         adj = 0, font = 2, cex = 1.53)
    text(x + width, 476, paste("Florido  /  field", c(3, 1)[i]), adj = 1, col = grey)
    # Both scale bars have the same displayed length.
    um <- c(200, 50)[i]
    bar <- width * um / (ncol(rgb) * meta$um_per_px[i])
    segments(x, 19, x + bar, 19, lwd = 4, col = ink, lend = "butt")
    text(x + bar + 11, 19, paste(um, "\u00b5m"), adj = 0, font = 2, cex = 1.04)
  }

  # A white outer keyline keeps the inset visible over dark granules.
  frame <- function(x, y, w, h) {
    for (l in 1:2) rect(x, y, x + w, y + h, border = c("white", teal)[l],
                        lwd = c(5.3, 2.8)[l], ljoin = "mitre")
  }
  k <- width / ncol(labels[[1]])
  frame(left[1] + offset[1] * k, top - (offset[2] + nrow(labels[[2]])) * k,
        ncol(labels[[2]]) * k, nrow(labels[[2]]) * k)
  frame(343, 12, 19, 14)
  text(373, 19, "Area shown at 40\u00d7", adj = 0, col = grey, cex = 1.08)
  arrows(570, (bottom + top) / 2, 605, (bottom + top) / 2,
         col = teal, lwd = 3.3, length = 0.105, angle = 33)

  # Trace each pixel interface once, including boundaries between neighbours.
  z <- labels[[2]]
  v <- which(z[, -1] != z[, -ncol(z)], arr.ind = TRUE)
  h <- which(z[-1, ] != z[-nrow(z), ], arr.ind = TRUE)
  k <- width / ncol(z)
  x0 <- left[2] + k * c(v[, 2], h[, 2] - 1)
  y0 <- top - k * c(v[, 1] - 1, h[, 1])
  x1 <- left[2] + k * c(v[, 2], h[, 2])
  y1 <- top - k * c(v[, 1], h[, 1])
  for (l in 1:2) {
    segments(x0, y0, x1, y1, col = c(ink, mint)[l], lwd = c(2.9, 1.6)[l], lend = "round")
  }
  points(970, 19, pch = 21, bg = mint, col = ink, lwd = 2, cex = 1.06)
  text(988, 19, paste(nrow(close), "retained regions"), adj = 0, col = grey, cex = 1.08)
  message(length(good), " matched centroids. Inset offset on 10x image in pixels: ",
          paste(round(offset, 1), collapse = ", "))
}

illustrate_objectives()
