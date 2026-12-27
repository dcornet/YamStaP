# Run Rscript docs/illustrate_phenotyping.R after generating the robust example.
# The same pixels appear at each step. Labels and traits are read from the run.
illustrate_phenotyping <- function(path = "docs/Phenotyping.png") {
  data_dir <- "data/example"
  results <- "out/example/robust"
  id <- "Godet_Florido_T60_x10_p3"
  manifest <- read.csv(file.path(data_dir, "images.csv"), stringsAsFactors = FALSE)
  meta <- manifest[manifest$image_id == id, ]
  stopifnot(nrow(meta) == 1, meta$objective == "x10", meta$site == "Godet")
  scale <- meta$um_per_px
  photo <- jpeg::readJPEG(file.path(data_dir, meta$file))
  labels <- png::readPNG(file.path(results, "masks", paste0(id, ".png")), info = TRUE)
  stopifnot(attr(labels, "info")$bit.depth == 16, all(dim(labels) == dim(photo)[1:2]))
  labels <- round(labels * 65535)
  table <- read.csv(file.path(results, "granules.csv"), stringsAsFactors = FALSE)
  objects <- table[table$image_id == id, ]

  # Anchor the selection on the photograph, independently of label numbering.
  cols <- 385:887
  rows <- 1292:1814
  detail_x <- 548:672
  detail_y <- 1583:1707
  crop <- labels[rows, cols]
  visible <- setdiff(unique(c(crop)), 0)
  target <- labels[1645, 610]
  object <- objects[objects$object_id == target, ]
  stopifnot(nrow(object) == 1, object$working_um_per_px == scale,
            object$cluster_alert == "none", target %in% visible,
            all(visible %in% objects$object_id),
            all(crop[c(1, nrow(crop)), ] == 0), all(crop[, c(1, ncol(crop))] == 0))
  mask <- labels[detail_y, detail_x] == target

  # Recover the orientation from the same central moments as EBImage. Verify the
  # object, the pixel area and both full axis lengths against granules.csv.
  rc <- which(mask, arr.ind = TRUE)
  xy <- cbind(detail_x[rc[, 2]], detail_y[rc[, 1]])
  centre <- colMeans(xy)
  moments <- eigen(crossprod(sweep(xy, 2, centre)) / nrow(xy), symmetric = TRUE)
  axes <- c(object$major_um, object$minor_um)
  stopifnot(max(abs(centre - c(object$x_px, object$y_px))) < 1e-6,
            abs(nrow(xy) * scale^2 - object$area_um2) < 1e-6,
            max(abs(4 * sqrt(moments$values) * scale - axes)) < 1e-6,
            abs(axes[2] / axes[1] - object$axis_ratio) < 1e-6)

  ink <- "#132D44"
  teal <- "#007870"
  mint <- "#86FFE1"
  grey <- "#38556A"
  png(path, width = 2400, height = 840, res = 144, pointsize = 16, bg = "white",
      type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
  on.exit(dev.off())
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "sans", col = ink)
  plot.new()
  plot.window(c(0, 1200), c(0, 420))
  left <- c(10, 359, 708)
  top <- 366
  w <- 300
  h <- w * length(rows) / length(cols)
  bottom <- top - h
  k <- w / length(cols)
  detail_k <- h / length(detail_y)
  detail_w <- detail_k * length(detail_x)
  unit <- "\u00b5m"
  headings <- c("10\u00d7 micrograph", "Segmentation", "Granule measurements")
  for (i in seq_along(left)) {
    x <- left[i]
    text(x, 393, sprintf("%02d", i), adj = 0, col = teal, cex = 1.53, font = 2)
    text(x + 40, 393, headings[i], adj = 0, cex = 1.53, font = 2)
    if (i < 3) {
      rasterImage(as.raster(photo[rows, cols, ]), x, bottom, x + w, top)
      arrows(x + w + 10, top - h / 2, left[i + 1] - 10, top - h / 2,
             col = teal, lwd = 3.2, length = 0.1, angle = 33)
    } else {
      rasterImage(as.raster(photo[detail_y, detail_x, ]), x, bottom, x + detail_w, top)
    }
    bar <- if (i < 3) 50 else 10
    end <- x + bar * if (i < 3) k / scale else detail_k / scale
    segments(x, 26, end, 26, lwd = 4, col = ink, lend = "butt")
    text(end + 10, 26, paste(bar, unit), adj = 0, font = 2, cex = 1.06)
  }
  text(left[1] + w, 26, paste(meta$genotype, " /  field", sub("^p", "", meta$field)),
       adj = 1, cex = 1.06, col = grey)
  text(left[2] + w, 26, paste(length(visible), "regions in crop"),
       adj = 1, cex = 1.06, col = grey)
  text(1186, 393, paste0("Object #", target), adj = 1, cex = 1.09, col = grey)
  text(left[3] + detail_w, 26, "Equivalent ellipse", adj = 1, cex = 1.06, col = grey)

  # Trace each boundary once, including cuts between adjacent labelled regions.
  v <- which(crop[, -1] != crop[, -ncol(crop)], arr.ind = TRUE)
  u <- which(crop[-1, ] != crop[-nrow(crop), ], arr.ind = TRUE)
  x0 <- left[2] + k * c(v[, 2], u[, 2] - 1)
  x1 <- left[2] + k * c(v[, 2], u[, 2])
  y0 <- top - k * c(v[, 1] - 1, u[, 1])
  y1 <- top - k * c(v[, 1], u[, 1])
  for (j in 1:2) {
    segments(x0, y0, x1, y1, col = c(ink, mint)[j], lwd = c(3.2, 1.8)[j], lend = "round")
    # This frame spans the displayed pixels in panel three, edge to edge.
    xl <- left[2] + (min(detail_x) - min(cols)) * k
    yt <- top - (min(detail_y) - min(rows)) * k
    rect(xl, yt - k * length(detail_y), xl + k * length(detail_x), yt,
         border = c("white", teal)[j], lwd = c(5.3, 2.8)[j])
  }

  # Coordinates in the CSV refer to pixel centres. Image y increases downwards.
  cx <- left[3] + (centre[1] - min(detail_x) + 0.5) * detail_k
  cy <- top - (centre[2] - min(detail_y) + 0.5) * detail_k
  dx <- moments$vectors[1, ] * axes / (2 * scale) * detail_k
  dy <- -moments$vectors[2, ] * axes / (2 * scale) * detail_k
  angle <- seq(0, 2 * pi, length.out = 257)
  arc <- rbind(cos(angle), sin(angle))
  for (j in 1:2) {
    lines(cx + dx %*% arc, cy + dy %*% arc, col = c(ink, "white")[j],
          lwd = c(2.8, 1.4)[j], lty = c("32", "64")[j], lend = "butt")
  }
  segments(cx - dx, cy - dy, cx + dx, cy + dy, col = ink, lwd = 4.7)
  segments(cx - dx, cy - dy, cx + dx, cy + dy, col = c(mint, "white"), lwd = 2.6)
  points(c(cx - dx, cx + dx), c(cy - dy, cy + dy), pch = 21,
         bg = c(mint, "white"), col = ink, cex = 0.93, lwd = 1.9)

  metrics <- c("Projected area", "Major axis", "Minor axis", "Axis ratio")
  values <- c(sprintf("%.0f %s\u00b2", object$area_um2, unit),
              sprintf("%.1f %s", axes, unit), sprintf("%.2f", object$axis_ratio))
  tx <- left[3] + detail_w + 24
  for (i in seq_along(metrics)) {
    y <- top - 17 - (i - 1) * 81
    text(tx, y, metrics[i], adj = 0, cex = 1.14, col = grey)
    text(tx, y - 32, values[i], adj = 0, font = 2, cex = 1.62, col = teal)
  }
  message(id, " / object ", target, " / ", paste(values, collapse = " / "))
}

illustrate_phenotyping()
