# Preview the first held-out field (or the first field for unlabelled runs).
# EBImage stores x first. Transpose once for graphics::rasterImage.
field_rasters <- function(result) {
  field <- result$field
  g <- result$granules[result$granules$image_id == result$preview_id, ]
  ids <- t(EBImage::imageData(field$labels))
  colors <- if ("predicted" %in% names(g)) {
    unname(shape_colors[g$predicted[order(g$object_id)]])
  } else {
    grDevices::hcl.colors(max(ids), "Dark 3")
  }
  objects <- matrix(c("#FFFFFF", colors)[ids + 1L], nrow(ids), ncol(ids))
  list(gray = as.raster(t(EBImage::imageData(field$gray))),
       mask = as.raster(t(EBImage::imageData(field$mask)), max = 1),
       objects = as.raster(objects))
}

# Use a common coordinate system for captions and pixel-accurate previews.
drawing_area <- function(path, width, height) {
  png(path, width = width * 2, height = height * 2, res = 144, pointsize = 16,
      bg = "white", type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", fg = "#192A38", col = "#192A38",
      ljoin = "mitre")
  plot.new()
  plot.window(c(0, width), c(0, height))
}

plot_field <- function(result, path) {
  pics <- field_rasters(result)
  classified <- "predicted" %in% names(result$granules)
  qc <- result$quality[result$quality$image_id == result$preview_id, ]
  drawing_area(path, 1200, 494)
  on.exit(dev.off())
  for (i in 1:3) {
    x <- 200 + (i - 1) * 400
    title <- c("Luminance", "Otsu mask", if (classified) "Predicted shape" else "Objects")
    text(x, 464, title[i], font = 2, cex = 1.4)
    h <- 180 * dim(pics[[i]]) / max(dim(pics[[i]]))
    rasterImage(pics[[i]], x - h[2], 255 - h[1], x + h[2], 255 + h[1],
                interpolate = FALSE)
    rect(x - h[2], 255 - h[1], x + h[2], 255 + h[1], border = "#BCCBD0")
  }
  if (classified) {
    for (i in seq_along(shape_colors)) {
      x <- c(228, 448, 668, 834)[i]
      points(x, 34, pch = 15, col = shape_colors[i], cex = 1.5)
      text(x + 21, 34, names(shape_colors)[i], adj = 0, cex = 1.22)
    }
  } else {
    text(600, 34, sprintf("%s    /    %d complete objects    /    %d touching the border",
                           result$preview_id, qc$kept, qc$border_removed), cex = 1.15)
  }
}

plot_area <- function(result, path) {
  g <- result$granules
  t <- result$tubers
  t <- t[order(t$genotype, t$tuber), ]
  idx <- seq_len(nrow(t))
  # Map each field to its tuber without assuming that tuber names are unique.
  keys <- unique(g[c("image_id", "genotype", "tuber")])
  map <- merge(keys, data.frame(t[c("genotype", "tuber")], idx), sort = FALSE)
  group <- map$idx[match(g$image_id, map$image_id)]
  samples <- split(g$area_um2, factor(group, levels = idx))
  pal <- rep(c("#26728C", "#7751A4", "#29795F", "#AF5429"), length.out = length(unique(t$genotype)))
  cols <- pal[match(t$genotype, unique(t$genotype))]
  png(path, width = 1860, height = max(840, 240 + 78 * nrow(t)), res = 156,
      pointsize = 13, bg = "white")
  on.exit(dev.off())
  labels <- paste(t$genotype, t$tuber, sep = "   /   ")
  par(mar = c(4, min(19, max(7, max(nchar(labels)) * 0.6)), 4.3, 1.5),
      mgp = c(2.4, 0.65, 0), las = 1, col.axis = "#374959", fg = "#374959")
  plot(range(g$area_um2), c(0.5, nrow(t) + 0.5), type = "n", xlab = "", ylab = "",
       axes = FALSE, yaxs = "i")
  abline(v = axTicks(1), col = "#DFE7EA")
  boxplot(rev(samples), at = idx, add = TRUE, axes = FALSE, horizontal = TRUE,
          boxwex = 0.55, col = adjustcolor(rev(cols), alpha.f = 0.22),
          border = rev(cols), lwd = 1.6, staplewex = 0.45, outpch = 1, outcex = 0.6)
  axis(1, lwd = 0, lwd.ticks = 1)
  axis(2, at = idx, labels = rev(labels), tick = FALSE)
  mtext(expression("Projected area (" * mu * m^2 * ")"), side = 1, line = 2.3)
  mtext("Granule size by tuber", side = 3, line = 2.0, adj = 0,
        font = 2, cex = 1.4, col = "#192A38")
  mtext("Genotype / tuber      |      Boxes show the middle 50% of granules. The line marks the median.",
        side = 3, line = 0.55, adj = 0, cex = 0.9, col = "#536675")
}

plot_results <- function(result, directory) {
  plot_field(result, file.path(directory, "segmentation.png"))
  plot_area(result, file.path(directory, "area_by_tuber.png"))
}
