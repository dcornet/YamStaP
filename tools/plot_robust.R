# Run from the repository root with Rscript tools/plot_robust.R.
# The historical and robust masks must already exist for the example images.
# Raw photographs are unchanged. Only the displayed crop and overlays differ.

plot_robust <- function(output = "out/example/robust/contours.png") {
  data_dir <- "data/example"
  images <- read.csv(file.path(data_dir, "images.csv"), stringsAsFactors = FALSE)
  masks <- c("out/local/validation/historical", "out/example/robust/masks")
  # Zero-based crop edges on a common 0.44 um grid. The last two rows
  # show the same slide area. The offset (340, 1080) is the registration
  # of the 40x field within the 10x image rounded to whole historical pixels.
  crops <- data.frame(
    letter = LETTERS[1:4], field = c(1, 1, 3, 1), objective = c(10, 10, 10, 40),
    x = c(96, 1200, 340, 0), y = c(148, 900, 1080, 0), w = c(320, 320, 640, 640)
  )
  crops$id <- with(crops, paste0("Godet_Florido_T60_x", objective, "_p", field))
  stopifnot(!anyDuplicated(images$image_id), all(crops$id %in% images$image_id))

  read_labels <- function(folder, id) {
    path <- file.path(folder, paste0(id, ".png"))
    if (!file.exists(path)) stop("Generate the label map first: ", path)
    z <- png::readPNG(path, info = TRUE)
    stopifnot(length(dim(z)) == 2, attr(z, "info")$bit.depth == 16)
    round(z * 65535)
  }

  # Draw shared boundaries only once. Exclude every object cut by the
  # display window from both the outlines and the reported count.
  overlay <- function(labels, region, native_step, left, top, width) {
    step <- native_step * 2560 / ncol(labels)
    scale <- 0.44 / step
    bounds <- c(region$x, region$y, region$w, region$w * 3 / 4) * scale
    stopifnot(all(abs(bounds - round(bounds)) < 1e-6))
    b <- round(bounds)
    lab <- labels[b[2] + seq_len(b[4]), b[1] + seq_len(b[3])]
    counts <- tabulate(labels)
    here <- tabulate(lab, nbins = length(counts))
    full <- which(here > 0L & here == counts)
    lab[!lab %in% full] <- 0
    w <- ncol(lab)
    h <- nrow(lab)
    dx <- width / w
    v <- which(lab[, -1] != lab[, -w], arr.ind = TRUE)
    u <- which(lab[-1, ] != lab[-h, ], arr.ind = TRUE)
    # Pixel edges on their own mask grids, with no interpolation of label IDs.
    x <- left + c(v[, 2], u[, 2] - 1) * dx
    y <- top - c(v[, 1] - 1, u[, 1]) * dx
    xend <- left + c(v[, 2], u[, 2]) * dx
    yend <- top - c(v[, 1], u[, 1]) * dx
    segments(x, y, xend, yend, col = "#123444", lwd = 2.6, lend = "round")
    segments(x, y, xend, yend, col = "#70FFFF", lwd = 1.4, lend = "round")
    length(full)
  }

  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  png(output, width = 1872, height = 2016, res = 144, pointsize = 14, bg = "white",
      type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
  on.exit(dev.off())
  ink <- "#172E41"
  muted <- "#445C6C"
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", col = ink, family = "sans")
  plot.new()
  plot.window(c(0, 1040), c(0, 1120))
  text(14, 1092, "Florido starch granules", adj = 0, font = 2, cex = 1.55)
  text(1024, 1092, "Godet    /    60 \u00b0C", adj = 1, col = muted, cex = 1.15)
  segments(14, 1068, 1026, 1068, col = "#B8C9D0")
  width <- 288
  left <- c(142, 440, 738)
  text(left + width / 2, 1045, c("Micrograph", "Historical profile", "Robust profile"),
       font = 2, cex = 1.13)
  for (id in unique(crops$id)) {
    im <- images[images$image_id == id, ]
    raw <- jpeg::readJPEG(file.path(data_dir, im$file))
    stopifnot(all(dim(raw) == c(1920, 2560, 3)))
    lab <- lapply(masks, read_labels, id = id)
    stopifnot(all(dim(lab[[1]]) == c(480, 640)),
              all(dim(lab[[2]]) == round(c(1920, 2560) * im$um_per_px / 0.44)))
    for (i in which(crops$id == id)) {
      box <- crops[i, ]
      top <- 1024 - (i - 1) * 248
      bottom <- top - width * 3 / 4
      factor <- round(0.44 / im$um_per_px)
      cols <- box$x * factor + seq_len(box$w * factor)
      rows <- box$y * factor + seq_len(box$w * factor * 3 / 4)
      rgb <- as.raster(raw[rows, cols, ])
      text(14, top - 48, box$letter, adj = 0, cex = 1.65, font = 2, col = "#146782")
      text(14, top - 86, paste0(box$objective, "\u00d7 objective"), adj = 0, font = 2)
      text(14, top - 111, paste("Field", box$field), adj = 0, col = muted)
      text(14, top - 140, if (i < 3) "Detail" else "Matched area", adj = 0, col = muted)
      for (j in 1:3) {
        rasterImage(rgb, left[j], bottom, left[j] + width, top)
        x <- left[j] + width / 2
        y <- bottom - 13
        if (j == 1) {
          um <- if (i < 3) 25 else 50
          bar_width <- width * um / (0.44 * box$w)
          segments(x - bar_width - 2, y, x - 2, y, col = ink, lwd = 3.2, lend = "butt")
          text(x + 9, y, paste(um, "\u00b5m"), adj = 0, col = muted)
        } else {
          n <- overlay(lab[[j-1]], box, im$um_per_px, left[j], top, width)
          text(x, y, paste(n, if (n == 1) "region" else "regions"), font = 2)
        }
      }
    }
  }
  text(14, 17, "Cyan outlines mark retained regions fully inside each view. C and D show the same slide area.",
       adj = 0, col = muted, cex = 0.98)
}

plot_robust()
