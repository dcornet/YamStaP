# Run from the repository root with Rscript docs/illustrate_clusters.R.
# Three equal-sized 10x crops. The top row is the original JPEG, the lower
# row repeats those exact pixels with the measured boundaries overlaid.

illustrate_clusters <- function(path = "docs/Clusters.png") {
  data_dir <- "data/example"
  results <- "out/example/robust"
  id <- "Godet_Belep_T60_x10_p3"
  manifest <- read.csv(file.path(data_dir, "images.csv"), stringsAsFactors = FALSE)
  meta <- manifest[manifest$image_id == id, ]
  tab <- read.csv(file.path(results, "contours.csv"), stringsAsFactors = FALSE)
  tab <- tab[tab$image_id == id, ]
  stopifnot(nrow(meta) == 1, meta$um_per_px == 0.44, !anyDuplicated(tab$object_id))
  im <- jpeg::readJPEG(file.path(data_dir, meta$file))
  z <- png::readPNG(file.path(results, "masks", paste0(id, ".png")), info = TRUE)
  stopifnot(attr(z, "info")$bit.depth == 16, all(dim(z) == dim(im)[1:2]))
  z <- round(z * 65535)
  counts <- tabulate(z)

  # The windows are anchored on the photograph, independently of label order.
  views <- data.frame(
    x = c(956, 163, 2125), y = c(693, 1492, 1665),
    title = c("Single region", "Split cluster", "Possible merge"),
    alert = c("none", "split", "possible_merge")
  )
  ink <- "#132D44"
  teal <- "#007870"
  grey <- "#38556A"
  mint <- "#86FFE1"
  review <- "#AF3359"
  png(path, width = 2160, height = 1280, res = 144, pointsize = 16, bg = "white",
      type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
  on.exit(dev.off())
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "sans", col = ink)
  plot.new()
  plot.window(c(0, 1080), c(0, 640))
  text(12, 615, "Reading the cluster alerts", adj = 0, font = 2, cex = 1.53)
  text(1068, 615, "Belep    /    Godet    /    10\u00d7 objective    /    field 3",
       adj = 1, col = grey, cex = 1.09)
  segments(12, 592, 1068, 592, col = "#C4D3D7", lwd = 1.2)
  w <- 304
  h <- w * 3 / 4
  y0 <- c(328, 92)
  text(66, y0 + h / 2, c("Original", "Contours"), font = 2, col = grey, cex = 1.16)
  for (i in seq_len(nrow(views))) {
    view <- views[i, ]
    left <- 132 + (i - 1) * (w + 12)
    rows <- view$y + (-89:90)
    cols <- view$x + (-119:120)
    pix <- as.raster(im[rows, cols, ])
    lab <- z[rows, cols]
    here <- tabulate(lab, nbins = length(counts))
    ids <- which(here > 0 & here == counts)
    objects <- tab[match(ids, tab$object_id), ]
    # A changed profile must not silently leave a misleading caption.
    stopifnot(length(ids) > 0, !anyNA(objects$object_id),
              length(unique(objects$component_id)) == 1,
              all(objects$parts == length(ids)), all(objects$cluster_alert == view$alert))
    inspect <- any(grepl("possible_merge", objects$cluster_alert, fixed = TRUE))
    title_col <- if (inspect) review else teal
    text(left + w / 2, 574, view$title, font = 2, col = title_col, cex = 1.29)
    for (b in y0) rasterImage(pix, left, b, left + w, b + h)

    # Draw transitions directly on pixel edges, including internal cuts.
    lab[!lab %in% ids] <- 0
    v <- which(lab[, -1] != lab[, -ncol(lab)], arr.ind = TRUE)
    u <- which(lab[-1, ] != lab[-nrow(lab), ], arr.ind = TRUE)
    k <- w / ncol(lab)
    x1 <- left + k * c(v[, 2], u[, 2] - 1)
    x2 <- left + k * c(v[, 2], u[, 2])
    y1 <- y0[2] + h - k * c(v[, 1] - 1, u[, 1])
    y2 <- y0[2] + h - k * c(v[, 1], u[, 1])
    colour <- if (inspect) "#FF9FBF" else mint
    for (j in 1:2) {
      segments(x1, y1, x2, y2, col = c(ink, colour)[j],
               lwd = c(3.2, 1.8)[j], lend = "round")
    }
    text(left + w / 2, 71, paste("Component", objects$component_id[1], "  /  ",
                                  length(ids), if (length(ids) == 1) "region" else "regions"),
         col = grey, cex = 1.10)
    message(view$title, " | component ", objects$component_id[1],
            " | object IDs ", paste(objects$object_id, collapse = ", "))
  }
  segments(12, 48, 1068, 48, col = "#C4D3D7", lwd = 1.2)
  length_px <- w * 25 / (meta$um_per_px * length(cols))
  segments(12, 24, 12 + length_px, 24, lwd = 4, col = ink, lend = "butt")
  text(23 + length_px, 24, "25 \u00b5m", adj = 0, font = 2, cex = 1.09)
  text(1068, 24, "Check the flagged region at 40\u00d7 before assigning a shape.",
       adj = 1, col = ink, cex = 1.13)
}

illustrate_clusters()
