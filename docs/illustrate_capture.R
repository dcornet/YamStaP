# Run from the repository root with Rscript docs/illustrate_capture.R.
# Reads the 12 Godet stress-test results and reconstructs ONE of the test
# cases from its original JPEG. All intermediate rasters are temporary.
# Requires jpeg, png, EBImage and the Python environment used by run_robust().
local({
  ink <- "#132D44"
  muted <- "#445F73"
  grid <- "#CFDBE1"
  historical <- "#B54B28"
  robust <- "#007870"
  id <- "Godet_Florido_T60_x40_p2"
  folder <- "out/example/robust/stress"
  manifest <- read.csv("data/example/images.csv")
  stopifnot(nrow(manifest) == 12, all(manifest$site == "Godet"), id %in% manifest$image_id)
  load_fields <- function(method) {
    d <- read.csv(file.path(folder, paste0(method, "_fields.csv")))
    stopifnot(all(d$method == method), setequal(d$image_id, manifest$image_id),
              nrow(d) == 132, all(table(d$image_id, d$case) == 1))
    d[d$case != "control", ]
  }
  hist <- load_fields("historical")
  new <- load_fields("robust")

  # Read the same 8-bit RGB values as the benchmark. The Python helper uses
  # its actual perturbation function and the production diagnostics. The R
  # worker generates the historical masks using the same lossless PNGs.
  example <- function() {
    work <- tempfile("lighting-")
    dir.create(work)
    on.exit(unlink(work, recursive = TRUE))
    source_image <- file.path("data/example", manifest$file[manifest$image_id == id])
    png::writePNG(jpeg::readJPEG(source_image), file.path(work, "control.png"))
    py <- file.path(work, "diagnostics.py")
    writeLines(r"---(
from pathlib import Path
import runpy
import sys
import cv2 as cv
import numpy as np

work, key = Path(sys.argv[1]), sys.argv[2]
stress = runpy.run_path("tests/stress_capture.py")
from robust_segmentation import segment

def write(name, a):
    ok, raw = cv.imencode(".png", a)
    if not ok:
        raise IOError(name)
    raw.tofile(work / (name + ".png"))

base = cv.imdecode(np.fromfile(work / "control.png", np.uint8), cv.IMREAD_COLOR)
test = next(a for case, a in stress["variants"](base, key) if case == "gradient")
write("gradient", test)
diag = {}
labels0, _ = segment(base, 0.11)
labels1, _ = segment(test, 0.11, diagnostics=diag)
write("new0", labels0)
write("new1", labels1)
write("bg", np.clip(np.rint(diag["background"]), 0, 255).astype(np.uint8))
write("signal", diag["signal"])
)---", py)
    # Separate the worker's two input fields from the diagnostic outputs.
    status <- system2(Sys.getenv("YAMSTAP_PYTHON", "python"),
                      c("-B", shQuote(py), shQuote(work), id))
    if (status != 0L) stop("Lighting diagnostics failed. Check the Python environment.")
    inputs <- file.path(work, "inputs")
    dir.create(inputs)
    stopifnot(all(file.copy(file.path(work, c("control.png", "gradient.png")), inputs)))
    rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
    status <- system2(rscript, c("--vanilla", "tests/stress_capture.R",
                                 shQuote(source_image), "x40", shQuote(inputs)))
    if (status != 0L) stop("Historical mask computation failed.")
    read_lab <- function(name) {
      f <- file.path(inputs, paste0(name, ".bin"))
      matrix(readBin(f, "integer", n = 640 * 480, size = 2L, signed = FALSE,
                     endian = "little"), 480, 640, byrow = TRUE)
    }
    read_pic <- function(name) png::readPNG(file.path(work, paste0(name, ".png")))
    list(photo = read_pic("control"), gradient = read_pic("gradient"),
         light = read_pic("bg"), signal = read_pic("signal"),
         old = list(read_lab("control"), read_lab("gradient")),
         new = list(round(read_pic("new0") * 65535), round(read_pic("new1") * 65535)))
  }

  canvas <- function(name, w, h) {
    png(file.path("docs", name), width = 2*w, height = 2*h, res = 144, pointsize = 15,
        bg = "white", type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
    par(mar = rep(0, 4), xaxs = "i", yaxs = "i", col = ink, family = "sans", lend = "round")
    plot.new()
    plot.window(c(0, w), c(0, h))
  }
  label <- function(x, y, value, size = 1, col = ink, bold = FALSE, adj = 0) {
    text(x, y, value, adj = c(adj, 0.5), cex = size, col = col, font = if (bold) 2 else 1)
  }

  light_plot <- function(d) {
    canvas("Lighting.png", 1104, 802)
    on.exit(dev.off())
    label(16, 770, "Correcting uneven illumination", 1.85, bold = TRUE)
    label(1088, 768, "Florido    /    Godet    /    40\u00d7 objective    /    Field 2", 1.10, muted, adj = 1)
    segments(16, 740, 1088, 740, col = grid, lwd = 2)
    width <- 344
    left <- c(16, 380, 744)
    top <- c(688, 346)
    panel <- function(i, title, caption, raster, color = ink) {
      x <- left[1 + (i-1) %% 3]
      y <- top[1 + (i-1) %/% 3]
      label(x, y+23, LETTERS[i], 1.31, color, TRUE)
      label(x+28, y+23, title, 1.24, color, TRUE)
      rasterImage(raster, x, y-258, x+width, y, interpolate = TRUE)
      rect(x, y-258, x+width, y, border = grid)
      label(x, y-278, caption, 1.09, muted)
    }
    # Preserve the physical aspect ratio for all six views. The small
    # scale marker on A applies to the whole field in every panel.
    panel(1, "Original field", "Unmodified microscope image", as.raster(d$photo))
    x <- left[1]+13
    end <- x + width * 50 / (640 * 0.44)
    segments(x, 444, end, 444, col = "white", lwd = 9, lend = "butt")
    segments(x, 444, end, 444, col = ink, lwd = 5, lend = "butt")
    panel(2, "Added light gradient", "Digital gain from 0.64\u00d7 to 1.36\u00d7", as.raster(d$gradient))
    panel(3, "Estimated illumination", "Local background in the green channel", as.raster(d$light))
    panel(4, "Corrected signal", "Local light attenuation", as.raster(d$signal))
    # Grey outlines are the same method's unmodified segmentation.
    comparison <- function(i, lab, benchmark, title, color) {
      reference <- lab[[1]] > 0
      test <- lab[[2]] > 0
      iou <- sum(reference & test)/sum(reference | test)
      row <- benchmark[benchmark$image_id == id & benchmark$case == "gradient", ]
      stopifnot(nrow(row) == 1L, row$control_n == max(lab[[1]]), row$n == max(lab[[2]]),
                abs(row$foreground_iou - iou) < 1e-8)
      map <- matrix("#F3F6F7", 480, 640)
      map[test] <- color
      caption <- sprintf("%d to %d objects     /     IoU %.3f", row$control_n, row$n, iou)
      panel(i, title, caption, as.raster(map), color)
      left_edge <- left[i-3]
      # Draw each instance separately to retain shared boundaries.
      for (k in seq_len(row$control_n)) {
        instance <- t((lab[[1]] == k) * 1)
        for (line in contourLines(1:640, 1:480, instance, levels = 0.5)) {
          u <- left_edge + (line$x-0.5) * width/640
          v <- top[2] - (line$y-0.5) * width/640
          lines(u, v, col = "white", lwd = 3.2)
          lines(u, v, col = "#465D6B", lwd = 1.55)
        }
      }
    }
    comparison(5, d$old, hist, "Historical mask", historical)
    comparison(6, d$new, new, "Robust mask", robust)
    segments(16, 43, 1088, 43, col = grid, lwd = 2)
    label(16, 20, "Scale bar   50 \u00b5m", 1.04, ink, TRUE)
    label(1088, 20, "Outlines show each original mask. Solid fills show the same method after adding the gradient.",
          1.04, muted, adj = 1)
  }
  stability_plot <- function() {
    canvas("Stability.png", 1104, 797)
    on.exit(dev.off())
    cases <- c("gradient", "vignette", "combined", "bright", "dark", "gamma_dark",
               "gamma_light", "cast", "blur", "noise")
    titles <- c("Light gradient", "Vignetting", "Combined", "Brighter", "Darker",
                "Gamma 1.40", "Gamma 0.72", "Colour cast", "Blur", "Noise")
    stopifnot(setequal(cases, hist$case), setequal(cases, new$case))
    label(16, 765, "Stability across 120 image variants", 1.82, bold = TRUE)
    label(1088, 764, "Godet    /    12 fields    /    10 changes per field", 1.11, muted, adj = 1)
    segments(16, 735, 1088, 735, col = grid, lwd = 2)
    summary <- function(d) {
      drift <- abs(d$area_delta_pct[d$status == "ok"])
      c(sprintf("%.3f", mean(d$foreground_iou)), sprintf("%.3f", mean(d$instance_f1)),
        sprintf("%.2f%%", median(drift)), sprintf("%.2f%%", quantile(drift, 0.9)),
        sprintf("%d / 120", sum(d$status != "ok")))
    }
    columns <- c(268, 440, 652, 850, 1024)
    label(16, 708, "Profile", 1.07, muted, TRUE)
    label(columns, 708, c("Mean IoU", "Mean instance F1", "Area shift, median", "Area shift, P90", "Failures"),
          1.07, muted, TRUE, 0.5)
    tag <- function(y, name, color, pch, values) {
      points(25, y, pch = pch, col = color, cex = 1.25)
      label(45, y, name, 1.2, color, TRUE)
      label(columns, y, values, 1.25, color, TRUE, 0.5)
    }
    tag(675, "Historical", historical, 15, summary(hist))
    tag(642, "Robust", robust, 16, summary(new))
    segments(16, 618, 1088, 618, col = grid, lwd = 2)
    label(16, 588, "Image change", 1.18, bold = TRUE)
    label(200, 588, "Mean mask overlap (IoU)", 1.18, bold = TRUE)
    label(682, 588, "Median absolute area shift (%)", 1.18, bold = TRUE)
    label(200, 561, "Higher is better", 1.04, muted)
    label(682, 561, "Lower is better", 1.04, muted)
    ys <- seq(525, 147, length.out = length(cases))
    label(16, ys, titles, 1.12)
    # Linear IoU and square-root percentage axes both include zero.
    # Print the observed values alongside each pair so near ties are legible.
    plot_pair <- function(left, right, ticks, fmt, extract, position, decimals) {
      x <- function(z) left + (right-left) * position(z)
      segments(x(ticks), 119, x(ticks), 542, col = grid, lwd = 1)
      label(x(ticks), 99, sprintf(fmt, ticks), 0.96, muted, FALSE, 0.5)
      values <- function(d) vapply(cases, function(k) extract(d[d$case == k, ]), numeric(1))
      a <- values(hist)
      b <- values(new)
      segments(x(a), ys+5, x(b), ys-5, col = "#99AEB6", lwd = 2.3)
      points(x(a), ys+5, col = historical, pch = 15, cex = 1.02)
      points(x(b), ys-5, col = robust, pch = 16, cex = 1.09)
      label(right+72, ys, sprintf(decimals, a), 1.01, historical, FALSE, 1)
      label(right+138, ys, sprintf(decimals, b), 1.01, robust, TRUE, 1)
    }
    plot_pair(200, 493, seq(0, 1, 0.2), "%.1f",
              function(d) mean(d$foreground_iou), identity, "%.3f")
    plot_pair(682, 950, c(0, 1, 5, 10, 20, 30, 45), "%d%%",
              function(d) median(abs(d$area_delta_pct[d$status == "ok"])),
              function(x) sqrt(x / 45), "%.2f")
    segments(16, 77, 1088, 77, col = grid, lwd = 2)
    label(16, 52, "Each method is compared with its original mask. Area shift measures the absolute change in median granule area.",
          1.03, muted)
    label(16, 22, "Failed runs score zero for IoU and F1 and are excluded from area shifts. The percentage axis uses square-root spacing.",
          1.03, muted)
  }
  light_plot(example())
  stability_plot()
})
