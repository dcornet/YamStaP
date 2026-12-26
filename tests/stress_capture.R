# Worker for stress_capture.py. Each invocation sees one original and the
# lossless PNG variants of that field in a private temporary directory.
args <- commandArgs(trailingOnly = TRUE)
if (args[1] == "--decode") {
  # OpenCV and jpeg::readJPEG can differ at chroma edges. Give both methods
  # the very same 8-bit RGB values produced by the original R decoder.
  for (file in args[-c(1, 2)]) {
    out <- file.path(args[2], tools::file_path_sans_ext(basename(file)))
    dir.create(out, showWarnings = FALSE)
    png::writePNG(jpeg::readJPEG(file), file.path(out, "control.png"))
  }
  quit(status = 0)
}
stopifnot(length(args) == 3L)
original <- args[1]
objective <- args[2]
folder <- args[3]
source("R/01_SegmentGranules.R")

# Refuse a comparison if Python and the historical JPEG decoder disagree.
same_pixels <- function() {
  a <- jpeg::readJPEG(original)
  b <- png::readPNG(file.path(folder, "control.png"))
  identical(dim(a), dim(b)) && max(abs(a - b)) < 1e-10
}
if (!same_pixels()) stop("The JPEG and Python control have different pixel values.")

# Reuse the production profile in this worker, replacing only its JPEG reader
# for the temporary variants. Check the entire path against the original.
read_png_instead <- function(expr) {
  if (identical(expr, quote(jpeg::readJPEG(file)))) return(quote(png::readPNG(file)))
  if (is.call(expr)) return(as.call(lapply(expr, read_png_instead)))
  expr
}
control <- tryCatch(segment_agroecodiv(original, objective)$labels, error = identity)
body(agroecodiv_candidates) <- read_png_instead(body(agroecodiv_candidates))
if (!inherits(control, "error")) {
  check <- segment_agroecodiv(file.path(folder, "control.png"), objective)$labels
  stopifnot(identical(EBImage::imageData(control), EBImage::imageData(check)))
}
for (file in list.files(folder, pattern = "[.]png$", full.names = TRUE)) {
  stem <- tools::file_path_sans_ext(file)
  tryCatch({
    if (basename(stem) == "control") {
      if (inherits(control, "error")) stop(control)
      lab <- control
    } else {
      lab <- segment_agroecodiv(file, objective)$labels
    }
    stopifnot(identical(dim(lab), c(640L, 480L)), max(lab) <= 65535)
    # EBImage stores x first. NumPy's row-major reshape restores [y, x].
    writeBin(as.integer(lab), paste0(stem, ".bin"), size = 2L, endian = "little")
  }, error = function(e) {
    # Keep errors reproducible and omit machine-specific temporary paths.
    message <- gsub(file, basename(file), conditionMessage(e), fixed = TRUE)
    message <- gsub(original, basename(original), message, fixed = TRUE)
    writeLines(message, paste0(stem, ".error"))
  })
}
