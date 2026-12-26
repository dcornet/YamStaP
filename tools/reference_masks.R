# Export the two reference label maps for the registered-field benchmark.
# Usage: Rscript tools/reference_masks.R [manifest] [destination] [existing_cache]
# A cache holds candidates.rds and masks/ from scan_objectives for the same images.
source("R/06_CompareObjectives.R")
args <- commandArgs(trailingOnly = TRUE)
manifest <- if (length(args)) args[1] else "data/example/images.csv"
output <- if (length(args) >= 2L) args[2] else "out/local/validation"
images <- read_manifest(manifest, "agroecodiv")
if (length(args) >= 3L) {
  mask_dir <- file.path(args[3], "masks")
  candidates <- readRDS(file.path(args[3], "candidates.rds"))
} else {
  mask_dir <- tempfile("validation_masks")
  candidates <- scan_objectives(images, mask_dir = mask_dir)
}
dir.create(output, showWarnings = FALSE, recursive = TRUE)
stopifnot(all(images$image_id %in% candidates$image_id))
scratch <- tempfile("raw_masks")
by_field <- split(candidates, paste(candidates$image_id, candidates$grid))
for (profile in c("historical", "common")) {
  path <- file.path(scratch, profile)
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  for (id in images$image_id) {
    grid <- if (profile == "historical") "archive" else "common"
    x <- by_field[[paste(id, grid)]]
    stopifnot(nrow(x) > 0L, identical(as.integer(x$candidate), seq_len(nrow(x))))
    keep <- if (grid == "archive") !x$edge_rule & !x$small_rule else
      !x$touches_border & x$area_um2 >= 100
    stored <- if (x$objective[1] == "x40") "archive" else grid
    lab <- readRDS(file.path(mask_dir, paste0(id, "_", stored, ".rds")))
    stopifnot(max(lab) == nrow(x), sum(keep) < 65536, !grepl("[/\\\\]", id))
    map <- c(0L, ifelse(keep, cumsum(keep), 0L))
    # Python reads row-major arrays. EBImage's first dimension is x.
    result <- as.integer(map[lab + 1L])
    writeBin(result, file.path(path, paste0(id, ".bin")), size = 2L, endian = "little")
  }
}
status <- system2(Sys.getenv("YAMSTAP_PYTHON", "python"),
                  c("tools/encode_masks.py", shQuote(scratch), shQuote(output)))
if (status != 0L) stop("Reference mask encoding failed.")
