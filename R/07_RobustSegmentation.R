# Calibrated segmentation and EBImage measurements. Source from the project root.
source("R/pipeline.R")

# Triage only. An irregular silhouette can be one genuine granule.
review_contours <- function(g) {
  keys <- c("image_id", "object_id", "x_px", "y_px", "area_um2", "sf1", "field_status")
  candidates <- g[g$sf1 > 1.12, keys]
  candidates[order(-candidates$sf1), ]
}

measure_robust_field <- function(i, images, qc, output_dir) {
  img <- images[i, ]
  q <- qc[i, ]
  mask_path <- file.path(output_dir, "masks", paste0(img$image_id, ".png"))
  # The file stores 16-bit integers. EBImage's first dimension is x.
  labels <- round(t(png::readPNG(mask_path)) * 65535)
  stopifnot(all(dim(labels) == c(q$width_px, q$height_px)),
            max(labels) == q$kept, !any(labels[c(1, nrow(labels)), ] != 0),
            !any(labels[, c(1, ncol(labels))] != 0))
  if (!q$kept) return(NULL)
  m <- measure_granules(EBImage::Image(labels), q$working_um_per_px)
  stopifnot(identical(m$object_id, seq_len(q$kept)),
            all(m$area_um2 >= q$min_area_um2 - 1e-8))
  keys <- intersect(c("image_id", "genotype", "tuber", "site", "temperature_C",
                      "objective", "field", "um_per_px", "split"), names(img))
  meta <- img[keys]
  meta$working_um_per_px <- q$working_um_per_px
  meta$field_status <- q$status
  cbind(meta[rep(1L, nrow(m)), ], m)
}

measure_robust <- function(manifest, output_dir, jobs = 1L, profile = "agroecodiv") {
  images <- read_manifest(manifest, profile)
  qc <- read.csv(file.path(output_dir, "quality.csv"), colClasses = c(image_id = "character"),
                 na.strings = character())
  stopifnot(identical(images$image_id, qc$image_id), all(images$um_per_px == qc$um_per_px))
  if (profile == "agroecodiv" && any(qc$original_width != 2560 | qc$original_height != 1920))
    stop("Expected original 2560 x 1920 AgroEcoDiv fields. Check the calibration.")
  if (jobs > 1L) {
    workers <- parallel::makeCluster(min(jobs, nrow(images)))
    on.exit(parallel::stopCluster(workers))
    parallel::clusterExport(workers, "measure_granules", envir = environment())
    measured <- parallel::parLapplyLB(workers, seq_len(nrow(images)), measure_robust_field,
                                     images = images, qc = qc, output_dir = output_dir)
  } else {
    measured <- lapply(seq_len(nrow(images)), measure_robust_field, images, qc, output_dir)
  }
  g <- do.call(rbind, measured)
  if (is.null(g)) stop("No objects retained. Inspect masks and quality.csv.")
  rownames(g) <- NULL
  tables <- if (profile == "agroecodiv") summarize_fields(g) else summarize_granules(g)
  if (profile == "agroecodiv") {
    # Field medians can only be computed for nonempty images. Make missing
    # contributions visible even for groups with no usable images.
    keys <- c("site", "genotype", "temperature_C", "objective")
    audit <- data.frame(images[keys], n_acquired = 1L, n_empty = as.integer(qc$kept == 0),
                        n_review = as.integer(qc$status == "review"))
    tables$groups <- merge(aggregate(audit[-seq_along(keys)], audit[keys], sum),
                           tables$groups, by = keys, all.x = TRUE)
    for (col in c("n_fields", "n_granules"))
      tables$groups[[col]][is.na(tables$groups[[col]])] <- 0L
  }
  tables <- c(list(granules = g, review = review_contours(g)), tables)
  for (name in names(tables))
    write.csv(tables[[name]], file.path(output_dir, paste0(name, ".csv")), row.names = FALSE)
  if (any(qc$status != "ok"))
    message("See quality.csv for ", sum(qc$status != "ok"),
            " flagged fields. Nonempty fields are included in summaries.")
  invisible(c(tables, list(quality = qc)))
}

run_robust <- function(manifest = "data/example/images.csv", output_dir = "out/example/robust",
                       jobs = 2L, min_area_um2 = 100, prominence_um = 0.65, dark = TRUE,
                       profile = c("agroecodiv", "standard")) {
  profile <- match.arg(profile)
  read_manifest(manifest, profile)
  stopifnot(length(jobs) == 1L, jobs >= 1L, as.integer(jobs) == jobs)
  args <- c("-B", "tools/robust_segmentation.py", "--manifest", shQuote(manifest),
            "--output", shQuote(output_dir), "--jobs", jobs, "--min-area-um2",
            format(min_area_um2, decimal.mark = "."), "--prominence-um",
            format(prominence_um, decimal.mark = "."), if (!dark) "--light")
  status <- system2(Sys.getenv("YAMSTAP_PYTHON", "python"), args)
  if (status != 0L) stop("Segmentation failed. Check Python dependencies and input images.")
  measure_robust(manifest, output_dir, jobs, profile)
}
