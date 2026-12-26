# Run from the repository root with source("R/pipeline.R").
# Example: result <- run_pipeline("data/example/images.csv", "data/example/labels.csv")
# Omit annotations and model to measure granules without classifying them.
for (script in c("01_SegmentGranules", "02_MeasureGranules", "03_ClassifyShapes",
                 "04_SummarizeTraits", "plot_results")) {
  source(file.path("R", paste0(script, ".R")), local = TRUE)
}

read_manifest <- function(path) {
  images <- read.csv(path, colClasses = "character", na.strings = character())
  required <- c("image_id", "file", "genotype", "tuber", "um_per_px")
  if (!nrow(images) || !all(required %in% names(images)) ||
      any(trimws(as.matrix(images[required])) == ""))
    stop("Each image needs image_id, file, genotype, tuber and um_per_px.")
  images$um_per_px <- as.numeric(images$um_per_px)
  if (any(!is.finite(images$um_per_px) | images$um_per_px <= 0))
    stop("Every field needs a positive um_per_px calibration.")
  if (!"split" %in% names(images)) images$split <- "predict"
  if (any(!images$split %in% c("train", "test", "predict")))
    stop("Use train, test or predict in split.")
  if (anyDuplicated(images$image_id)) stop("Duplicated image_id in manifest.")
  images$file <- normalizePath(file.path(dirname(path), images$file), mustWork = TRUE)
  if (anyDuplicated(images$file)) stop("Repeated image file in manifest.")
  units <- unique(images[c("genotype", "tuber", "split")])
  if (anyDuplicated(units[c("genotype", "tuber")]))
    stop("Assign all images of the same genotype and tuber to one split.")
  images
}

read_annotations <- function(path, images) {
  points <- read.csv(path, colClasses = "character")
  if (!nrow(points) || !all(c("image_id", "x_px", "y_px", "shape") %in% names(points)))
    stop("Annotations require image_id, x_px, y_px and shape.")
  if (any(!points$image_id %in% images$image_id)) stop("Unknown image_id in annotations.")
  if (any(!points$shape %in% names(shape_colors))) stop("Unrecognized shape class.")
  if (any(points$image_id %in% images$image_id[images$split == "predict"]))
    stop("Use train or test for annotated images.")
  points$x_px <- as.numeric(points$x_px)
  points$y_px <- as.numeric(points$y_px)
  points
}

run_pipeline <- function(manifest, annotations = NULL, output_dir = "out/local/images",
                         model = NULL, seed = 2023L, ntree = 500L,
                         brush_px = 5L, tolerance = 2, min_area_px = 25L,
                         dark = TRUE, plots = TRUE) {
  if (!requireNamespace("EBImage", quietly = TRUE))
    stop("Install EBImage with BiocManager. See Installation in README.md.")
  images <- read_manifest(manifest)
  points <- if (!is.null(annotations)) read_annotations(annotations, images)
  if (!is.null(model) && any(images$split == "train"))
    stop("Use test or predict splits with an existing model.")
  preview <- if (any(images$split == "test")) which(images$split == "test")[1] else 1L
  traits <- checks <- vector("list", nrow(images))
  for (i in seq_len(nrow(images))) {
    img <- images[i, ]
    field <- segment_field(img$file, brush_px, tolerance, min_area_px, dark)
    checks[[i]] <- data.frame(image_id = img$image_id, field$qc)
    m <- measure_granules(field$labels, img$um_per_px)
    m$shape <- NA_character_
    if (!is.null(points)) {
      p <- points[points$image_id == img$image_id, ]
      if (nrow(p)) {
        ids <- match_points(field$labels, p, img$image_id)
        m$shape[match(ids, m$object_id)] <- p$shape
      }
    }
    meta <- img[c("image_id", "genotype", "tuber", "um_per_px", "split")]
    traits[[i]] <- cbind(meta[rep(1L, nrow(m)), ], m)
    if (i == preview) example_field <- field
  }
  granules <- do.call(rbind, traits)
  rownames(granules) <- NULL
  confusion <- NULL
  if (!is.null(points) || !is.null(model)) {
    fit <- classify_granules(granules, model, seed, ntree)
    granules <- fit$granules
    model <- fit$model
    confusion <- fit$confusion
  }
  result <- c(list(granules = granules, quality = do.call(rbind, checks),
                   confusion = confusion, model = model,
                   preview_id = images$image_id[preview], field = example_field),
              summarize_granules(granules))
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  for (name in c("granules", "quality", "tubers", "genotypes")) {
    write.csv(result[[name]], file.path(output_dir, paste0(name, ".csv")),
              row.names = FALSE, na = "")
  }
  if (!is.null(confusion)) {
    write.csv(as.data.frame.matrix(confusion), file.path(output_dir, "confusion.csv"))
  } else if (file.exists(file.path(output_dir, "confusion.csv"))) {
    warning("No validation data. The existing confusion.csv is from an earlier run.")
  }
  if (plots) plot_results(result, output_dir)
  count <- function(n, unit) paste(n, paste0(unit, if (n == 1) "" else "s"))
  message(count(nrow(images), "image"), ", ", count(nrow(granules), "granule"), ", ",
          count(nrow(result$tubers), "tuber"), ". Outputs in ", output_dir)
  invisible(result)
}
