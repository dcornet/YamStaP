# Run from the repository root with source("R/pipeline.R").
# Example: result <- run_pipeline("data/example/images.csv", profile = "agroecodiv")
# Omit annotations and model to measure granules without classifying them.
for (script in c("01_SegmentGranules", "02_MeasureGranules", "03_ClassifyShapes",
                 "04_SummarizeTraits", "plot_results", "plot_agroecodiv")) {
  source(file.path("R", paste0(script, ".R")), local = TRUE)
}

read_manifest <- function(path, profile = "standard") {
  images <- read.csv(path, colClasses = "character", na.strings = character(),
                     fileEncoding = "UTF-8-BOM")
  archive <- profile == "agroecodiv"
  required <- c("image_id", "file", "genotype", "um_per_px",
                if (archive) c("site", "temperature_C", "objective", "field") else "tuber")
  if (!nrow(images) || !all(required %in% names(images)) ||
      any(trimws(as.matrix(images[required])) == ""))
    stop("Each image needs these fields: ", paste(required, collapse = ", "))
  images$um_per_px <- as.numeric(images$um_per_px)
  if (any(!is.finite(images$um_per_px) | images$um_per_px <= 0))
    stop("Every field needs a positive um_per_px calibration.")
  if (!"split" %in% names(images)) images$split <- "predict"
  if (any(!images$split %in% c("train", "test", "predict")))
    stop("Use train, test or predict in split.")
  if (anyDuplicated(images$image_id)) stop("Duplicated image_id in manifest.")
  if (.Platform$OS.type == "windows") images$file <- chartr("\\", "/", images$file)
  relative <- !grepl("^(/|[A-Za-z]:/)", images$file)
  images$file[relative] <- file.path(dirname(path), images$file[relative])
  images$file <- normalizePath(images$file, mustWork = TRUE)
  if (anyDuplicated(images$file)) stop("Repeated image file in manifest.")
  if (archive) {
    scale <- c(x10 = 0.44, x40 = 0.11)[images$objective]
    if (anyNA(scale) || any(images$um_per_px != scale))
      stop("Check the original AgroEcoDiv objective and calibration.")
    if (any(images$split != "predict"))
      stop("The archive has no tuber IDs for training and validation.")
    return(images)
  }
  units <- unique(images[c("genotype", "tuber", "split")])
  if (anyDuplicated(units[c("genotype", "tuber")]))
    stop("Assign all images of the same genotype and tuber to one split.")
  images
}

read_annotations <- function(path, images) {
  points <- read.csv(path, colClasses = "character", na.strings = character(),
                     fileEncoding = "UTF-8-BOM")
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
                         dark = TRUE, plots = TRUE, profile = c("standard", "agroecodiv"),
                         preview_id = NULL) {
  if (!requireNamespace("EBImage", quietly = TRUE))
    stop("Install EBImage with BiocManager. See Installation in README.md.")
  profile <- match.arg(profile)
  archive <- profile == "agroecodiv"
  if (archive && (!is.null(annotations) || !is.null(model)))
    stop("Use the standard profile with known tubers and a validated training set.")
  images <- read_manifest(manifest, profile)
  points <- if (!is.null(annotations)) read_annotations(annotations, images)
  if (!is.null(model) && any(images$split == "train"))
    stop("Use test or predict splits with an existing model.")
  preview <- if (any(images$split == "test")) which(images$split == "test")[1] else 1L
  if (!is.null(preview_id)) {
    preview <- match(preview_id, images$image_id)
    if (length(preview) != 1L || is.na(preview)) stop("Unknown preview image_id.")
  }
  traits <- checks <- vector("list", nrow(images))
  # Store only the overlays needed for a compact contact sheet.
  overlays <- list()
  for (i in seq_len(nrow(images))) {
    img <- images[i, ]
    if (archive) {
      field <- segment_agroecodiv(img$file, img$objective)
      meta <- img[c("image_id", "genotype", "site", "temperature_C",
                    "objective", "field", "um_per_px")]
      meta$working_um_per_px <- img$um_per_px * 4
      m <- measure_granules(field$labels, meta$working_um_per_px)
      lab <- EBImage::imageData(field$labels)
      rim <- c(lab[c(1, nrow(lab)), ], lab[, c(1, ncol(lab))])
      m$touches_border <- m$object_id %in% rim
      field$qc$retained_on_border <- sum(m$touches_border)
      if (plots && i <= 12L) overlays[[img$image_id]] <- field_overlay(field, m)
    } else {
      field <- segment_field(img$file, brush_px, tolerance, min_area_px, dark)
      meta <- img[c("image_id", "genotype", "tuber", "um_per_px", "split")]
      m <- measure_granules(field$labels, img$um_per_px)
      m$shape <- NA_character_
    }
    checks[[i]] <- data.frame(image_id = img$image_id, field$qc)
    if (!is.null(points)) {
      p <- points[points$image_id == img$image_id, ]
      if (nrow(p)) {
        ids <- match_points(field$labels, p, img$image_id)
        m$shape[match(ids, m$object_id)] <- p$shape
      }
    }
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
  summaries <- if (archive) summarize_fields(granules) else summarize_granules(granules)
  result <- c(list(granules = granules, quality = do.call(rbind, checks),
                   confusion = confusion, model = model,
                   preview_id = images$image_id[preview], field = example_field), summaries)
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  for (name in c("granules", "quality", names(summaries))) {
    write.csv(result[[name]], file.path(output_dir, paste0(name, ".csv")),
              row.names = FALSE, na = "")
  }
  if (!is.null(confusion)) {
    write.csv(as.data.frame.matrix(confusion), file.path(output_dir, "confusion.csv"))
  } else if (file.exists(file.path(output_dir, "confusion.csv"))) {
    warning("No validation data. The existing confusion.csv is from an earlier run.")
  }
  if (plots) {
    if (archive) {
      plot_agroecodiv(result, overlays, output_dir)
    } else {
      plot_results(result, output_dir)
    }
  }
  count <- function(n, unit) paste(n, paste0(unit, if (n == 1) "" else "s"))
  message(count(nrow(images), "image"), ", ", count(nrow(granules), "granule"), ", ",
          if (archive) count(nrow(result$groups), "group") else count(nrow(result$tubers), "tuber"),
          ". Outputs in ", output_dir)
  invisible(result)
}
