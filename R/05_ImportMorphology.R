# 05. Summarize an existing morphology export locally, without reprocessing images
# Usage   source("R/05_ImportMorphology.R")
#         result <- summarize_morphology("data/local/morphology.csv")
# Input   Semicolon-separated table, one granule per row, decimal point or comma.
#         Each TuberNo identifies a tuber within Var, Loc, Year and Experiment.
#         PicNo identifies a field within that tuber and Zoom. Keep zooms separate.
# Output  tubers.csv, genotypes.csv, quality.csv and morphology.png in output_dir.
#         Returns the three tables invisibly. Keep these files private.
#
# Preserve s.area in source units. Check calibration per zoom before interpreting
# areas as square micrometres. The radii must use the same linear unit as each
# other. Their ratio and eccentricity are dimensionless. No axis is rescaled.

summarize_morphology <- function(path, output_dir = "out/local/morphology") {
  group <- c("Var", "Loc", "Year", "Experiment", "Zoom")
  tuber <- c(group, "TuberNo")
  required <- c(tuber, "PicNo", "s.area", "s.radius.min", "s.radius.max", "m.eccentricity")
  x <- read.table(path, sep = ";", header = TRUE, colClasses = "character",
                  na.strings = c("", "NA"), strip.white = TRUE, check.names = FALSE,
                  comment.char = "", quote = "\"")
  missing <- setdiff(required, names(x))
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
  if (anyDuplicated(names(x))) stop("Column names must be unique.")
  if (!nrow(x)) stop("Empty morphology table.")

  number <- function(v) suppressWarnings(as.numeric(sub(",", ".", v, fixed = TRUE)))
  for (key in c(tuber, "PicNo")) x[[key]] <- trimws(x[[key]])
  absent <- function(v) is.na(v) | !nzchar(v)
  missing_key <- Reduce(`|`, lapply(x[tuber], absent))
  area <- number(x$s.area)
  rmin <- number(x$s.radius.min)
  rmax <- number(x$s.radius.max)
  ecc <- number(x$m.eccentricity)
  bad_area <- !is.finite(area) | area <= 0
  bad_radius <- !is.finite(rmin) | !is.finite(rmax) | rmin < 0 | rmax <= 0 | rmin > rmax
  bad_ecc <- !is.finite(ecc) | ecc < 0 | ecc > 1
  ratio <- rmin / rmax

  # Use a common set of complete granules for all three traits. Diagnostic
  # counts may overlap. CoefApl is checked against the ratio, never substituted.
  keep <- !(missing_key | bad_area | bad_radius | bad_ecc)
  quality <- data.frame(
    input_rows = nrow(x), retained_rows = sum(keep), excluded_rows = sum(!keep),
    missing_tuber_key = sum(missing_key), invalid_area = sum(bad_area),
    invalid_radii = sum(bad_radius), invalid_eccentricity = sum(bad_ecc),
    retained_without_picture_id = sum(keep & absent(x$PicNo)),
    coefapl_missing_or_inconsistent = NA_integer_
  )
  if ("CoefApl" %in% names(x)) {
    coef <- number(x$CoefApl)
    quality$coefapl_missing_or_inconsistent <- sum(keep & (!is.finite(coef) | abs(coef - ratio) > 1e-6))
  }
  if (!any(keep)) stop("No complete granules. Check identifiers and numeric fields.")
  if (any(!keep)) warning("Incomplete or invalid granules excluded. Inspect quality.csv.")
  d <- x[keep, c(tuber, "PicNo")]
  d$area <- area[keep]
  d$radius_ratio <- ratio[keep]
  d$eccentricity <- ecc[keep]

  # Encode each key independently so punctuation inside names cannot merge groups.
  summarize_by <- function(tab, keys, fun) {
    ids <- lapply(tab[keys], function(v) match(v, unique(v)))
    index <- do.call(paste, c(ids, sep = "/"))
    ans <- do.call(rbind, lapply(split(seq_len(nrow(tab)), index), function(i) {
      cbind(tab[i[1L], keys, drop = FALSE], fun(tab[i, , drop = FALSE]))
    }))
    rownames(ans) <- NULL
    ans
  }
  describe <- function(a, r, e) {
    data.frame(median_area = median(a), mad_area = mad(a, constant = 1),
               median_radius_ratio = median(r), mad_radius_ratio = mad(r, constant = 1),
               median_eccentricity = median(e), mad_eccentricity = mad(e, constant = 1))
  }

  # A missing picture identifier makes the total unknowable. Keep those granules.
  tubers <- summarize_by(d, tuber, function(g) {
    known <- !absent(g$PicNo)
    n <- length(unique(g$PicNo[known]))
    cbind(n_granules = nrow(g), n_images_known = n, n_images = if (all(known)) n else NA_integer_,
          describe(g$area, g$radius_ratio, g$eccentricity))
  })
  # Each tuber contributes one median per trait, irrespective of granule count.
  genotypes <- summarize_by(tubers, group, function(g) {
    cbind(n_tubers = nrow(g), n_granules = sum(g$n_granules),
          n_images_known = sum(g$n_images_known), n_images = sum(g$n_images),
          describe(g$median_area, g$median_radius_ratio, g$median_eccentricity))
  })

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  tables <- list(tubers = tubers, genotypes = genotypes, quality = quality)
  for (name in names(tables)) {
    write.csv(tables[[name]], file.path(output_dir, paste0(name, ".csv")), row.names = FALSE)
  }

  png(file.path(output_dir, "morphology.png"), width = 1500, height = 840, res = 145)
  on.exit(dev.off(), add = TRUE)
  zoom <- factor(tubers$Zoom)
  colors <- hcl.colors(nlevels(zoom), palette = "Dark 3")
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1), oma = c(2.5, 0, 3.5, 0), las = 1)
  for (trait in c("radius_ratio", "eccentricity")) {
    label <- if (trait == "radius_ratio") "Minimum / maximum radius" else "Eccentricity"
    plot(tubers$median_area, tubers[[paste0("median_", trait)]], type = "n",
         xlab = "Projected area (source units)", ylab = label, bty = "l")
    grid(col = "#E8EDEF", lty = 1)
    points(tubers$median_area, tubers[[paste0("median_", trait)]], pch = 16,
           col = adjustcolor(colors[zoom], alpha.f = 0.55), cex = 0.85)
  }
  mtext("Granule size and shape by tuber", side = 3, outer = TRUE, line = 1.4, font = 2)
  mtext("One point per tuber and zoom. Both axes show medians.", side = 3, outer = TRUE, line = 0)
  legend(grconvertX(0.5, "ndc"), grconvertY(0.04, "ndc"), xjust = 0.5, yjust = 0.5,
         legend = paste("Zoom", levels(zoom)), col = colors, pch = 16,
         horiz = TRUE, bty = "n", xpd = NA)
  invisible(tables)
}
