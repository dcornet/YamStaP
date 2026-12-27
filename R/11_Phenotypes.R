# Summaries for calibrated measurements. Group the samples listed in the
# manifest so a field with no retained objects is visible in the denominators.
read_robust_manifest <- function(path, profile) {
  images <- read_manifest(path, profile)
  if (profile == "standard") {
    objective <- tolower(gsub("[[:space:]]", "", images$objective))
    objective <- gsub("\u00d7", "x", objective, fixed = TRUE)
    objective[objective %in% c("10", "10x")] <- "x10"
    objective[objective %in% c("40", "40x")] <- "x40"
    if (!length(objective) || any(!objective %in% c("x10", "x40")))
      stop("Specify objective (x10 or x40) for every image. Only x10 enters phenotypes.")
    images$objective <- objective
  }
  images
}

# One group per combination of keys, even when identifiers contain separators.
phenotype_groups <- function(d, keys) {
  if (!nrow(d)) return(list())
  ids <- lapply(d[keys], function(v) match(v, unique(v)))
  split(seq_len(nrow(d)), do.call(paste, ids))
}

summarize_phenotypes <- function(images, qc, g, profile) {
  archive <- profile == "agroecodiv"
  group <- intersect(c("site", "genotype", "temperature_C", "objective", "split"), names(images))
  unit <- if (archive) "image_id" else "tuber"
  images$empty <- as.integer(qc$kept == 0L)
  images$review <- as.integer(qc$status == "review")
  images <- images[images$objective == "x10", ]
  # A tuber can span several fields. Pool its granules before taking its median.
  by_unit <- phenotype_groups(images, c(group, unit))
  first <- function(groups) vapply(groups, function(i) i[1L], integer(1))
  units <- images[first(by_unit), c(group, unit), drop = FALSE]
  units$shape_method <- rep(unique(g$shape_method), nrow(units))
  counts <- c("n_images", "n_empty", "n_review", "n_granules", "n_clusters",
              "n_irregular", "n_ambiguous", "n_assigned")
  traits <- c("area_um2", "major_um", "minor_um", "axis_ratio", "eccentricity")
  medians <- paste0("median_", traits)
  shares <- paste0("pct_", names(shape_colors))
  for (key in counts) units[[key]] <- integer(nrow(units))
  for (key in c(medians, "mad_area_um2", "coverage_pct", shares))
    units[[key]] <- rep(NA_real_, nrow(units))
  objects <- split(seq_len(nrow(g)), g$image_id)
  for (i in seq_along(by_unit)) {
    fields <- images[by_unit[[i]], ]
    idx <- unlist(objects[fields$image_id], use.names = FALSE)
    z <- g[idx, , drop = FALSE]
    called <- z$shape_call[!is.na(z$shape_call)]
    units[i, counts] <- c(nrow(fields), sum(fields$empty), sum(fields$review), nrow(z),
                          sum(z$shape_status == "cluster_review"),
                          sum(z$shape_status == "irregular_contour"),
                          sum(z$shape_status == "ambiguous"), length(called))
    if (nrow(z)) {
      units[i, medians] <- vapply(z[traits], median, numeric(1))
      units$mad_area_um2[i] <- raw_mad(z$area_um2)
      units$coverage_pct[i] <- 100 * length(called) / nrow(z)
    }
    if (length(called))
      units[i, shares] <- 100 * as.numeric(table(factor(called, levels = names(shape_colors)))) / length(called)
  }

  # Counts and coverage describe all measured objects. Size medians and
  # class frequencies give one vote to each contributing field or tuber.
  by_group <- phenotype_groups(units, group)
  out <- units[first(by_group), c(group, "shape_method"), drop = FALSE]
  out$unit <- rep(if (archive) "field" else "tuber", nrow(out))
  for (key in c("n_units", "n_units_with_size", "n_units_with_shapes", counts))
    out[[key]] <- integer(nrow(out))
  for (key in c(medians, "mad_area_um2", "coverage_pct", shares))
    out[[key]] <- rep(NA_real_, nrow(out))
  for (i in seq_along(by_group)) {
    z <- units[by_group[[i]], ]
    sizes <- z[z$n_granules > 0L, ]
    shapes <- z[z$n_assigned > 0L, ]
    out$n_units[i] <- nrow(z)
    out$n_units_with_size[i] <- nrow(sizes)
    out$n_units_with_shapes[i] <- nrow(shapes)
    out[i, counts] <- colSums(z[counts])
    if (nrow(sizes)) {
      out[i, medians] <- vapply(sizes[medians], median, numeric(1))
      out$mad_area_um2[i] <- raw_mad(sizes$median_area_um2)
      out$coverage_pct[i] <- 100 * out$n_assigned[i] / out$n_granules[i]
    }
    if (nrow(shapes)) out[i, shares] <- colMeans(shapes[shares])
  }
  rownames(units) <- rownames(out) <- NULL
  if (archive) return(list(phenotypes = out))
  # Preserve column names used in earlier standard-profile analyses.
  genotypes <- out
  genotypes$n_tubers <- out$n_units
  genotypes$median_tuber_area_um2 <- out$median_area_um2
  genotypes$mad_tuber_area_um2 <- out$mad_area_um2
  list(phenotypes = out, tubers = units, genotypes = genotypes)
}
