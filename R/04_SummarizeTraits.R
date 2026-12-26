# 04. Describe size and shape by tuber and genotype
# Usage: summary <- summarize_granules(granules)
# Input: a granule table with optional predicted classes.
# Output: two levels of aggregation. Each tuber has equal weight within a genotype.

raw_mad <- function(x) stats::mad(x, constant = 1)

summarize_granules <- function(granules) {
  keys <- lapply(granules[c("genotype", "tuber")], function(x) match(x, unique(x)))
  by_tuber <- split(granules, paste(keys$genotype, keys$tuber))
  tubers <- do.call(rbind, lapply(by_tuber, function(g) {
    tab <- data.frame(genotype = g$genotype[1], tuber = g$tuber[1],
                      n_images = length(unique(g$image_id)), n_granules = nrow(g),
                      median_area_um2 = median(g$area_um2), mad_area_um2 = raw_mad(g$area_um2))
    if ("predicted" %in% names(g)) {
      for (s in names(shape_colors)) tab[[paste0("pct_", s)]] <- 100 * mean(g$predicted == s)
    }
    tab
  }))
  genotypes <- do.call(rbind, lapply(split(tubers, tubers$genotype), function(t) {
    tab <- data.frame(genotype = t$genotype[1], n_tubers = nrow(t),
                      n_images = sum(t$n_images), n_granules = sum(t$n_granules),
                      median_tuber_area_um2 = median(t$median_area_um2),
                      mad_tuber_area_um2 = raw_mad(t$median_area_um2))
    for (s in grep("^pct_", names(t), value = TRUE)) tab[[s]] <- mean(t[[s]])
    tab
  }))
  rownames(tubers) <- rownames(genotypes) <- NULL
  list(tubers = tubers, genotypes = genotypes)
}

# The photographic archive identifies fields, not biological replicates.
# Preserve each field first. Within a group every field contributes one median.
summarize_fields <- function(granules) {
  keys <- c("site", "genotype", "temperature_C", "objective")
  fields <- do.call(rbind, lapply(split(granules, granules$image_id), function(g) {
    tab <- g[1, c("image_id", keys, "field", "working_um_per_px")]
    tab$n_granules <- nrow(g)
    tab$median_area_um2 <- median(g$area_um2)
    tab$mad_area_um2 <- raw_mad(g$area_um2)
    tab$median_radius_ratio <- median(g$radius_ratio)
    tab$median_axis_ratio <- median(g$axis_ratio)
    tab$median_eccentricity <- median(g$eccentricity)
    tab
  }))
  ids <- lapply(fields[keys], function(v) match(v, unique(v)))
  strata <- split(fields, do.call(paste, ids))
  groups <- do.call(rbind, lapply(strata, function(f) {
    tab <- f[1, keys]
    tab$n_fields <- nrow(f)
    tab$n_granules <- sum(f$n_granules)
    tab$median_field_area_um2 <- median(f$median_area_um2)
    tab$mad_field_area_um2 <- raw_mad(f$median_area_um2)
    tab
  }))
  groups <- groups[do.call(order, groups[keys]), ]
  rownames(groups) <- rownames(fields) <- NULL
  list(fields = fields, groups = groups)
}
