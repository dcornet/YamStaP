# 06. Compare fields observed with different objectives on the AgroEcoDiv archive.
# The historical segmentation is preserved. Use identical physical units for
# alternative filters and never match by field number alone.
source("R/pipeline.R")

objective_candidates <- function(img, grid, mask_dir = NULL) {
  common <- grid == "common"
  z <- agroecodiv_candidates(img$file, img$objective, common_grid = common)
  lab <- EBImage::imageData(z$labels)
  if (!is.null(mask_dir)) {
    saveRDS(lab, file.path(mask_dir, paste0(img$image_id, "_", grid, ".rds")))
  }
  scale <- if (common) 0.44 else img$um_per_px * 4
  w <- nrow(lab)
  h <- ncol(lab)
  idx <- which(lab > 0L)
  pixels <- split(idx - 1L, lab[idx])
  stopifnot(identical(as.integer(names(pixels)), seq_along(z$sizes)))
  box <- t(vapply(pixels, function(p) c(range(p %% w), range(p %/% w)), numeric(4)))
  boundary <- box[, 1] == 0 | box[, 2] == w - 1 | box[, 3] == 0 | box[, 4] == h - 1
  # The eligible rectangle for a strictly interior bounding box has
  # (w - box_width - 1) by (h - box_height - 1) discrete positions.
  eligible <- (w - (box[, 2] - box[, 1]) - 2) * (h - (box[, 4] - box[, 3]) - 2)
  area <- z$sizes * scale^2
  data.frame(image_id = img$image_id, grid = grid, objective = img$objective,
             candidate = seq_along(area), um_per_px = scale,
             x_px = z$moments[, "m.cx"], y_px = z$moments[, "m.cy"],
             area_um2 = area, cutoff_um2 = max(area) / 10,
             edge_rule = z$edge, small_rule = z$small, touches_border = boundary,
             position_weight = ifelse(boundary, NA_real_, w * h / eligible),
             row.names = NULL)
}

scan_objective_field <- function(img, mask_dir) {
  historic <- objective_candidates(img, "archive", mask_dir)
  if (img$objective == "x10") {
    common <- objective_candidates(img, "common", mask_dir)
  } else {
    # The original 40x working image is already on the common grid.
    common <- historic
    common$grid <- "common"
  }
  rbind(historic, common)
}

scan_objectives <- function(images, workers = 1L, mask_dir = NULL) {
  if (!is.null(mask_dir)) dir.create(mask_dir, recursive = TRUE, showWarnings = FALSE)
  input <- split(images, images$image_id)
  if (workers == 1L) {
    parts <- lapply(input, scan_objective_field, mask_dir)
  } else {
    pool <- parallel::makeCluster(min(workers, length(input)))
    on.exit(parallel::stopCluster(pool))
    parallel::clusterExport(pool, c("agroecodiv_candidates", "objective_candidates",
                                    "scan_objective_field"), envir = environment())
    parts <- parallel::parLapplyLB(pool, input, scan_objective_field, mask_dir)
  }
  do.call(rbind, parts)
}

# Exact median for equal weights. Use midpoints if weight falls exactly at 50%.
position_median <- function(x, w) {
  if (!length(x)) return(NA_real_)
  i <- order(x)
  cs <- cumsum(w[i])
  mid <- sum(w) / 2
  j <- which(cs >= mid)[1L]
  if (cs[j] == mid) mean(x[i[j:(j + 1L)]]) else x[i[j]]
}

# Nested steps change one rule at a time. The 100 um2 floor is an exploratory
# common size limit, not a biological boundary or a target fitted to Florido.
objective_steps <- function(candidates) {
  old <- candidates[candidates$grid == "archive", ]
  fine <- candidates[candidates$grid == "common", ]
  inside <- fine[!fine$touches_border, ]
  tab <- function(x, name, weighted = FALSE) {
    area <- x$area_um2
    data.frame(method = name, n = length(area), median_um2 = if (weighted)
      position_median(area, x$position_weight) else median(area))
  }
  selected <- inside[inside$area_um2 >= 100, ]
  rbind(
    tab(old[!old$edge_rule & !old$small_rule, ], "historical"),
    tab(old[!old$edge_rule, ], "no_area_filter"),
    tab(old[!old$edge_rule & old$area_um2 >= 100, ], "fixed_100"),
    tab(old[!old$touches_border & old$area_um2 >= 100, ], "strict_100"),
    tab(old[!old$touches_border & !old$small_rule, ], "strict_relative"),
    tab(selected, "common_100"),
    tab(selected, "weighted_100", TRUE),
    do.call(rbind, lapply(c(0, 50, 150, 200, 250, 300), function(limit)
      tab(inside[inside$area_um2 >= limit, ], paste0("common_", limit))))
  )
}

compare_objectives <- function(images, candidates) {
  stopifnot(setequal(images$image_id, candidates$image_id))
  sets <- split(candidates, candidates$image_id)
  meta <- c("image_id", "genotype", "site", "temperature_C", "objective", "field")
  fields <- do.call(rbind, lapply(sets, function(x) {
    info <- images[match(x$image_id[1], images$image_id), meta]
    old <- x[x$grid == "archive", ]
    info$historic_cutoff_um2 <- old$cutoff_um2[1]
    info$small_removed <- sum(old$small_rule & !old$edge_rule)
    steps <- objective_steps(x)
    cbind(info[rep(1L, nrow(steps)), ], steps)
  }))
  rownames(fields) <- NULL
  keys <- c("genotype", "site", "temperature_C", "method")
  index <- do.call(paste, fields[c(keys, "objective")])
  groups <- do.call(rbind, lapply(split(fields, index), function(x) {
    # Never silently drop an empty field from the median of field medians.
    data.frame(x[1, c(keys, "objective")], n_fields = nrow(x),
               n_objects = sum(x$n), median_um2 = median(x$median_um2))
  }))
  split_table <- function(obj) groups[groups$objective == obj, setdiff(names(groups), "objective")]
  pairs <- merge(split_table("x10"), split_table("x40"), by = keys,
                 suffixes = c("_10", "_40"), all = TRUE)
  pairs$delta_pct <- 100 * (pairs$median_um2_40 / pairs$median_um2_10 - 1)
  list(fields = fields, comparisons = pairs)
}

# Map each pixel of the 640 x 480 view at 40x to the native 10x image.
# The transform is affine and zero-based, with pixel centres at integer values.
project_low <- function(low, transform, size = c(640L, 480L)) {
  scale <- 2560 / nrow(low)
  stopifnot(ncol(low) * scale == 1920, scale %in% c(1, 4))
  idx <- seq_len(prod(size)) - 1L
  x <- idx %% size[1]
  y <- idx %/% size[1]
  u <- floor((transform$a*x + transform$b*y + transform$tx + 0.5) / scale) + 1L
  v <- floor((transform$c*x + transform$d*y + transform$ty + 0.5) / scale) + 1L
  valid <- u >= 1 & v >= 1 & u <= nrow(low) & v <= ncol(low)
  ans <- integer(length(idx))
  ans[valid] <- low[cbind(u[valid], v[valid])]
  matrix(ans, nrow = size[1])
}

# Require reciprocal maximum overlap and IoU >= 0.5. Use full low-magnification
# object areas in the denominator even for objects truncated by the high view.
match_objectives <- function(candidates, registration, mask_dir) {
  matches <- registration[registration$status == "accepted", ]
  if (!nrow(matches)) return(data.frame())
  by_field <- split(candidates, candidates$image_id)
  read_lab <- function(id, grid) readRDS(file.path(mask_dir, paste0(id, "_", grid, ".rds")))
  run <- function(t, grid) {
    lo <- by_field[[t$image_id_10]]
    hi <- by_field[[t$image_id_40]]
    lo <- lo[lo$grid == grid, ]
    hi <- hi[hi$grid == grid, ]
    low <- read_lab(t$image_id_10, grid)
    high <- read_lab(t$image_id_40, "archive")
    mapped <- project_low(low, t, dim(high))
    det <- abs(t$a*t$d - t$b*t$c)
    area_in_pixels <- as.numeric(tabulate(low)) * (2560 / nrow(low))^2 / det
    hits <- which(mapped > 0 & high > 0)
    if (!length(hits)) return(NULL)
    ix <- mapped[hits] + nrow(lo) * (high[hits] - 1)
    cross <- matrix(tabulate(ix, nrow(lo) * nrow(hi)), nrow(lo))
    best <- max.col(t(cross), ties.method = "first")
    j <- seq_len(nrow(hi))
    overlap <- cross[cbind(best, j)]
    iou <- overlap / (area_in_pixels[best] + tabulate(high) - overlap)
    mutual <- max.col(cross, ties.method = "first")[best] == j
    keep <- function(x) {
      if (grid == "archive") !x$edge_rule & !x$small_rule else !x$touches_border & x$area_um2 >= 100
    }
    good <- mutual & iou >= 0.5 & keep(hi) & keep(lo)[best]
    if (!any(good)) return(NULL)
    a <- lo$area_um2[best[good]]
    b <- hi$area_um2[good]
    data.frame(image_id_10 = t$image_id_10, image_id_40 = t$image_id_40, grid = grid,
               candidate_10 = best[good], candidate_40 = j[good],
               area_10 = a, area_40 = b, delta_pct = 100 * (b/a - 1), iou = iou[good])
  }
  do.call(rbind, lapply(seq_len(nrow(matches)), function(i) {
    t <- matches[i, ]
    rbind(run(t, "archive"), run(t, "common"))
  }))
}

write_objective_results <- function(images, candidates, output_dir, registration = NULL,
                                    mask_dir = NULL) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  out <- compare_objectives(images, candidates)
  if (!is.null(registration)) {
    out$matches <- match_objectives(candidates, registration, mask_dir)
  }
  for (key in names(out)) {
    write.csv(out[[key]], file.path(output_dir, paste0(key, ".csv")), row.names = FALSE)
  }
  invisible(out)
}

# How sensitive are the three Florido field medians to the sampled area?
# Crop masks, not images. Keeping the original segmentation fixed isolates the
# field size and boundary rule. This exercise cannot recreate the optics.
tile_control <- function(images, candidates, mask_dir, genotype = "Florido",
                         site = "Godet", temperature = 60) {
  ids <- images$image_id[images$genotype == genotype & images$site == site &
                           images$temperature_C == temperature & images$objective == "x10"]
  if (length(ids) != 3L) stop("This window diagnostic requires three 10x fields.")
  rows <- lapply(ids, function(id) {
    lab <- readRDS(file.path(mask_dir, paste0(id, "_common.rds")))
    allowed <- candidates[candidates$image_id == id & candidates$grid == "common" &
                            !candidates$touches_border & candidates$area_um2 >= 100, ]
    windows <- expand.grid(column = 0:3, row = 0:3)
    do.call(rbind, lapply(seq_len(nrow(windows)), function(i) {
      win <- lab[windows$column[i] * 640 + 1:640, windows$row[i] * 480 + 1:480]
      rim <- c(win[c(1, 640), ], win[, c(1, 480)])
      # A complete region must be interior to a single tile.
      n <- tabulate(win, nbins = max(lab))
      keep <- !(allowed$candidate %in% rim) &
        n[allowed$candidate] == round(allowed$area_um2 / 0.44^2)
      data.frame(image_id = id, windows[i, ], n = sum(keep),
                 median_um2 = median(allowed$area_um2[keep]))
    }))
  })
  medians <- lapply(rows, function(x) x$median_um2[is.finite(x$median_um2)])
  if (!all(lengths(medians))) stop("A parent field has no usable tiles.")
  choices <- expand.grid(medians)
  list(tiles = do.call(rbind, rows), triplets = apply(choices, 1, median))
}

# Compare a legacy region with its fine-grid components in the same 10x JPEG.
# Count substantial overlaps only. Multiple children flag a possible cluster.
inspect_splits <- function(candidates, mask_dir, id) {
  x <- candidates[candidates$image_id == id, ]
  old <- x[x$grid == "archive" & !x$edge_rule & !x$small_rule, ]
  fine <- x[x$grid == "common" & !x$touches_border & x$area_um2 >= 100, ]
  legacy <- readRDS(file.path(mask_dir, paste0(id, "_archive.rds")))
  full <- readRDS(file.path(mask_dir, paste0(id, "_common.rds")))
  stopifnot(all(dim(full) == 4 * dim(legacy)))
  pix <- which(full > 0) - 1L
  parent <- legacy[cbind((pix %% 2560L) %/% 4L + 1L, pix %/% 10240L + 1L)]
  child <- full[pix + 1L]
  tab <- as.data.frame(table(parent, child), stringsAsFactors = FALSE)
  tab <- tab[tab$Freq > 0, ]
  tab$old_area_um2 <- old$area_um2[match(tab$parent, old$candidate)]
  tab$new_area_um2 <- fine$area_um2[match(tab$child, fine$candidate)]
  tab$overlap_um2 <- tab$Freq * 0.44^2
  tab <- tab[complete.cases(tab), ]
  tab <- tab[tab$overlap_um2 > 0.50 * tab$new_area_um2 &
               tab$overlap_um2 > 0.10 * tab$old_area_um2, ]
  tab$image_id <- id
  tab$children <- as.integer(table(tab$parent)[tab$parent])
  tab[, c("image_id", "parent", "old_area_um2", "children", "child", "new_area_um2", "overlap_um2")]
}

# Return a reproducible window check and region audit for the six Florido fields.
florido_check <- function(images, candidates, mask_dir) {
  trial <- tile_control(images, candidates, mask_dir)
  splits <- do.call(rbind, lapply(unique(trial$tiles$image_id), function(id)
    inspect_splits(candidates, mask_dir, id)))
  q <- quantile(trial$triplets, c(.025, .5, .975), names = FALSE)
  x <- images[images$genotype == "Florido" & images$site == "Godet" &
                images$temperature_C == 60 & images$objective == "x40", ]
  med <- vapply(x$image_id, function(id) {
    keep <- candidates$image_id == id & candidates$grid == "common" &
      !candidates$touches_border & candidates$area_um2 >= 100
    median(candidates$area_um2[keep])
  }, numeric(1))
  windows <- data.frame(n_triplets = length(trial$triplets), q025 = q[1], q50 = q[2],
                        q975 = q[3], measured_40 = median(med),
                        fraction_at_or_below_40 = mean(trial$triplets <= median(med)))
  list(tiles = trial$tiles, windows = windows, splits = splits)
}

common_measurements <- function(images, candidates) {
  x <- candidates[candidates$grid == "common" & !candidates$touches_border &
                    candidates$area_um2 >= 100, ]
  meta <- images[match(x$image_id, images$image_id),
                 c("image_id", "genotype", "site", "temperature_C", "objective", "field")]
  cbind(meta, x[c("candidate", "um_per_px", "x_px", "y_px", "area_um2")])
}
