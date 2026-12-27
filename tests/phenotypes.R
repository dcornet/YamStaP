# Tests of the summary denominators using only the bundled measurements.
source("R/07_RobustSegmentation.R")
local({
  path <- "out/example/robust"
  g <- read.csv(file.path(path, "granules.csv"), na.strings = "")
  qc <- read.csv(file.path(path, "quality.csv"))
  archive <- read_robust_manifest("data/example/images.csv", "agroecodiv")
  p <- summarize_phenotypes(archive, qc, g, "agroecodiv")$phenotypes
  expected <- read.csv(file.path(path, "comparison_10x.csv"))
  stopifnot(all(p$objective == "x10"), all(p$n_units == 3L), all(p$unit == "field"),
            sum(p$n_granules) == 623L, sum(p$n_assigned) == 290L,
            sum(p$n_clusters) == 243L, sum(p$n_ambiguous) == 90L,
            all(abs(p$median_area_um2 - expected$median_field_area_um2[match(p$genotype, expected$genotype)]) < 1e-6))

  # Mock unit identifiers exercise grouping. The archive has no known tubers.
  index <- archive[c("image_id", "file", "genotype", "um_per_px", "objective")]
  index$tuber <- ifelse(archive$field == "p1", "one", "two")
  index$objective <- ifelse(archive$objective == "x40", "40X", "10x")
  file <- tempfile(fileext = ".csv")
  # Windows spreadsheets can prefix the first CSV header with a UTF-8 BOM.
  csv <- paste(capture.output(write.csv(index, row.names = FALSE)), collapse = "\n")
  writeBin(c(as.raw(c(239, 187, 191)), charToRaw(enc2utf8(paste0(csv, "\n")))), file)
  images <- read_robust_manifest(file, "standard")
  stopifnot(identical(archive$objective, images$objective))
  for (bad in list("20x", "", NULL)) {
    index$objective <- bad
    write.csv(index, file, row.names = FALSE)
    stopifnot(inherits(try(read_robust_manifest(file, "standard"), silent = TRUE), "try-error"))
  }
  s <- summarize_phenotypes(images, qc, g, "standard")
  p <- s$phenotypes
  t <- s$tubers
  stopifnot(nrow(p) == 2, nrow(t) == 4, all(p$n_units == 2), all(p$unit == "tuber"),
            all(p$n_images == 3L), sum(p$n_granules) == 623L,
            identical(s$genotypes$median_tuber_area_um2, p$median_area_um2))
  for (i in seq_len(nrow(p))) {
    z <- t[t$genotype == p$genotype[i], ]
    stopifnot(p$median_area_um2[i] == median(z$median_area_um2),
              p$pct_round[i] == mean(z$pct_round),
              p$coverage_pct[i] == 100 * sum(z$n_assigned) / sum(z$n_granules))
  }
  # Empty units stay in the manifest. A unit without calls has no class mix.
  empty <- images$tuber == "one" & images$objective == "x10"
  qc$kept[empty] <- 0L
  g <- g[!g$image_id %in% images$image_id[empty], ]
  g$shape_status[!is.na(g$shape_call)] <- "ambiguous"
  g$shape_call <- NA_character_
  p <- summarize_phenotypes(images, qc, g, "standard")$phenotypes
  stopifnot(all(p$n_empty == 1), all(p$n_units_with_size == 1),
            all(p$n_units_with_shapes == 0), all(is.na(p$pct_round)),
            all(p$coverage_pct == 0), all(is.finite(p$median_area_um2)))
  no_size <- images$objective == "x10"
  qc$kept[no_size] <- 0L
  g <- g[g$objective == "x40", ]
  p <- summarize_phenotypes(images, qc, g, "standard")$phenotypes
  stopifnot(all(p$n_granules == 0), all(is.na(p$coverage_pct)), all(is.na(p$median_area_um2)))
  visual <- summarize_phenotypes(images[!no_size, ], qc[!no_size, ], g, "standard")
  stopifnot(!nrow(visual$phenotypes), !nrow(visual$tubers), !nrow(visual$genotypes))
  message("Phenotype grouping, objectives and missing denominators passed.")
})
