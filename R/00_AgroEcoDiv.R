# 00. Index full-resolution AgroEcoDiv microscope fields from their filenames.
# Example: agroecodiv_manifest("data/example/images", "data/example/images.csv")
# For the full archive, pass the path to data/conformite2.csv as corrections.
# Calibration applies to the original 2560 x 1920 images. No tuber ID is encoded.

agroecodiv_manifest <- function(pic_dir, manifest, corrections = NULL, alata_only = TRUE) {
  if (!dir.exists(pic_dir)) stop("Missing image directory: ", pic_dir)
  if (!is.logical(alata_only) || length(alata_only) != 1L || is.na(alata_only))
    stop("alata_only must be TRUE or FALSE.")
  if (!grepl("[.]csv$", manifest, ignore.case = TRUE))
    stop("Choose a CSV filename for the manifest.")
  pic_dir <- normalizePath(pic_dir, winslash = "/", mustWork = TRUE)
  files <- list.files(pic_dir, pattern = "[.]jpe?g$", ignore.case = TRUE)
  if (!length(files)) stop("No JPEG images in ", pic_dir)
  ids <- tools::file_path_sans_ext(files)
  pattern <- "^(Duclos|Godet)_[[:alnum:]-]+_x?T(60|70)_x(10|40)_p[1-9][0-9]*$"
  bad <- !grepl(pattern, ids) | file.size(file.path(pic_dir, files)) == 0
  if (any(bad)) stop("Invalid or empty AgroEcoDiv files: ", paste(files[bad], collapse = ", "))
  if (anyDuplicated(ids)) stop("JPEG files share the same image_id: ", ids[anyDuplicated(ids)])

  fields <- do.call(rbind, strsplit(ids, "_", fixed = TRUE))
  site <- fields[, 1]
  genotype <- fields[, 2]
  # Look up the original site/variety pair once. Several corrections form cycles.
  needs_map <- site == "Duclos" & genotype %in%
    c("Oriental", "Toufi", "Boutou", "StVincent", "Inra15", "Pyramide")
  if (is.null(corrections)) {
    if (any(needs_map)) stop("These Duclos labels require corrections from conformite2.csv.")
  } else {
    map <- read.csv2(corrections, colClasses = "character", strip.white = TRUE)
    if (!all(c("Site", "Var0", "Var1") %in% names(map)) || anyNA(map) ||
        any(map == "") || anyDuplicated(map[c("Site", "Var0")]))
      stop("Expected a complete, unique Site/Var0 to Var1 mapping in conformite2.csv.")
    idx <- match(paste(site, genotype), paste(map$Site, map$Var0))
    if (any(needs_map & is.na(idx))) stop("Missing Duclos correction in conformite2.csv.")
    mapped <- !is.na(idx)
    genotype[mapped] <- map$Var1[idx[mapped]]
  }

  objective <- fields[, 4]
  tab <- data.frame(
    image_id = ids, file = files, genotype = genotype, site = site,
    temperature_C = as.integer(sub("^x?T", "", fields[, 3])),
    objective = objective, field = fields[, 5],
    um_per_px = ifelse(objective == "x10", 0.44, 0.11),
    stringsAsFactors = FALSE
  )
  # Species assignments follow the archive's StarchGrain_Stat.R.
  if (alata_only) tab <- tab[!tab$genotype %in% c("LacBleu", "IgnameJaune"), ]
  if (!nrow(tab)) stop("No D. alata images remain after filtering.")
  key <- tab[c("site", "genotype", "temperature_C", "objective", "field")]
  shared <- duplicated(key) | duplicated(key, fromLast = TRUE)
  if (any(shared))
    warning("Shared field metadata. Retaining distinct image IDs: ",
            paste(tab$image_id[shared], collapse = ", "))

  # Use portable paths for bundled images and absolute paths for external archives.
  dir.create(dirname(manifest), recursive = TRUE, showWarnings = FALSE)
  base <- normalizePath(dirname(manifest), winslash = "/", mustWork = TRUE)
  prefix <- paste0(sub("/$", "", base), "/")
  if (pic_dir != base) {
    folder <- if (startsWith(pic_dir, prefix)) substring(pic_dir, nchar(prefix) + 1L) else pic_dir
    tab$file <- file.path(folder, tab$file)
  }
  rownames(tab) <- NULL
  write.csv(tab, manifest, row.names = FALSE)
  invisible(tab)
}
