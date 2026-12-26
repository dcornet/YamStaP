# Run the D. alata archive locally. The source folder is never changed.
# Usage: Rscript run_archive.R /path/to/INRA_Lucienne_AgrocEcoDiv_Amidon
# Or source this file in RStudio, then call run_archive("path/to/project").
source("R/00_AgroEcoDiv.R")
source("R/pipeline.R")

check_archived_areas <- function(granules, archive_dir) {
  # The RDS files predate the variety corrections. Match the original filename.
  rows <- lapply(split(granules, granules$objective), function(subset) {
    zoom <- subset$objective[1]
    ref <- readRDS(file.path(archive_dir, if (zoom == "x10") "df_10x.rds" else "df_40x.rds"))
    key <- with(ref, paste(Site, Var, Temp, Zoom, PicNo, sep = "_"))
    original <- split(ref$s.area, tools::file_path_sans_ext(key))
    do.call(rbind, lapply(split(subset, subset$image_id), function(g) {
      id <- g$image_id[1]
      a <- original[[id]]
      expected <- a * g$working_um_per_px[1]^2
      data.frame(image_id = id, archived_count = length(a), measured_count = nrow(g),
                 same_areas = length(a) == nrow(g) &&
                   isTRUE(all.equal(sort(expected), sort(g$area_um2), tolerance = 1e-8)))
    }))
  })
  do.call(rbind, rows)
}

run_archive <- function(archive_dir, output_dir = "out/local/AgroEcoDiv") {
  manifest <- file.path(output_dir, "images.csv")
  agroecodiv_manifest(file.path(archive_dir, "pic"), manifest,
                      file.path(archive_dir, "data", "conformite2.csv"))
  result <- run_pipeline(manifest, output_dir = output_dir,
                         profile = "agroecodiv", plots = FALSE)
  reference <- file.path(archive_dir, c("df_10x.rds", "df_40x.rds"))
  if (all(file.exists(reference))) {
    audit <- check_archived_areas(result$granules, archive_dir)
    write.csv(audit, file.path(output_dir, "area_check.csv"), row.names = FALSE)
    message(sum(audit$same_areas), " of ", nrow(audit),
            " fields match the archived counts and calibrated areas.")
    if (!all(audit$same_areas)) warning("Inspect discrepancies in area_check.csv.")
  }
  invisible(result)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Supply the local AgroEcoDiv project directory.")
  run_archive(args[1])
}
