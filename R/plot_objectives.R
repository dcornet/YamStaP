# A single field photographed at two magnifications, and a separate cluster
# that demonstrates why the maximum-dependent area threshold can change.
objective_evidence <- function(images, candidates, registration, matches,
                               mask_dir, path, french = FALSE) {
  txt <- function(en, fr) if (french) fr else en
  id <- "Godet_Florido_T60_x40_p1"
  r <- registration[registration$image_id_40 == id & registration$status == "accepted", ]
  stopifnot(nrow(r) == 1)
  g <- matches[matches$image_id_40 == id & matches$grid == "archive", ]
  stopifnot(nrow(g) > 0)
  at <- function(x) images$file[match(x, images$image_id)]
  # Identical landmarks on the two original micrographs, without warping.
  hi <- jpeg::readJPEG(at(id))
  lo <- jpeg::readJPEG(at(r$image_id_10))
  xx <- round(r$tx) + 1:640
  yy <- round(r$ty) + 1:480
  patch <- lo[yy, xx, ]
  coords <- subset(candidates, image_id == id & grid == "archive")
  coords <- coords[match(g$candidate_40, coords$candidate), ]
  px <- coords$x_px - 1
  py <- coords$y_px - 1
  drawing_area(path, 1160, 1000)
  on.exit(dev.off())
  ink <- "#172E41"
  text(28, 965, txt("Florido   /   Same granules, two objectives",
                     "Florido   /   Les m\u00eames granules, deux objectifs"), adj = 0, cex = 1.8, font = 2)
  text(28, 925, txt("Godet, 60 \u00b0C     \u2022     Labels mark matching regions counted by the historical method.",
                     "Godet, 60 \u00b0C     \u2022     Les num\u00e9ros rep\u00e8rent les objets communs au traitement historique."),
       adj = 0, cex = 1.13, col = "#42576A")
  for (i in 1:2) {
    left <- c(28, 592)[i]
    text(left, 879, c(txt("10\u00d7     Field 3, detail", "10\u00d7     Champ 3, d\u00e9tail"),
                      txt("40\u00d7     Field 1", "40\u00d7     Champ 1"))[i],
         adj = 0, font = 2, cex = 1.3, col = c("#146782","#794EA1")[i])
    rasterImage(as.raster(if (i == 1) patch else hi), left, 450, left + 540, 855)
    scale_bar(left + 17, 467, 540, 0.44, 50)
    x <- if (i == 1) r$a*px + r$b*py + r$tx - round(r$tx) else px
    y <- if (i == 1) r$c*px + r$d*py + r$ty - round(r$ty) else py
    text(left + (x + 0.5) * 540/640, 855 - (y + 0.5) * 405/480,
         seq_len(nrow(g)), font = 2, col = "white", cex = 1)
  }
  text(28, 421, sprintf(txt("%d shared objects    /    Median paired area difference   %+.1f%%    /    Scale bars   50 \u00b5m",
                             "%d objets communs    /    \u00c9cart m\u00e9dian des aires appari\u00e9es   %+.1f %%    /    Barres   50 \u00b5m"),
                         nrow(g), median(g$delta_pct)), adj = 0, font = 2, cex = 1.18)

  segments(28, 390, 1132, 390, col = "#C4D5DF", lwd = 2)
  text(28, 355, txt("10\u00d7   /   A cluster in field 1", "10\u00d7   /   Un amas dans le champ 1"),
       font = 2, cex = 1.55, adj = 0)
  source_id <- "Godet_Florido_T60_x10_p1"
  old <- readRDS(file.path(mask_dir, paste0(source_id, "_archive.rds")))
  fine <- readRDS(file.path(mask_dir, paste0(source_id, "_common.rds")))
  src <- jpeg::readJPEG(at(source_id))
  obs <- candidates[candidates$image_id == source_id, ]
  parent <- subset(obs, grid == "archive" & !small_rule & !edge_rule)
  z <- parent[which.max(parent$area_um2), ]
  x <- round((z$x_px - 0.5) * 4) + (-199:200)
  y <- round((z$y_px - 0.5) * 4) + (-137:138)
  reg <- old[ceiling(x/4), ceiling(y/4)]
  high <- fine[x, y]
  children <- subset(obs, grid == "common" & area_um2 >= 100 & !touches_border)
  hit <- tabulate(high[reg == z$candidate], nbins = max(fine))
  n <- hit[children$candidate] * 0.44^2
  ids <- children$candidate[n > 0.50 * children$area_um2 & n > 0.10 * z$area_um2]
  stopifnot(!anyNA(ids), length(ids) == 3L)
  labels <- function(mat, ids) {
    colors <- c("#F0F5F7", "#176E84", "#A55531", "#7056A3", "#276957")
    as.raster(matrix(colors[1L + match(t(mat), ids, nomatch = 0L)], ncol(mat)))
  }
  tiles <- list(as.raster(src[y,x,]), labels(reg,z$candidate), labels(high,ids))
  captions <- c(txt("Micrograph", "Micrographie"),
                txt("Historical   /   1 region", "Historique   /   1 r\u00e9gion"),
                sprintf(txt("Common grid   /   %d regions", "Grille commune   /   %d r\u00e9gions"),length(ids)))
  for (i in 1:3) {
    l <- 28 + (i-1)*374
    text(l, 314, captions[i], adj = 0, font = 2, cex = 1.12)
    rasterImage(tiles[[i]], l, 52, l + 354, 52 + 354*length(y)/length(x), interpolate = i == 1)
  }
  text(28, 24, sprintf(txt("Largest historical region   %.0f \u00b5m\u00b2     /     Resulting minimum area across that field   %.0f \u00b5m\u00b2",
                            "Plus grande r\u00e9gion historique   %.0f \u00b5m\u00b2     /     Seuil appliqu\u00e9 dans tout le champ   %.0f \u00b5m\u00b2"),
                         z$area_um2, z$cutoff_um2), adj = 0, cex = 1.05, col = "#42576A")
}
