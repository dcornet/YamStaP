# Run from the project root. Only printed validation counts are required.
# Houngbo et al., J Sci Food Agric (2024), doi:10.1002/jsfa.12861, Fig. 3B.
# The data file transposes the published grid to put observed classes in rows.
source("R/10_ShapePerformance.R")
local({
  path <- "docs/validation"
  cm <- as.matrix(read.csv(file.path(path, "houngbo_3b.csv"), row.names = 1))
  s <- shape_metrics(cm)
  stopifnot(all(rowSums(cm) == 32), s$overall$correct == 105)
  write.csv(s$by_class, file.path(path, "houngbo_by_class.csv"), row.names = FALSE)
  write.csv(s$overall, file.path(path, "houngbo_overall.csv"), row.names = FALSE)
  pct <- function(x) sprintf("%.2f%%", 100 * x)
  ink <- "#132D44"
  muted <- "#435E74"
  accent <- "#007870"
  labels <- tools::toTitleCase(rownames(cm))
  png("docs/ShapeValidation.png", width = 1960, height = 922, res = 144, pointsize = 12,
      type = "cairo", bg = "white")
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "sans")
  plot.new()
  plot.window(c(0, 980), c(0, 461))
  tx <- function(x, y, t, k = 1, b = 1, col = ink, a = 0)
    text(x, y, t, cex = k, font = b, col = col, adj = c(a, .5))
  tx(20, 433, "Published random forest", 1.54, 2)
  tx(957, 433, "Houngbo et al.   /   Fig. 3B", 1, 2, muted, 1)
  tx(20, 397, sprintf("Validation     %d of %d correct     /     Accuracy %s     /     Balanced accuracy %s",
                     s$overall$correct, s$overall$n, pct(s$overall$accuracy),
                     pct(s$overall$balanced_accuracy)), 1.08, 2, accent)
  segments(20, 372, 958, 372, col = "#C4D4DB")
  tx(155, 349, "PREDICTED SHAPE", .85, 2, muted)
  tx(687, 349, "RECALL BY OBSERVED CLASS", .85, 2, muted)
  tx(20, 319, "Observed", .96, 2)
  centers <- 216 + 123 * (0:3)
  for (j in 1:4) tx(centers[j], 319, labels[j], .93, 2, ink, .5)
  for (i in 1:4) {
    y <- 274 - 61 * (i-1)
    tx(20, y, labels[i], 1.03, 2)
    for (j in 1:4) {
      v <- cm[i,j]
      fill <- if (i == j) accent else if (v == 0) "#F2F6F8" else
        grDevices::colorRampPalette(c("#FCE9DB", "#E68C5D"))(8)[v+1]
      rect(centers[j]-59, y-28, centers[j]+59, y+28, col=fill, border=NA)
      tx(centers[j], y, v, 1.30, 2, if (i==j) "white" else ink, .5)
    }
    recall <- s$by_class$recall[i]
    rect(688, y-7, 857, y+7, col="#DFEBED", border=NA)
    rect(688, y-7, 688+169*recall, y+7, col=accent, border=NA)
    tx(957, y, pct(recall), 1.08, 2, ink, 1)
  }
  tx(20, 28, "Each row contains 32 reference grains. Green cells show correct classifications.", .98, 1, muted)
  invisible(dev.off())
})
