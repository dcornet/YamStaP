# Integration check with private archives, run from the project root.
# Rscript tests/legacy_shapes.R /path/to/ShapeLDA.RDS [granules.csv] [StarchShape40.csv]
# By default the target is out/example/robust/granules.csv.

source("R/09_LegacyShapes.R")
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) {
  message("Skipping historical shape check. Supply the private ShapeLDA.RDS file.")
} else {
  reference <- readRDS(args[1])
  example <- "out/example/robust/granules.csv"
  target <- if (length(args) >= 2L) args[2] else example
  validation <- if (length(args) >= 3L) args[3] else NULL
  output <- "out/local/legacy_shapes"
  if (identical(target, example)) output <- file.path(output, "example")
  g <- read.csv(target, stringsAsFactors = FALSE)
  set.seed(7)
  initial_seed <- .Random.seed
  result <- run_legacy_shapes(reference, g, output, validation)
  stopifnot(identical(initial_seed, .Random.seed))

  qc <- result$reference_qc
  cv <- result$cv_predictions
  stopifnot(qc$total == 156L, qc$invalid == 1L, qc$conflicting == 2L,
            qc$retained == 153L, nrow(cv) == qc$retained, !anyDuplicated(cv$reference_row),
            length(unique(cv$variety)) == 43L, sum(cv$zoom == "x10") == 20L,
            all(as.character(cv$observed) == reference$Shape[cv$reference_row]))
  check_scores <- function(predictions, scores, confusion) {
    for (m in c("lda", "rf")) {
      hit <- predictions[[paste0(m, "_class")]] == predictions$observed
      score <- scores[scores$method == m & scores$n == nrow(predictions), ]
      stopifnot(nrow(score) == 1L, sum(hit) == score$correct,
                mean(hit) == score$accuracy, sum(confusion$Freq[confusion$method == m]) == length(hit),
                score$balanced_accuracy >= 0, score$balanced_accuracy <= 1)
    }
  }
  check_scores(cv, result$cv_scores, result$cv_confusion)
  stopifnot(nrow(result$cv_by_class) == 24L,
            all(subset(result$cv_by_class, zoom == "x10" & method == "rf")$support == c(7, 5, 5, 3)))
  p <- result$predictions
  eligible <- with(g, which(objective == "x10" & cluster_alert == "none" & sf1 <= 1.12))
  stopifnot(nrow(p) == length(eligible), all(p$image_id == g$image_id[eligible]),
            all(p$object_id == g$object_id[eligible]), all(p$rf_vote >= 0 & p$rf_vote <= 1),
            all(p$lda_class %in% levels(cv$observed)), all(p$rf_class %in% levels(cv$observed)),
            sum(result$predicted_counts$Freq) == 2L * nrow(p),
            sum(result$eligibility$Freq) == nrow(g))
  print(result$cv_scores)
  if (!is.null(validation)) {
    v <- result$validation_predictions
    stopifnot(result$validation_qc$total == 9028L, nrow(v) == 6627L, all(v$zoom == "x40"),
              !anyDuplicated(v$reference_row), all(v$observed %in% levels(cv$observed)))
    check_scores(v, result$validation_scores, result$validation_confusion)
    stopifnot(nrow(result$validation_by_class) == 8L,
              all(subset(result$validation_by_class, method == "rf")$support == c(885, 2553, 870, 2319)))
    print(result$validation_scores)
  }
  stopifnot(all(file.exists(file.path(output, paste0(names(result), ".csv")))))
  message("Historical benchmark checked on ", nrow(p), " eligible target detections.")
}
