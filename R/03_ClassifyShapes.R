# 03. Classify granules from six shape descriptors
# Usage: fit <- classify_granules(granules)
# Input: object measurements with shape annotations and train/test/predict split.
# Output: fitted forest, per-object predictions and held-out confusion matrix.

shape_colors <- c(ellipsoidal = "#24738C", polyhedral = "#AF5429",
                  round = "#338064", triangular = "#7551A4")
shape_features <- c("radius_sd_um", "eccentricity", "radius_ratio",
                    "axis_ratio", "sf1", "sf2_um2")

classify_granules <- function(granules, model = NULL, seed = 2023L, ntree = 500L) {
  if (!requireNamespace("randomForest", quietly = TRUE))
    stop("Install randomForest to classify shapes.")
  classes <- names(shape_colors)
  x <- granules[, shape_features, drop = FALSE]
  if (any(!is.finite(as.matrix(x)))) stop("Non-finite shape measurements.")
  known <- !is.na(granules$shape)
  train <- known & granules$split == "train"
  test <- known & granules$split == "test"
  if (any(!granules$shape[known] %in% classes)) stop("Unrecognized shape class.")
  set.seed(seed)
  if (is.null(model)) {
    if (!all(classes %in% granules$shape[train]))
      stop("Training annotations must cover all four shapes.")
    model <- randomForest::randomForest(
      x = x[train, , drop = FALSE],
      y = factor(granules$shape[train], levels = classes), ntree = ntree
    )
  }
  # In-sample predictions are useful for overlays, never for estimating accuracy.
  votes <- predict(model, x, type = "prob")
  if (!setequal(colnames(votes), classes)) stop("The model must predict the four shapes.")
  granules$predicted <- colnames(votes)[max.col(votes, ties.method = "first")]
  granules$vote_fraction <- apply(votes, 1, max)
  confusion <- NULL
  if (any(test)) {
    confusion <- table(observed = factor(granules$shape[test], levels = classes),
                       predicted = factor(granules$predicted[test], levels = classes))
  }
  list(granules = granules, model = model, confusion = confusion)
}
