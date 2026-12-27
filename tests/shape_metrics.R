# Tests of metric definitions, missing classes, abstentions and test-only labels.
source("R/07_RobustSegmentation.R")
local({
  cm <- as.matrix(read.csv("docs/validation/houngbo_3b.csv", row.names = 1))
  s <- shape_metrics(cm)
  stopifnot(s$overall$correct == 105, s$overall$accuracy == 105/128,
            s$overall$balanced_accuracy == 105/128, all(s$by_class$support == 32),
            all(s$by_class$recall == c(30, 20, 31, 24)/32),
            all(s$by_class$accuracy_ovr == c(118, 110, 125, 113)/128))
  # A majority-only classifier gets high raw accuracy on skewed labels.
  cm[] <- 0L
  cm[, 1] <- c(97, 1, 1, 1)
  s <- shape_metrics(cm)
  stopifnot(s$overall$accuracy == 0.97, s$overall$balanced_accuracy == 0.25,
            is.na(s$by_class$precision[2]), s$by_class$recall[2] == 0)
  cm[4, 1] <- 0L
  stopifnot(is.na(shape_metrics(cm)$overall$balanced_accuracy))
  cm[] <- 0L
  stopifnot(is.na(shape_metrics(cm)$overall$accuracy))

  # A withheld grain must not silently inflate the score for all candidates.
  classes <- names(shape_colors)
  d <- data.frame(shape_method = "geometry", split = c(rep("test", 4), "train", "predict"),
                  shape = c(classes, "round", NA_character_),
                  shape_candidate = c(classes[1:3], "round", "round", "round"),
                  shape_call = c(classes[1:3], NA_character_, "round", "round"))
  z <- evaluate_shapes(d)
  stopifnot(all(z$shape_metrics$n == c(4, 3)),
            all(z$shape_metrics$accuracy == c(.75, 1)),
            identical(z$shape_metrics$balanced_accuracy, c(.75, NA_real_)),
            all(z$shape_metrics$coverage == c(1, .75)),
            all(z$shape_by_class$coverage == c(rep(1, 7), 0)))
  d$shape_call <- NA_character_
  empty <- evaluate_shapes(d)
  stopifnot(empty$shape_metrics$n[2] == 0, is.na(empty$shape_metrics$accuracy[2]))
  d$split <- "train"
  stopifnot(length(evaluate_shapes(d)) == 0L)
  message("Shape metric checks passed.")
})
