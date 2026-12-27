# Integration checks on isolated temporary shapes and labelled, independent tubers.
source("tests/generate_fixture.R")
source("R/07_RobustSegmentation.R")
local({
  root <- tempfile("label_tests")
  generate_fixture(root)
  manifest <- file.path(root, "images.csv")
  write.csv(transform(read.csv(manifest), objective = "x10"), manifest, row.names = FALSE)
  annotations <- file.path(root, "labels.csv")
  dest <- file.path(root, "robust")
  fit <- run_robust(manifest, dest, profile = "standard", annotations = annotations, ntree = 150L)
  g <- fit$granules
  cm <- fit$confusion
  stopifnot(nrow(g) == 512, sum(cm[-1]) == 128, all(g$cluster_alert == "none"),
            all(g$shape_status %in% c("predicted", "ambiguous")),
            length(attr(fit$model, "shape_features")) == 13L,
            all(abs(rowSums(g[paste0("vote_", names(shape_colors))]) - 1) < 1e-8))
  print(cm)
  stopifnot(fit$shape_run$method == "forest", fit$shape_run$ntree == 150L,
            fit$shape_run$mtry == 3, fit$shape_run$labelled_test == 128L,
            nrow(fit$shape_metrics) == 4L, nrow(fit$shape_by_class) == 16L,
            all(fit$shape_metrics$eligible == 128L),
            all(file.exists(file.path(dest, paste0(c("shape_metrics", "shape_by_class",
                                                      "shape_confusion"), ".csv")))))
  raw <- subset(fit$shape_metrics, method == "forest" & stage == "candidate")
  stopifnot(raw$correct == sum(diag(as.matrix(cm[-1]))), raw$n == 128)
  p <- fit$phenotypes
  stopifnot(all(p$shape_method == "forest"), sum(p$n_units) == 8,
            sum(p$n_granules[p$split == "test"]) == 128,
            sum(p$n_granules[p$split == "train"]) == 384,
            sum(p$n_assigned) == sum(!is.na(g$shape_call)))
  # With test labels only the rules can be checked without fitting any trees.
  index <- read.csv(manifest)
  index$split[index$split == "train"] <- "predict"
  write.csv(index, manifest, row.names = FALSE)
  points <- read.csv(annotations)
  points <- points[points$image_id %in% index$image_id[index$split == "test"], ]
  write.csv(points, annotations, row.names = FALSE)
  rules <- suppressWarnings(measure_robust(manifest, dest, profile = "standard",
                                           annotations = annotations))
  stopifnot(is.null(rules$model), rules$shape_run$method == "geometry",
            identical(rules$shape_metrics$correct,
                      subset(fit$shape_metrics, method == "geometry")$correct))
  # Held-out labels cannot enter training. Also check saved-model inference.
  g$shape[g$split == "test"] <- "round"
  z <- classify_granules(g, seed = 2023L, ntree = 150L, features = contour_features, balanced = TRUE)
  stopifnot(identical(z$model$forest, fit$model$forest))
  f <- g[g$split == "test", ]
  reused <- assign_shapes(f, model = fit$model)
  stopifnot(identical(f$shape_candidate, reused$granules$shape_candidate))
  leaked <- g[g$split == "train", ]
  leaked$split <- "test"
  stopifnot(inherits(try(classify_granules(leaked, fit$model), silent = TRUE), "try-error"))
  # The geometry screen is independent of size and scale.
  rule <- screen_shapes(g)
  rule2 <- screen_shapes(transform(g, area_um2 = 4*area_um2, radius_mean_um = 2*radius_mean_um))
  stopifnot(identical(rule, rule2), setequal(rule$candidate, names(shape_colors)))
  message("Shape classifier tests passed.")
})
