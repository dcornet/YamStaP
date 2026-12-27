# Integration checks on isolated temporary shapes and labelled, independent tubers.
source("tests/generate_fixture.R")
source("R/07_RobustSegmentation.R")
local({
  root <- tempfile("label_tests")
  generate_fixture(root)
  manifest <- file.path(root, "images.csv")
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
