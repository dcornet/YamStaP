# Classification diagnostics. The reference class indexes the rows of the matrix.
# All rates here are fractions. A missing denominator gives NA, including a
# missing reference class in the four-class balanced accuracy.
shape_metrics <- function(cm) {
  stopifnot(is.matrix(cm), nrow(cm) > 1L, !is.null(rownames(cm)),
            identical(rownames(cm), colnames(cm)), !anyDuplicated(rownames(cm)),
            all(is.finite(cm)), all(cm >= 0), all(cm == floor(cm)))
  ratio <- function(a, b) a / ifelse(b > 0, b, NA_real_)
  n <- sum(cm)
  tp <- unname(diag(cm))
  support <- unname(rowSums(cm))
  called <- unname(colSums(cm))
  fp <- called - tp
  fn <- support - tp
  tn <- n - tp - fp - fn
  recall <- ratio(tp, support)
  specificity <- ratio(tn, tn + fp)
  by_class <- data.frame(
    class = rownames(cm), support = support, predicted = called,
    tp = tp, fn = fn, fp = fp, tn = tn, recall = recall,
    precision = ratio(tp, called), specificity = specificity,
    f1 = ratio(2 * tp, support + called),
    accuracy_ovr = ratio(tp + tn, n),
    balanced_accuracy_ovr = (recall + specificity) / 2
  )
  overall <- data.frame(n = n, correct = sum(tp), accuracy = ratio(sum(tp), n),
                        balanced_accuracy = mean(recall),
                        macro_f1 = if (any(support == 0)) NA_real_ else mean(by_class$f1))
  list(overall = overall, by_class = by_class)
}

# Save the actual method and its denominator even when no test labels exist.
shape_run <- function(g, model, min_vote, min_margin) {
  forest <- !is.null(model)
  used <- if (forest) attr(model, "shape_features") else
    c("axis_ratio", "triangle_fill", "box_fill", paste0("harmonic_", 3:6))
  if (is.null(used)) used <- shape_features
  assessed <- g$shape_status != "visual_only"
  n <- sum(assessed)
  called <- sum(assessed & !is.na(g$shape_call))
  data.frame(method = unique(g$shape_method), features = paste(used, collapse = "|"),
             ntree = if (forest) model$ntree else NA_integer_,
             mtry = if (forest) model$mtry else NA_integer_,
             min_vote = if (forest) min_vote else NA_real_,
             min_margin = if (forest) min_margin else NA_real_,
             measured = n, eligible = sum(assessed & !is.na(g$shape_candidate)),
             assigned = called, coverage = if (n) called / n else NA_real_,
             labelled_test = sum(g$split == "test" & !is.na(g$shape)))
}

# Require independent annotations. Compare both methods on the very same
# eligible test objects when a forest is available. The 'accepted' subset is
# selective, so always report its denominator and retain the leading-class score.
evaluate_shapes <- function(g) {
  if (!"shape" %in% names(g)) return(list())
  z <- g[g$split == "test" & !is.na(g$shape) & !is.na(g$shape_candidate), , drop = FALSE]
  if (!nrow(z)) return(list())
  classes <- names(shape_colors)
  stopifnot(all(z$shape %in% classes), length(unique(z$shape_method)) == 1L)
  truth <- factor(z$shape, levels = classes)
  methods <- list()
  methods[[z$shape_method[1]]] <- list(candidate = z$shape_candidate, accepted = z$shape_call)
  if (z$shape_method[1] == "forest") {
    screen <- screen_shapes(z)
    methods$geometry <- list(candidate = screen$candidate,
                             accepted = ifelse(screen$stable, screen$candidate, NA_character_))
  }
  rows <- list()
  for (method in names(methods)) {
    for (stage in names(methods[[method]])) {
      pred <- methods[[method]][[stage]]
      stopifnot(all(is.na(pred) | pred %in% classes))
      keep <- !is.na(pred)
      cm <- table(observed = truth[keep], predicted = factor(pred[keep], levels = classes))
      scores <- shape_metrics(cm)
      scores$by_class$eligible <- as.integer(table(truth))
      scores$by_class$coverage <- with(scores$by_class, support / ifelse(eligible > 0, eligible, NA))
      tag <- data.frame(method = method, stage = stage)
      rows[[length(rows) + 1L]] <- list(
        shape_metrics = cbind(tag, eligible = nrow(z), coverage = mean(keep), scores$overall),
        shape_by_class = cbind(tag, scores$by_class),
        shape_confusion = cbind(tag, observed = classes, unclass(cm))
      )
    }
  }
  keys <- names(rows[[1]])
  setNames(lapply(keys, function(key) do.call(rbind, lapply(rows, "[[", key))), keys)
}
