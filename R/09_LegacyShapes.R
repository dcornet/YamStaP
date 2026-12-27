# Benchmark the four historical annotations in ShapeLDA.RDS.
# These labels have their own vocabulary. They do not validate the four
# Houngbo classes. The target images have no reference labels in this test.
#
# source("R/09_LegacyShapes.R")
# run_legacy_shapes("path/to/ShapeLDA.RDS", read.csv("out/example/robust/granules.csv"),
#                   "out/local/legacy_shapes", validation = "path/to/StarchShape40.csv")

run_legacy_shapes <- function(reference, granules, output_dir = "out/local/legacy_shapes",
                              validation = NULL) {
  if (!requireNamespace("MASS", quietly = TRUE) ||
      !requireNamespace("randomForest", quietly = TRUE))
    stop("Install MASS and randomForest for the historical shape benchmark.")
  if (is.character(reference) && length(reference) == 1L) reference <- readRDS(reference)
  require_columns <- function(x, columns) {
    missing <- setdiff(columns, names(x))
    if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
  }
  require_columns(reference, c("Shape", "Var", "Zoom", "ND", "AR", "m.eccentricity",
                               "s.radius.mean", "s.radius.sd", "m.majoraxis", "s.area"))
  require_columns(granules, c("image_id", "object_id", "genotype", "objective",
                              "cluster_alert", "sf1", "area_um2", "radius_mean_um",
                              "radius_sd_um", "radius_ratio", "eccentricity"))
  classes <- c("allong", "ovale", "rond", "triang")
  lda_features <- c("ND", "AR", "EE")
  rf_features <- c(lda_features, "radius_cv", "sf1")
  # Retain the archived normalized dispersion (ND) and min/max radius ratio
  # (AR). The target estimates ND from segmented area rather than the legacy
  # smoothed area. The axis ratio is already determined by eccentricity (EE).
  x <- with(reference, data.frame(
    ND = ND, AR = AR, EE = m.eccentricity,
    radius_cv = s.radius.sd / s.radius.mean,
    sf1 = pi / 4 * m.majoraxis^2 * sqrt(1 - m.eccentricity^2) / s.area
  ))
  target <- with(granules, data.frame(
    ND = 2 - sqrt(area_um2 / pi) / radius_mean_um, AR = radius_ratio,
    EE = eccentricity, radius_cv = radius_sd_um / radius_mean_um, sf1 = sf1
  ))
  finite <- function(z) rowSums(!is.finite(as.matrix(z))) == 0L
  # Apply the same aliases as the historical StarchStat analysis before
  # splitting. In particular H4X105 and TiViolet occur under both names.
  variety <- function(v) {
    aliases <- c(INRA = "INRA15", TIBLEU = "LACBLEU", H4X105 = "TIVIOLET",
                 H4X431 = "DOU", H4X242 = "ROUJOL", H4X274 = "MARCHANDE",
                 CT133 = "PTRIS", CT138 = "TAGABE", CT143 = "MANLANKON",
                 CT148 = "TOUFITETEA", CT177 = "PETER", CT198 = "NOULELCAE",
                 CT202 = "NUREANGDAN")
    v <- toupper(trimws(as.character(v)))
    known <- v %in% names(aliases)
    v[known] <- aliases[v[known]]
    v
  }
  group <- variety(reference$Var)
  observed <- trimws(as.character(reference$Shape))
  if (any(!is.na(observed) & nzchar(observed) & !observed %in% classes))
    stop("Expected the historical allong, ovale, rond and triang labels.")
  valid <- observed %in% classes & !is.na(group) & nzchar(group) & finite(x)
  # Ignore unlabelled copies before checking for conflicting annotations.
  # Only identical records apart from Shape are considered duplicates.
  rows <- which(valid)
  exact <- duplicated(reference[rows, , drop = FALSE])
  rows <- rows[!exact]
  key <- reference[rows, setdiff(names(reference), "Shape"), drop = FALSE]
  conflict <- duplicated(key) | duplicated(key, fromLast = TRUE)
  keep <- rows[!conflict]
  reference_qc <- data.frame(total = nrow(reference), invalid = sum(!valid),
                             duplicates = sum(exact), conflicting = sum(conflict),
                             retained = length(keep))
  x <- x[keep, , drop = FALSE]
  y <- factor(observed[keep], levels = classes)
  group <- group[keep]
  if (length(unique(group)) < 2L || any(colSums(table(group, y) > 0) < 2L))
    stop("Each historical label needs at least two distinct varieties.")

  # Keep the caller's random state unchanged.
  saved_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit(if (is.null(saved_seed)) rm(".Random.seed", envir = .GlobalEnv)
          else assign(".Random.seed", saved_seed, envir = .GlobalEnv))
  set.seed(2018L)
  fit <- function(i) {
    labels <- y[i]
    list(
      lda = MASS::lda(x = x[i, lda_features], grouping = labels),
      rf = randomForest::randomForest(x = x[i, rf_features], y = labels,
                                      sampsize = rep(min(table(labels)), length(classes)),
                                      ntree = 500L)
    )
  }
  predict_both <- function(models, newdata) {
    lda <- predict(models$lda, newdata[, lda_features, drop = FALSE])
    rf <- predict(models$rf, newdata[, rf_features, drop = FALSE], type = "prob")
    data.frame(lda_class = as.character(lda$class), lda_posterior = apply(lda$posterior, 1, max),
               rf_class = colnames(rf)[max.col(rf, ties.method = "first")],
               rf_vote = apply(rf, 1, max), row.names = NULL)
  }
  # Hold out all crops of a variety together, including both magnifications.
  # An optional second archive contributes no observations to training.
  grouped_predictions <- function(features, groups, labels, zoom, source_rows) {
    do.call(rbind, lapply(unique(groups), function(v) {
      test <- which(groups == v)
      p <- predict_both(fit(which(group != v)), features[test, , drop = FALSE])
      data.frame(reference_row = source_rows[test], variety = v, zoom = zoom[test],
                 observed = labels[test], p)
    }))
  }
  cv <- grouped_predictions(x, group, y, reference$Zoom[keep], keep)
  metrics <- function(method, zoom, data = cv) {
    sub <- if (zoom == "all") data else data[data$zoom == zoom, , drop = FALSE]
    tab <- confusion_table(method, sub)
    data.frame(method = method, zoom = zoom, n = sum(tab), varieties = length(unique(sub$variety)),
               correct = sum(diag(tab)), accuracy = sum(diag(tab)) / sum(tab),
               balanced_accuracy = mean(diag(tab) / rowSums(tab), na.rm = TRUE),
               macro_f1 = mean(2 * diag(tab) / (rowSums(tab) + colSums(tab)), na.rm = TRUE))
  }
  confusion_table <- function(method, data) {
    pred <- factor(data[[paste0(method, "_class")]], levels = classes)
    table(observed = data$observed, predicted = pred)
  }
  methods <- c("lda", "rf")
  scores <- do.call(rbind, lapply(methods, function(m)
    do.call(rbind, lapply(c("all", sort(unique(as.character(cv$zoom)))), function(z)
      metrics(m, z)))))
  confusion <- function(data) do.call(rbind, lapply(methods, function(m)
    data.frame(method = m, as.data.frame(confusion_table(m, data)))))

  # Only transfer to isolated, plausible 10x detections. Summarize exclusions
  # separately so users can check the denominator of the predicted fractions.
  reason <- with(granules, ifelse(!objective %in% "x10", "other_objective",
    ifelse(!cluster_alert %in% "none", "cluster",
      ifelse(!finite(target), "nonfinite", ifelse(sf1 > 1.12, "high_sf1", "eligible")))))
  eligibility <- as.data.frame(table(genotype = granules$genotype, reason = reason))
  eligible <- which(reason == "eligible")
  if (!length(eligible)) stop("No eligible 10x detections.")
  models <- fit(seq_along(y))
  z <- target[eligible, , drop = FALSE]
  # A marginal range check describes extrapolation. It does not certify that
  # a detection is represented by the joint distribution of the reference.
  outside <- vapply(names(x), function(f)
    z[[f]] < min(x[[f]]) | z[[f]] > max(x[[f]]), logical(nrow(z)))
  predictions <- data.frame(granules[eligible, c("image_id", "object_id", "genotype")],
                            predict_both(models, z),
                            outside_range = rowSums(matrix(outside, nrow = nrow(z))) > 0L)
  counts <- do.call(rbind, lapply(methods, function(m) {
    pred <- factor(predictions[[paste0(m, "_class")]], levels = classes)
    tab <- table(genotype = predictions$genotype, shape = pred)
    data.frame(method = m, as.data.frame(tab), fraction = as.vector(prop.table(tab, 1)))
  }))
  results <- list(reference_qc = reference_qc, cv_scores = scores, cv_confusion = confusion(cv),
                  cv_predictions = cv, eligibility = eligibility, predictions = predictions,
                  predicted_counts = counts)
  if (!is.null(validation)) {
    if (is.character(validation) && length(validation) == 1L)
      validation <- read.csv(validation, sep = ";", stringsAsFactors = FALSE)
    require_columns(validation, c("ShapeObs", "Var", "Zoom", "Degrad", "ND", "AR", "EE",
                                  "s.radius.sd", "s.radius.mean", "m.majoraxis", "Area"))
    # StarchShape40 stores m.majoraxis in micrometres, Area in square
    # micrometres and s.area in pixels. Never use the archive's ShapePred.
    ext <- with(validation, data.frame(
      ND = ND, AR = AR, EE = EE, radius_cv = s.radius.sd / s.radius.mean,
      sf1 = pi / 4 * m.majoraxis^2 * sqrt(1 - EE^2) / Area
    ))
    groups <- variety(validation$Var)
    truth <- factor(tolower(trimws(validation$ShapeObs)), levels = classes)
    four <- !is.na(truth) & validation$Zoom %in% "x40"
    intact <- toupper(trimws(validation$Degrad)) %in% "N"
    selected <- which(four & intact & finite(ext) & !is.na(groups) & nzchar(groups))
    if (!length(selected)) stop("No intact labelled 40x observations for validation.")
    # randomForest prediction can consume RNG draws even for vote fractions.
    # Keep the validation independent of how many target detections were scored.
    set.seed(2019L)
    check <- grouped_predictions(ext[selected, , drop = FALSE], groups[selected],
                                 truth[selected], validation$Zoom[selected], selected)
    results$validation_qc <- data.frame(total = nrow(validation), four_classes = sum(four),
                                         intact = sum(four & intact), retained = length(selected))
    results$validation_scores <- do.call(rbind, lapply(methods, metrics, zoom = "x40", data = check))
    results$validation_confusion <- confusion(check)
    results$validation_predictions <- check
  }
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  for (name in names(results))
    write.csv(results[[name]], file.path(output_dir, paste0(name, ".csv")), row.names = FALSE)
  invisible(results)
}
