# Calibrated analysis and shape classification

[Return to YamStaP](../README.md) · [Historical analysis](./Archive.md) · [Example files](../out/example/robust/)

## Acquisition and input

For variety comparisons sample 10× fields systematically across the slide. Use 40× to inspect suspect regions and record where they lie in the 10× image. Keep the native files, scale, objective, sample identifiers and field coordinates. Avoid saturated highlights and document focus and lighting changes. Calibrate each objective with a stage micrometer.

| Example objective | Original | Working grid | Use |
|---|---|---|---|
| 10× | 2560 × 1920 at 0.44 µm/px | 2560 × 1920 at 0.44 µm/px | Size and shape comparison |
| 40× | 2560 × 1920 at 0.11 µm/px | 640 × 480 at 0.44 µm/px | Visual inspection and registration checks |

The [example manifest](../data/example/images.csv) specifies the AgroEcoDiv profile. This profile enforces the two original acquisition settings. For the full collection, build a manifest using the original variety corrections. Keep private data under `data/local` and results under `out/local`.

```r
source("R/00_AgroEcoDiv.R")
source("R/07_RobustSegmentation.R")
collection <- "path/to/INRA_Lucienne_AgrocEcoDiv_Amidon"
index <- "out/local/AgroEcoDiv/images.csv"
agroecodiv_manifest(file.path(collection, "pic"), index,
                    corrections = file.path(collection, "data/conformite2.csv"))
archive <- run_robust(index, "out/local/shape_profile", jobs = 3)
archive$comparison_10x
```

For your own series, use a CSV with `image_id`, `file`, `genotype`, `tuber`, `um_per_px` and optional `split`. Supply unique 8-bit RGB or grayscale fields and a native pixel pitch for each file. Relative paths start at the manifest directory. Use a single objective per analysis. The standard profile summarises by tuber and genotype. Run 40× inspection images separately from the quantitative series.

```r
source("R/07_RobustSegmentation.R")
custom <- run_robust("data/local/images_10x.csv", "out/local/custom_10x",
                     profile = "standard", min_area_um2 = 100, prominence_um = 0.65)
```

## From pixels to instances

The [segmenter](../tools/robust_segmentation.py) takes the green band of the amber transmission images. The red background often saturates and blue is dim. For other stains, validate the band choice or provide a grayscale image. Use `dark = FALSE` for light particles on a dark background.

1. Average finer pixels to a target pitch of 0.44 µm. Keep coarser images at their supplied resolution. Estimate incident light by coarse closing and a masked local average.
2. Smooth fractional attenuation at 0.65 µm. Use Otsu's threshold with a noise floor estimated near the background. Opening at 1.7 µm removes narrow projections while preserving internal gaps between grains.
3. Split connected regions by watershed on smoothed distance. The drop between peaks must reach both 0.65 µm and 12% of the smaller peak radius. For reproducible boundary assignment the watershed surface is rounded to 0.001 working pixel.
4. Remove objects touching the image border and those below the exploratory 100 µm² floor. Validate this limit and the separation settings for the intended specimens.

![Historical and calibrated contours on two clusters and a registered region of Florido](../out/example/robust/contours.png)

### Alerts and review

The [quality table](../out/example/robust/quality.csv) separates capture diagnostics (`capture_status`) from the overall `status`, which also includes contacts. The fields `flags`, `clusters_split`, `split_objects`, `possible_merges` and `cluster_objects` describe each alert. A split can lose children at the size or border filter. Counts of original connected regions and retained objects therefore differ.

For each retained object, [shape_geometry.py](../tools/shape_geometry.py) computes solidity as contour area divided by convex hull area. The maximum inward indentation is divided by the equivalent radius. Solidity below 0.92 **and** relative depth above 0.22 trigger `possible_merge`, including on a previously split region. These are review thresholds. A naturally irregular grain can trigger the same warning.

- Use [clusters.csv](../out/example/robust/clusters.csv) to locate suspect contacts, sorted with possible merges first. `parts` counts regions produced before filtering. The `cluster_objects` total counts each alerted object once.
- [review.csv](../out/example/robust/review.csv) separately flags SF1 above 1.12. This list may overlap the cluster list.
- The [16-bit PNG masks](../out/example/robust/masks/) store integer IDs. Zero is background. Look up a region by `image_id` and `object_id`. Coordinates in the CSV refer to the working grid, with (1, 1) at top left. Object IDs are specific to a processing run.
- For area summaries, every nonempty field contributes one median. Check `n_acquired`, `n_empty` and `n_review` before using a summary. Flagged contours remain in the measured area distribution. Compare the full set with inspected contours before biological interpretation.

## Measurements

[EBImage measurements](../R/02_MeasureGranules.R) use working pitch *s* and major and minor axis lengths *a* and *b* of the equivalent ellipse. *A* denotes projected area.

| Descriptor | Calculation | Unit |
|---|---|---|
| Projected area | Number of object pixels × *s*² | µm² |
| Perimeter | EBImage contour length estimate × *s* | µm |
| Minimum, maximum, mean and SD of radius | Distances from the contour centre to its boundary points, scaled by *s* | µm |
| Major and minor axes | *a*, *b* from the second moments | µm |
| Eccentricity | √(1 − (*b* / *a*)²) | 1 |
| Radius ratio | Minimum radius / maximum radius | 1 |
| Axis ratio | *b* / *a* | 1 |
| Shape factor 1 | π*ab* / (4*A*) | 1 |
| Shape factor 2 | π*ab* / 4 − *A* | µm² |

## Provisional shape screen

[Shape screening](../R/08_ShapeScreening.R) first excludes contacts, objects with SF1 above 1.12 and 40× inspection fields. The [example run](../out/example/robust/shape_run.csv) has 380 eligible 10× objects. Of these, 290 pass the agreement check (76.32% of eligible objects, 46.55% of all 623 detections).

### Seven measurements and three threshold settings

The [geometry code](../tools/shape_geometry.py) uses the minor/major axis ratio, the fraction of the minimum enclosing triangle and rectangle filled by the outline, and four Fourier magnitudes. To separate elongation from repeated facets, it normalises the convex envelope by the area covariance and samples its radius at 128 equally spaced angles. H3 through H6 measure how strongly the radius repeats three through six times per turn. Let **H = √(H4² + H5² + H6²)**.

Read each column from top to bottom. The first matching condition gives that column's prediction. The polyhedral rule needs either its harmonic condition or its rectangle condition.

| Class and condition | Lower thresholds | Central | Higher thresholds |
|---|---:|---:|---:|
| Triangular if H3 ≥ 1.25 H and both minima below are met | | | |
| Minimum H3 | 0.062 | 0.070 | 0.078 |
| Minimum triangle fill | 0.66 | 0.67 | 0.68 |
| Polyhedral if H ≥ 0.8 H3 and H reaches this minimum | 0.040 | 0.045 | 0.050 |
| Also polyhedral if rectangle fill reaches this minimum | 0.82 | 0.83 | 0.84 |
| Round if axis ratio reaches this minimum | 0.835 | 0.860 | 0.885 |
| Ellipsoidal | Otherwise | Otherwise | Otherwise |

The central suggestion is `shape_candidate`. Three-way agreement yields a provisional `shape_call`. Otherwise the pipeline leaves the call blank and sets `shape_status` to `ambiguous`. Threshold stability is a sensitivity check. The rules have no fitted weights or class probabilities.

## Supervised classification

Label representative isolated grains in the **10× working masks**. Use one CSV row per point with `image_id`, `x_px`, `y_px` and `shape`. Valid labels are `ellipsoidal`, `polyhedral`, `round` and `triangular`. Use integer coordinates inside the object. Assign each tuber to exactly one of `train`, `test` or `predict` in the image manifest. The model requires all four classes in training. Choose enough independent tubers in every class for evaluation.

```r
source("R/07_RobustSegmentation.R")
fit <- run_robust("data/local/images_10x.csv", "out/local/training",
                  profile = "standard", annotations = "data/local/labels.csv")
fit$confusion
saveRDS(fit$model, "out/local/training/forest.rds")
next_batch <- run_robust("data/local/new_fields.csv", "out/local/predictions",
                         profile = "standard", model = readRDS("out/local/training/forest.rds"))
```

The [balanced random forest](../R/03_ClassifyShapes.R) draws as many observations per class as the minority class contains, with replacement for each of 500 trees. Defaults are seed 2023, three candidate predictors per split (floor of √13) and terminal node size 1. A supplied model retains its own features and tree settings. [shape_run.csv](../out/example/robust/shape_run.csv) lists the method and parameters actually used.

| Inputs | Columns | Meaning |
|---|---|---|
| 7 shared with the geometry screen | `axis_ratio`, `triangle_fill`, `box_fill`, `harmonic_3` through `harmonic_6` | Elongation, enclosure and radial patterns |
| 2 radial ratios | `radius_ratio`, `radius_cv` | Minimum / maximum and standard deviation / mean radius |
| 2 area ratios | `sf1`, `solidity` | Equivalent ellipse / object area and contour / hull area |
| 2 boundary features | `notch_depth`, `radial_cv` | Deepest indentation / equivalent radius and variation in the normalised radial profile |

The winning class must get at least `min_vote = 0.60` of tree votes and exceed the runner-up by at least `min_margin = 0.20`. Votes are fractions of trees. Tune these limits without consulting the final test set. Size, genotype and acquisition metadata stay out of the model.

## Evaluate on labelled tubers

Use a separate output folder for each run. Include every field of a tuber in a single split and keep test annotations independent of the model and the rule thresholds. The example manifest lacks tuber identifiers and expert labels. Use a standard manifest as described above.

- **Rules only.** Set labelled images to `test`, all other images to `predict`, omit the model and pass `annotations`. The pipeline scores the geometry screen without fitting trees.
- **New forest.** Include annotated `train` and `test` tubers. YamStaP evaluates both the forest and the rules on exactly the same eligible test grains.
- **Saved forest.** Supply the saved model, test labels and no training fields. Check that the test tubers were absent from training. The workflow checks the recorded training units when available.

```r
fit$shape_run
fit$shape_metrics
subset(fit$shape_by_class, stage == "candidate",
       select = c(method, class, support, recall, precision, f1, accuracy_ovr))
fit$shape_confusion
```

[The scoring code](../R/10_ShapePerformance.R) writes three tables only when test labels exist. They describe classification on eligible objects. Missed detections and clusters are outside that evaluation. Each grain has equal weight.

| Output | How to read it |
|---|---|
| `shape_metrics.csv` | Accuracy = correct / evaluated. Balanced accuracy = arithmetic mean of four class recalls. Macro F1 = mean class F1. |
| `shape_by_class.csv` | Support, predictions, true and false positives and negatives, recall, precision, specificity, F1, one-vs-rest accuracy and one-vs-rest balanced accuracy. |
| `shape_confusion.csv` | Observed classes in rows, predictions in columns. The original `confusion.csv` remains the forest's leading-class matrix. |

Compare the **candidate** stage on all eligible test objects with the **accepted** stage on the subset retained after uncertainty checks. Coverage is evaluated / eligible at each stage. The accepted score can improve simply because difficult examples are withheld. Always check class support and coverage. Missing denominators yield blank values. Four-class balanced accuracy and macro F1 require all four observed classes.

For one class, recall = TP / (TP + FN), precision = TP / (TP + FP), specificity = TN / (TN + FP), and F1 = 2 TP / (2 TP + FP + FN). One-vs-rest accuracy counts TP and TN over all evaluated cases. Its balanced version averages recall and specificity. These two one-vs-rest measures differ from the four-class balanced accuracy.

## Published model

[Houngbo et al.](https://doi.org/10.1002/jsfa.12861) selected six of 13 predictors by mean decrease in Gini impurity. The corresponding historical columns are `radius_sd_um`, `eccentricity`, `radius_ratio`, `axis_ratio`, `sf1` and `sf2_um2`. The [six-feature R pipeline](../R/pipeline.R) can fit these variables on supplied labels. The fitted publication model and original individual labels are unavailable here. The robust forest uses the 13 dimensionless features listed above.

The article used 96 calibration and 32 validation grains per class. We transcribed [Figure 3B](./validation/houngbo_3b.csv) with reference classes in rows, transposing the original figure. [The calculations](./illustrate_validation.R) give [105/128 correct, 82.03% balanced accuracy and 81.56% macro F1](./validation/houngbo_overall.csv). The text reports 82.81% accuracy. The four reported class recalls agree with the figure. The one-grain discrepancy cannot be resolved from these published aggregates.

[Class scores and denominators](./validation/houngbo_by_class.csv) · [Validation chart](./ShapeValidation.png)

## Legacy shape labels

The [2018 benchmark](../R/09_LegacyShapes.R) keeps the original `allong`, `ovale`, `rond` and `triang` classes. Elongated and oval are distinct in that reference. Neither is a substitute for polyhedral. The historical categories never supply labels for the four-class screen above.

With the original reference available locally, compare linear discriminant analysis and a balanced forest by holding out one variety at a time. The optional second reference checks transfer against observed, intact 40× examples. These higher magnification labels support visual validation only. The model comparison requires the R packages `MASS` and `randomForest`.

```r
source("R/09_LegacyShapes.R")
historical <- run_legacy_shapes("path/to/ShapeLDA.RDS", archive$granules,
                                "out/local/legacy_shapes",
                                validation = "path/to/StarchShape40.csv")
historical$cv_scores
historical$validation_scores
```

The 2018 LDA uses normalised dispersion, minimum/maximum radius ratio and eccentricity. Its balanced forest adds radius coefficient of variation and SF1. The analysis retains 153 of 156 reference rows after removing one missing label and two conflicting records. Each prediction excludes the current historical variety identifier from training, pooling both objectives for the other varieties. The second archive contributes no training data.

| Evaluation | Method | Accuracy | Balanced accuracy | Elongated recall | Oval recall | Round recall | Triangular recall |
|---|---|---:|---:|---:|---:|---:|---:|
| 153 reference grains | LDA | 84.97% | 84.95% | 87.18% | 89.47% | 92.11% | 71.05% |
| 153 reference grains | Forest | 89.54% | 89.54% | 89.74% | 84.21% | 89.47% | 94.74% |
| 20 of those grains at 10× | Both | 85.00% | 84.52% | 5/7 | 5/5 | 5/5 | 2/3 |
| 6,627 additional 40× records | LDA | 65.35% | 63.87% | 54.80% | 62.04% | 65.75% | 72.88% |
| 6,627 additional 40× records | Forest | 61.64% | 66.07% | 72.77% | 55.27% | 77.93% | 58.30% |

The small 10× subset belongs to the first evaluation. The 40× transfer check uses intact observations with one of the four historical labels. The source includes nine pairs with identical measurements and centres, two with conflicting labels. Counts in the table retain these rows. Historical variety names may include unresolved synonyms. Treat this check as evidence about transfer between collections. These scores cannot validate the four current classes. See `cv_by_class.csv` and `validation_by_class.csv` for the detailed denominators.

## Reproducibility

Run these commands from the repository root after installing the [dependencies](../README.md#installation). Python needs the Rscript executable on PATH or the `--rscript` option for the perturbation tests. The R and Python methods receive the same pixels decoded by R in those tests. The production JPEG decoder can differ slightly.

```sh
Rscript run_robust.R
Rscript tools/reference_masks.R
Rscript tools/plot_robust.R
python tools/evaluate_pairs.py --registration data/example/registration.csv --historical out/local/validation/historical --common out/local/validation/common --robust out/example/robust/masks --output out/example/robust/pairs
python tests/stress_capture.py --out out/example/robust/stress
python tests/known_shapes.py
python tests/repeatability.py
Rscript tests/robust.R
Rscript tests/shape_classifier.R
Rscript tests/shape_metrics.R
Rscript docs/illustrate_validation.R
Rscript tests/check.R
Rscript docs/illustrate_objectives.R
Rscript docs/illustrate_clusters.R
Rscript docs/illustrate_shapes.R
Rscript docs/illustrate_capture.R
```

The [registration table](../data/example/registration.csv) was generated by [register_fields.py](../tools/register_fields.py). Only accepted registrations enter [the comparison](../tools/evaluate_pairs.py). Matching requires reciprocal maximum overlap and intersection over union of at least 0.50. Object area differences use 100 × (area at 40× / area at 10× − 1). The stable panel requires consistent identities across all three methods. A separate window comparison includes all complete detections in a fully covered footprint.

The [capture tests](../tests/stress_capture.py) compare each method to its own unmodified control. A failed trial receives zero overlap and no defined change in median area. [Known shapes](../tests/known_shapes.py) and [temporary classifier fixtures](../tests/generate_fixture.R) provide controlled software checks. Only the original project fields appear in the worked example.
