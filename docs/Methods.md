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

[Shape screening](../R/08_ShapeScreening.R) uses the convex envelope after removing elongation by the covariance of the silhouette. It samples 128 radial distances at equal angles. Fourier magnitudes H3 to H6 describe how often a pattern repeats around the outline, independently of image rotation. The triangle and box fill fractions use minimum enclosing shapes.

The central rule tests H3 ≥ 0.070, H3 ≥ 1.25 × H4–6 and triangle fill ≥ 0.67 first, where H4–6 is the Euclidean norm of harmonics 4 to 6. This suggests a triangular outline. A large higher harmonic or a close rectangular fit suggests a polyhedral outline. Remaining contours with minor/major axis ratio ≥ 0.86 are screened as round, the others as ellipsoidal.

The algorithm also tests two neighbouring sets of thresholds. Only three-way agreement yields a provisional `shape_call`. Otherwise the central suggestion remains in `shape_candidate` and `shape_status` is `ambiguous`. Threshold stability is a sensitivity check. No probability or measured biological accuracy is implied.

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

The [random forest](../R/03_ClassifyShapes.R) draws equal numbers per class for each of 500 trees. It uses 13 dimensionless predictors from the mask, including normalised radial variation, axis and radius ratios, SF1, solidity, indentation, triangle and rectangle fill, radial profile variation and four harmonics. Size and acquisition identifiers stay out of the model. The six-feature historical forest remains available through [run_pipeline](../R/pipeline.R).

The forest stores votes by class and the margin over the runner-up. The default `min_vote = 0.60` and `min_margin = 0.20` withhold uncertain assignments. Tune these limits with independent annotations. Votes are fractions of trees. The confusion table uses the leading class on **all eligible labelled test objects**, including low-margin cases. Inspect coverage alongside it. Training predictions do not estimate generalisation. Neither method assigns a class to a flagged contact, SF1 outlier or 40× inspection region.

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
Rscript tests/check.R
Rscript docs/illustrate_objectives.R
Rscript docs/illustrate_clusters.R
Rscript docs/illustrate_shapes.R
Rscript docs/illustrate_capture.R
```

The [registration table](../data/example/registration.csv) was generated by [register_fields.py](../tools/register_fields.py). Only accepted registrations enter [the comparison](../tools/evaluate_pairs.py). Matching requires reciprocal maximum overlap and intersection over union of at least 0.50. Object area differences use 100 × (area at 40× / area at 10× − 1). The stable panel requires consistent identities across all three methods. A separate window comparison includes all complete detections in a fully covered footprint.

The [capture tests](../tests/stress_capture.py) compare each method to its own unmodified control. A failed trial receives zero overlap and no defined change in median area. [Known shapes](../tests/known_shapes.py) and [temporary classifier fixtures](../tests/generate_fixture.R) provide controlled software checks. Only the original project fields appear in the worked example.
