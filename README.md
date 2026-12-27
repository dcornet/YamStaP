# YamStaP · Yam starch granule phenotyping

Measure projected area and screen the shapes of starch granules in yam (*Dioscorea alata* L.) flour. The example uses [12 original microscope images](./data/example/images/) of Belep and Florido from Godet, Guadeloupe.

**Use 10× to compare varieties. Use 40× to check contours, contacts and small granules.** In this collection a 40× photograph covers only one sixteenth of the slide area captured at 10×. Keep the two objectives separate.

![A rectangle in the Florido 10× field locates the same region at 40× with its detected contours and scale bars](./docs/Objectives.png)

[Run the example](#run-the-example) · [Compare at 10×](#compare-varieties) · [Check clusters](#check-clusters) · [Shape algorithms](#classify-shapes) · [Accuracy by class](#classification-performance) · [Test capture conditions](#test-capture-conditions) · [Methods](./docs/Methods.md) · [Historical workflow](./docs/Archive.md)

## Run the example

Open [YamStaP.Rproj](./YamStaP.Rproj) in RStudio. After [installing the dependencies](#installation), run the following from the project root.

```r
source("run_robust.R")
robust_result$comparison_10x
head(robust_result$clusters)
robust_result$shape_run
robust_result$shape_counts
```

The example retains **623 objects at 10×** for comparison and **45 at 40×** for visual checks. A cluster warning is expected. Open the [results directory](./out/example/robust/) or choose a task below.

| Task | Result |
|---|---|
| Compare fields and varieties | [10× comparison](./out/example/robust/comparison_10x.csv) · [Field medians](./out/example/robust/fields.csv) |
| Inspect a suspect contour | [Cluster alerts](./out/example/robust/clusters.csv) · [40× fields](./out/example/robust/visual_checks_40x.csv) · [Label maps](./out/example/robust/masks/) |
| Look up a measurement | [Individual granules](./out/example/robust/granules.csv) · [Descriptor definitions](./docs/Methods.md#measurements) |
| Check shape coverage | [Counts by field](./out/example/robust/shape_counts.csv) · [Contour descriptors](./out/example/robust/contours.csv) |
| Audit image quality | [Exposure, focus and contacts](./out/example/robust/quality.csv) · [Irregular silhouettes](./out/example/robust/review.csv) |

## Compare varieties

Use the same objective, calibration, drying conditions and sampling plan across varieties. Each field contributes one median, so a crowded field has the same weight as a sparse one.

![Six 10× fields showing the 10th to 90th percentiles, interquartile ranges and medians for Belep and Florido](./docs/Compare10x.png)

| Godet, 60 °C | Fields | Measured objects | Median of field medians |
|---|---:|---:|---:|
| Belep | 3 | 275 | 838.3 µm² |
| Florido | 3 | 348 | 705.6 µm² |

These descriptive summaries include flagged objects. Inspect the alerts before interpreting differences. The archive identifies microscope fields without independent tuber IDs.

**Why check the same part of the slide?** Florido's third 10× field has a median of 721.35 µm². Restrict its mask to the footprint of the first 40× image and the median becomes **542.47 µm²**. The corresponding 40× median is **543.44 µm²**. The two windows contain 12 complete objects each. [Inspect the window calculations](./out/example/robust/pairs/fields.csv) and [individual matches](./out/example/robust/pairs/pairs.csv). Match fields by registration, never by field number alone.

## Check clusters

![Three Belep examples show a single grain, two separated regions and a possible residual merge at the same scale](./docs/Clusters.png)

The [segmentation routine](./tools/robust_segmentation.py) looks for a constriction between adjacent peaks. An alert appears in the console, the field quality table and the object list.

| Alert | What to check at 40× |
|---|---|
| `split` | The algorithm divided one connected region. Check whether each boundary separates distinct grains. |
| `possible_merge` | A deep indentation and low solidity suggest two grains may still be joined. |
| `split\|possible_merge` | One of the separated pieces still has a suspicious outline. |

Find the image and `object_id` in [clusters.csv](./out/example/robust/clusters.csv). Objects from the same connected region share a `component_id` within the image. A warning keeps the area measurement and withholds the shape. If a matching 40× view is unavailable, leave the case unresolved.

## Classify shapes

**The bundled example uses geometric rules.** Check [shape_run.csv](./out/example/robust/shape_run.csv) for the method, inputs, settings and number of labelled test objects in your run. The Godet images have no reference shape labels, so their classification accuracy and balanced accuracy are **unknown**.

![Four real isolated 10× granules with contours, object IDs, measured areas and provisional shape labels](./docs/Shapes.png)

| Which analysis? | Algorithm and inputs | How a shape is assigned |
|---|---|---|
| `run_robust.R` on the example | [Geometric rules](./R/08_ShapeScreening.R) on seven measurements | Test for a triangular outline, then facets, then separate round from ellipsoidal. All three threshold settings must agree. |
| `run_robust()` with labelled training tubers | [Balanced random forest](./R/03_ClassifyShapes.R) on 13 dimensionless measurements | By default, 500 trees, 3 predictors per split and equal samples per class. Require at least 60% of votes and a lead of at least 20 percentage points. |
| [Houngbo et al.](https://doi.org/10.1002/jsfa.12861) | Published random forest on six selected descriptors | The paper supplies the validation counts below. The fitted forest is unavailable in this repository. |

**Which measurements matter?** The rules use the minor/major axis ratio, triangle and rectangle fill fractions and four radial harmonics (H3–H6) that detect repeated features around the outline. The supervised forest adds the radius ratio, radius coefficient of variation, SF1, solidity, indentation depth and variation in the normalised radial profile. [See the exact thresholds and predictor definitions](./docs/Methods.md#provisional-shape-screen).

**Coverage at 10×** is 290/623 (46.55%). The screen proposes 194 ellipsoidal, 60 triangular, 24 polyhedral and 12 round shapes. It withholds 243 contacts and 90 ambiguous cases. [Counts by field](./out/example/robust/shape_counts.csv) show where coverage is lowest.

## Classification performance

### Published validation

[Houngbo et al., Fig. 3B](https://doi.org/10.1002/jsfa.12861) evaluated 128 granules after calibration on 384. The authors selected **six predictors** by Gini importance from 13 measurements. They used radius standard deviation, eccentricity, minimum/maximum radius ratio, minor/major axis ratio and shape factors SF1 and SF2.

**Accuracy and balanced accuracy both equal 82.03%** from the figure. Each class contributes 32 reference grains. The article text reports 82.81%, one additional correct prediction. The matrix and the four published class recalls agree on 105/128. These scores apply only to the published model.

![Recalculated validation matrix of the published random forest showing 105 correct classifications and the lowest recall for polyhedral grains](./docs/ShapeValidation.png)

| Reference class | Correct | Class recall | Precision | F1 | One-vs-rest accuracy |
|---|---:|---:|---:|---:|---:|
| Ellipsoidal | 30/32 | 93.75% | 78.95% | 85.71% | 92.19% |
| Polyhedral | 20/32 | 62.50% | 76.92% | 68.97% | 85.94% |
| Round | 31/32 | 96.88% | 93.94% | 95.38% | 97.66% |
| Triangular | 24/32 | 75.00% | 77.42% | 76.19% | 88.28% |

**Class recall** answers “Of the grains of this shape, how many were recognised?” Balanced accuracy is the mean of the four recalls. One-vs-rest accuracy also counts correct exclusions. For instance, the forest recognised 20 of 32 polyhedral grains and correctly excluded 90 of 96 others. [Source counts](./docs/validation/houngbo_3b.csv) · [All scores](./docs/validation/houngbo_by_class.csv) · [Recalculate](./docs/illustrate_validation.R)

### Evaluate your own run

Supply independent `test` tubers with expert labels. Test labels alone evaluate the geometric rules. Adding labelled `train` tubers fits the forest and evaluates both methods on the same test grains. Read `shape_metrics.csv` for overall scores, `shape_by_class.csv` for class results and `shape_confusion.csv` for errors. Each report separates the leading prediction on every eligible test grain from the subset retained after uncertainty checks.

[Evaluation instructions](./docs/Methods.md#evaluate-on-labelled-tubers) · [Separate 2018 benchmark with different shape classes](./docs/Methods.md#legacy-shape-labels)

## Test capture conditions

Local background correction compensates for uneven light. Both objectives use a working pitch of 0.44 µm per pixel. The example below adds a lateral brightness gradient to one original image to test the segmentation.

![Florido micrograph, imposed gradient, illumination estimate, corrected signal and segmentation masks from the two methods](./docs/Lighting.png)

Ten digital changes per image give 120 trials. Each result is compared with the same method on the unmodified field. These tests quantify repeatability. Expert contours are still needed to measure absolute accuracy.

![Mask overlap across ten exposure, noise, colour, blur and combined perturbations on real example fields](./docs/Stability.png)

The new profile completed all 120 trials. The 90th percentile of the absolute change in median area fell from 17.76% to 3.39%. Gamma changes and overexposure remain difficult. Avoid clipping the green channel when acquiring images. [Reproduce the tests](./docs/Methods.md#reproducibility).

## Installation

Install the R dependencies from RStudio.

```r
install.packages(c("BiocManager", "jpeg", "png", "randomForest"))
BiocManager::install("EBImage")
```

In a Python environment, run the following command from the project root.

```sh
python -m pip install -r requirements-robust.txt
```

If RStudio uses a different interpreter, set `Sys.setenv(YAMSTAP_PYTHON = "/path/to/python")` before running the example. See [the methods guide](./docs/Methods.md) for your own images, local archives, annotations and checks. To reproduce the earlier 590-object example, use the [historical R workflow](./docs/Archive.md).

## Citation and data access

The historical workflow follows the approach of Houngbo and colleagues. The calibrated segmentation, cluster alerts and provisional shape screen are later additions to YamStaP. The 12 example fields come from AgroEcoDiv. Their correspondence to individual observations in the paper has not been established.

Houngbo, M. E., Desfontaines, L., Irep, J.-L., Dibi, K. E. B., Couchy, M., Otegbayo, B. O. & Cornet, D. (2024). [Starch granule size and shape characterization of yam (*Dioscorea alata* L.) flour using automated image analysis](https://doi.org/10.1002/jsfa.12861). *Journal of the Science of Food and Agriculture*, **104**(8), 4680–4688. First published online on 2 August 2023.

The original micrographs included here come from the AgroEcoDiv project archive. The article directs requests for the study data to the corresponding author, Denis Cornet. The [publisher's page](https://scijournals.onlinelibrary.wiley.com/doi/10.1002/jsfa.12861) links to the supporting information. See [CITATION.cff](./CITATION.cff) for citation metadata.

Companion projects include [YamGroP](https://github.com/dcornet/YamGroP) and [YamSCoP](https://github.com/dcornet/YamSCoP).
