# YamStaP · Yam starch granule phenotyping

Turn calibrated micrographs of yam (*Dioscorea alata* L.) flour into a [table of phenotypes](./out/example/robust/phenotypes.csv). YamStaP measures projected area, axes and elongation, flags touching grains and reports how many contours receive a shape label.

**Use 10× for comparisons and 40× for visual checks.** The calibrated pipeline corrects uneven illumination, separates touching grains and filters by physical size. For shape classification, [train and test a balanced random forest](#classification-performance) on expert labels. You can run the full measurement workflow without labels. In that case, geometric rules provide provisional shapes.

![A 10× crop from Florido field 3, its nine segmented regions and the 912 µm² granule numbered 113 with both axes of its equivalent ellipse](./docs/Phenotyping.png)

[Run the example](#run-the-example) · [Analyse your images](#analyse-your-images) · [Classify shapes](#classify-shapes) · [Assess accuracy](#classification-performance) · [Check clusters](#check-clusters) · [Methods](./docs/Methods.md)

## Run the example

Open [YamStaP.Rproj](./YamStaP.Rproj) in RStudio. After [installation](#installation), run this from the project root.

```r
source("run_example.R")
example_result$phenotypes
example_result$shape_run
head(example_result$clusters)
```

The [example](./run_example.R) uses [12 original Godet micrographs](./data/example/images/) and the [current pipeline](./R/07_RobustSegmentation.R). From a terminal, use `Rscript run_robust.R`. A cluster warning is expected.

### Read the phenotypes

| Godet, 60 °C | 10× fields | Objects | Median area | Axis ratio | Cluster flags | Shapes assigned | Coverage |
|---|---:|---:|---:|---:|---:|---:|---:|
| Belep | 3 | 275 | 838.3 µm² | 0.750 | 74 | 152 | 55.27% |
| Florido | 3 | 348 | 705.6 µm² | 0.678 | 169 | 138 | 39.66% |

Each field contributes one median per size trait. The axis ratio is minor / major axis. A smaller value indicates greater elongation. These fields lack independent tuber IDs, so the table describes this sample. **Florido has more flagged contacts and lower shape coverage.** Check those contours before interpreting differences in class frequencies.

![Six 10× fields with area distributions, interquartile ranges and medians for Belep and Florido](./docs/Compare10x.png)

| What to inspect | Example outputs |
|---|---|
| Size, shape frequencies and denominators | [Phenotypes](./out/example/robust/phenotypes.csv) · [Field medians](./out/example/robust/fields.csv) · [Shape counts](./out/example/robust/shape_counts.csv) |
| The contour and measurements of a grain | [Label maps](./out/example/robust/masks/) · [Individual granules](./out/example/robust/granules.csv) · [Descriptor definitions](./docs/Methods.md#measurements) |
| Cases that need review | [Capture quality](./out/example/robust/quality.csv) · [Cluster alerts](./out/example/robust/clusters.csv) · [Irregular outlines](./out/example/robust/review.csv) · [40× fields](./out/example/robust/visual_checks_40x.csv) |

## Analyse your images

1. Calibrate each objective with a stage micrometer. Sample several 10× fields per tuber using the same slide preparation, drying conditions and sampling design across varieties.
2. Create a UTF-8 file named `data/local/images.csv` with one row per image. The following rows illustrate the **format**. Replace the paths, identifiers and pixel sizes with your own.

```csv
image_id,file,genotype,tuber,objective,um_per_px,split
F01,images/F01.jpeg,Florido,T01,x10,0.44,predict
F02,images/F02.jpeg,Florido,T01,x10,0.44,predict
F03,images/F03.jpeg,Florido,T01,x40,0.11,predict
```

3. Run the standard profile from the repository root. File paths in the CSV are relative to the CSV itself.

```r
source("R/07_RobustSegmentation.R")
batch <- run_robust("data/local/images.csv", "out/local/batch", profile = "standard")
batch$tubers
batch$phenotypes
```

The equivalent command is `Rscript run_robust.R data/local/images.csv out/local/batch standard`. Use a fresh results directory for each run.

**What enters a phenotype?** YamStaP pools 10× measurements within each tuber, then gives each tuber equal weight in the genotype summary. `phenotypes.csv` includes the number of contributing tubers, area, axes, eccentricity, coverage and the four class percentages. A tuber with no shape calls contributes to size if it has measurements. [See the denominators and grouping rules](./docs/Methods.md#phenotype-tables).

## Classify shapes

The four classes are **ellipsoidal, polyhedral, round and triangular**. Both methods set aside 40× images, cluster alerts and irregular contours. [shape_run.csv](./out/example/robust/shape_run.csv) records the method and parameters actually used.

| Available data | Algorithm | Decision |
|---|---|---|
| Labelled training tubers or a fitted model | [Balanced random forest](./docs/Methods.md#supervised-classification) trained on 13 dimensionless descriptors | By default, 500 trees, 3 predictors per split and equal samples per class. Retain the winning class with at least 60% of votes and a lead of at least 20 percentage points. |
| No model or training labels, as in the example | [Geometric rules](./docs/Methods.md#provisional-shape-screen) on 7 descriptors | Test for triangular and faceted outlines, then separate round from ellipsoidal. A provisional call requires agreement across three threshold settings. |

**Inputs.** Both methods use the axis ratio, triangle and rectangle fill fractions and four radial harmonics (H3–H6). The forest adds the radius ratio, radius coefficient of variation, SF1, solidity, relative indentation depth and variation in the normalised radial profile. Training excludes area, variety and magnification.

![Four original 10× grains with their outlines, areas, object IDs and provisional shapes](./docs/Shapes.png)

The example has **290 provisional labels among 623 objects at 10×** (46.55% coverage). The rules propose 194 ellipsoidal, 60 triangular, 24 polyhedral and 12 round shapes. They withhold 243 flagged contacts and 90 ambiguous cases. The other 45 objects at 40× are reserved for inspection.

## Classification performance

The example has no expert labels. **Accuracy and balanced accuracy are unknown for the current methods on these fields.** No fitted forest is bundled. To choose a method for your material, evaluate both on the same independent tubers.

1. [Prepare a blank sheet of annotation points](./docs/Methods.md#prepare-expert-labels) from the masks. Have an expert label isolated grains, including difficult cases.
2. Assign whole tubers to `train` or `test` in the manifest. Include all four classes in each set. Keep new, unlabelled tubers in `predict`.
3. Fit the forest and evaluate it alongside the geometric rules.

```r
source("R/07_RobustSegmentation.R")
fit <- run_robust("data/local/images.csv", "out/local/training",
                  profile = "standard", annotations = "data/local/labels.csv")
fit$shape_metrics
fit$shape_by_class
fit$shape_confusion
```

| Report | What to compare |
|---|---|
| `shape_metrics.csv` | Accuracy, **balanced accuracy** (mean recall of the four classes), macro F1 and coverage |
| `shape_by_class.csv` | Number of reference grains, recall, precision, F1 and one-vs-rest accuracy for each class |
| `shape_confusion.csv` | Which classes are confused, with reference classes in rows and predictions in columns |

Compare `candidate` on all eligible test grains first. Then compare `accepted` and its coverage. Rejecting hard cases can raise the accepted score. [Evaluation and model reuse](./docs/Methods.md#evaluate-on-labelled-tubers)

## Check clusters

![Three Belep examples show a single grain, two separated regions and a possible residual merge at the same scale](./docs/Clusters.png)

The [segmentation routine](./tools/robust_segmentation.py) looks for a constriction between adjacent peaks. An alert appears in the console, the field quality table and the object list.

| Alert | What to check at 40× |
|---|---|
| `split` | The algorithm divided one connected region. Check whether each boundary separates distinct grains. |
| `possible_merge` | A deep indentation and low solidity suggest two grains may still be joined. |
| `split\|possible_merge` | One of the separated pieces still has a suspicious outline. |

Find the image and `object_id` in [clusters.csv](./out/example/robust/clusters.csv). Objects from the same connected region share a `component_id` within the image. A warning keeps the area measurement and withholds the shape. If a matching 40× view is unavailable, leave the case unresolved.

## Compare the same part of the slide

![A rectangle in the Florido 10× field locates the same region at 40× with its detected contours and scale bars](./docs/Objectives.png)

A 40× image covers one sixteenth of the slide area captured at 10× in this collection. Florido's third 10× field has a median of 721.35 µm². Within the footprint of the first 40× image, the median becomes **542.47 µm² at 10× and 543.44 µm² at 40×**. Each window contains 12 complete objects. [Window calculations](./out/example/robust/pairs/fields.csv) · [Matched grains](./out/example/robust/pairs/pairs.csv)

## Test capture conditions

Local background correction compensates for uneven light. The example below adds a lateral brightness gradient to one original image to check how well segmentation holds up.

![Florido micrograph, imposed gradient, illumination estimate, corrected signal and segmentation masks](./docs/Lighting.png)

Across [120 digital perturbations of the 12 fields](./out/example/robust/stress/robust_summary.csv), the current pipeline completed every trial. The absolute change in median area was **0.17% at the median and 3.39% at the 90th percentile**, relative to the unmodified field. The [historical workflow](./out/example/robust/stress/historical_summary.csv) completed 117 trials, with a 90th percentile of 17.76% on those trials. The improvement concerns segmentation repeatability. Expert contours would be needed to assess absolute accuracy. [Results by condition](./docs/Stability.png) · [Reproduce the tests](./docs/Methods.md#reproducibility)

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

If RStudio uses a different interpreter, set `Sys.setenv(YAMSTAP_PYTHON = "/path/to/python")` before running the example.

## References

[Published classification results by class](./docs/Methods.md#published-model) · [2018 benchmark with different labels](./docs/Methods.md#legacy-shape-labels) · [Historical R workflow](./docs/Archive.md)

Houngbo, M. E., Desfontaines, L., Irep, J.-L., Dibi, K. E. B., Couchy, M., Otegbayo, B. O. & Cornet, D. (2024). [Starch granule size and shape characterization of yam (*Dioscorea alata* L.) flour using automated image analysis](https://doi.org/10.1002/jsfa.12861). *Journal of the Science of Food and Agriculture*, **104**(8), 4680–4688. First published online on 2 August 2023.

The original micrographs come from the AgroEcoDiv project archive. Their correspondence to individual observations in the paper has not been established. The article directs requests for the study data to the corresponding author, Denis Cornet. The [publisher's page](https://scijournals.onlinelibrary.wiley.com/doi/10.1002/jsfa.12861) links to the supporting information. See [CITATION.cff](./CITATION.cff) for citation metadata.

Companion projects include [YamGroP](https://github.com/dcornet/YamGroP) and [YamSCoP](https://github.com/dcornet/YamSCoP).
