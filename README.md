# YamStaP – Yam Starch Granule Phenotyping Pipeline

![Four stages of YamStaP, from a simulated microscope field to projected area by genotype](./docs/Pipeline.png)

<br>

## Table of Contents

1. [Overview](#overview) · [Projects](#projects) · [Running example](#running-example)
2. [Segment starch granules](#1-segment-starch-granules)
3. [Measure size and shape](#2-measure-size-and-shape)
4. [Classify granule shapes](#3-classify-granule-shapes)
5. [Compare tubers and genotypes](#4-compare-tubers-and-genotypes)
6. [Use an existing morphology table](#5-use-an-existing-morphology-table)
7. [Usage with your own images](#usage-with-your-own-images)
8. [Installation](#installation) · [Citation and data access](#citation-and-data-access)

<br>

## Overview

YamStaP measures the size and shape of starch granules in yam (*Dioscorea alata* L.) flour. Starting with microscope images, the R scripts isolate individual granules, measure 13 traits and use a random forest to assign four shapes. If you already have a morphology table, you can [start with the CSV](#5-use-an-existing-morphology-table) using base R alone.

This is a new implementation of the method described by [Houngbo et al.](https://doi.org/10.1002/jsfa.12861), first published online in 2023. **All images, annotations and results in this repository are synthetic.** The example demonstrates how the steps fit together. The original scripts, fitted classifier and experimental observations are outside this repository.

### Projects

The study was supported by [RTBfoods](https://rtbfoods.cirad.fr/) through grant OPP1178942 to CIRAD. It examined starch granules from 47 yam genotypes grown at three sites in Guadeloupe over three years. The authors analysed 1,214 microscope images containing 205,256 granules.

Two companion pipelines address other aspects of yam phenotyping. [YamGroP](https://github.com/dcornet/YamGroP) follows plant growth and canopy development. [YamSCoP](https://github.com/dcornet/YamSCoP) measures tuber shape and colour.

### Running example

Open [YamStaP.Rproj](./YamStaP.Rproj) in RStudio. After [installing the libraries](#installation), run this command from the project root.

```r
source("run_example.R")
```

[The example](./data/example/) contains two fictional genotypes, A and B. Each has four tubers, four fields per tuber and 16 complete granules per field. A partial granule touches the left edge of every image. Look for its removal in the preview below.

| What to check | Expected result | File |
|---|---|---|
| Segmentation | 32 fields, 32 border objects removed | [quality.csv](./out/example/quality.csv) |
| Morphometry | 512 rows, one per complete granule | [granules.csv](./out/example/granules.csv) |
| Shape evaluation | 128 held-out observations | [confusion.csv](./out/example/confusion.csv) |
| Biological units | 8 tubers, 64 granules each | [tubers.csv](./out/example/tubers.csv) |
| Median of tuber medians | A ≈ 502 µm² and B ≈ 872 µm² | [genotypes.csv](./out/example/genotypes.csv) |

[The launcher](./run_example.R) also regenerates the [pipeline illustration](./docs/illustrate.R) and checks that the image and CSV workflows give the same median areas. To generate a fresh copy of the input fields, source [00_GenerateExample.R](./R/00_GenerateExample.R) and call `generate_example()`.

<br>

## 1. Segment starch granules

[01_SegmentGranules.R](./R/01_SegmentGranules.R) converts each field to luminance and applies a morphological closing. Otsu's method separates the dark granules from the light background. A watershed on the distance map splits touching granules. The final step removes objects intersecting the frame and filters small fragments.

![Synthetic field A04_F01, binary mask and four predicted shape classes](./out/example/segmentation.png)

The white fragment at the left of the binary mask disappears from the classified field. Check the boundaries of touching granules as well. If a pair is still joined, try lowering `tolerance`. Raise it if one granule splits into several regions.

```r
source("R/pipeline.R")
field <- segment_field("data/example/images/A04_F01.png",
                       brush_px = 5, tolerance = 2, min_area_px = 25)
field$qc
```

These settings are starting values for this implementation. The brush diameter and minimum area are in pixels and square pixels, respectively. Check them against the smallest granules visible at your resolution.

## 2. Measure size and shape

[02_MeasureGranules.R](./R/02_MeasureGranules.R) uses EBImage contours and geometric moments. Measure the physical distance per pixel with a stage micrometer at the acquisition settings used for each field. Houngbo et al. obtained 0.44 µm per pixel at 100× with 2560 × 1920 images. The simulation adopts this scale. Recalibrate if the optics, camera settings or image size change.

```r
traits <- measure_granules(field$labels, um_per_px = 0.44)
head(traits)
```

Let *s* be the calibration in µm per pixel, *a* and *b* the full major and minor axis lengths of the equivalent ellipse and *A* the projected area. Coordinates remain in pixels so that you can locate a granule by its `image_id` and `object_id`.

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

## 3. Classify granule shapes

[03_ClassifyShapes.R](./R/03_ClassifyShapes.R) uses the six predictors retained in the article after variable selection. These are radius SD, eccentricity, the two ratios and the two shape factors. The default forest has 500 trees and a fixed seed. The [annotations](./data/example/labels.csv) give one point inside each labelled object.

Each class (*ellipsoidal*, *polyhedral*, *round*, *triangular*) has 96 training and 32 test examples. All images from A04 and B04 are reserved for testing. The [confusion matrix](./out/example/confusion.csv) has observed shapes in rows and predictions in columns. The `vote_fraction` column gives the share of trees voting for the selected class.

**Interpreting the score.** The simulated shapes are deliberately distinct. The article reports 82.81% accuracy on its independent validation set. To evaluate real images, train on representative manual annotations and assess predictions on separate tubers from your own material.

## 4. Compare tubers and genotypes

[04_SummarizeTraits.R](./R/04_SummarizeTraits.R) pools fields within a tuber, calculates its median projected area and reports the median absolute deviation (MAD, scaling constant 1). The next level takes the median and MAD of tuber medians. Each tuber has equal weight regardless of the number of segmented granules. Shape percentages are averaged across tubers.

![Distributions of simulated projected areas for four tubers of each genotype](./out/example/area_by_tuber.png)

In this example, the generator makes B granules larger than A granules. The gap in the figure is a check on the measurements. The genotype summaries are descriptive and do not estimate heritability.

<br>

## 5. Use an existing morphology table

[05_ImportMorphology.R](./R/05_ImportMorphology.R) needs only base R. Try the [semicolon-separated example](./data/example/morphology.csv) without installing any image-processing libraries.

```r
source("R/05_ImportMorphology.R")
tables <- summarize_morphology("data/example/morphology.csv")
tables$quality
tables$genotypes
```

| Columns | Meaning |
|---|---|
| `Var`, `Loc`, `Year`, `Experiment`, `Zoom` | Genotype, location, year, trial and magnification |
| `TuberNo`, `PicNo` | Tuber and field identifiers within a group |
| `s.area`, `s.radius.min`, `s.radius.max`, `m.eccentricity` | One row per granule, with both radii in the same unit |
| `CoefApl` (optional) | Checked against the minimum-to-maximum radius ratio |

The importer keeps magnifications separate and preserves the original area units. Verify the calibration before labelling areas as µm². Rows with incomplete tuber identifiers or invalid measurements are counted in [quality.csv](./out/example/morphology/quality.csv). Missing field identifiers leave the image count unknown. The output also gives a lower bound in `n_images_known`.

The default destination is `out/local/morphology/`. Inspect the example [tuber table](./out/example/morphology/tubers.csv), [genotype table](./out/example/morphology/genotypes.csv) and [size–shape plot](./out/example/morphology/morphology.png).

<br>

## Usage with your own images

Copy the structure of [images.csv](./data/example/images.csv) into `data/local/images.csv`. Use a unique `image_id`, a `file` path relative to the manifest, a `genotype`, a `tuber` and a positive `um_per_px`. Use one grayscale or RGB image per file. Keep the same genotype and tuber identifiers across repeated fields.

**Measure unlabelled images.** You can omit the `split` column. For pale objects on a dark background, pass `dark = FALSE`.

```r
source("R/pipeline.R")
measurements <- run_pipeline("data/local/images.csv")
```

**Train and evaluate a model.** Set `split` to `train`, `test` or `predict` in the manifest. Keep every tuber in one split. Label at least one training object per class and reserve separate tubers for testing. Use columns `image_id`, `x_px`, `y_px` and `shape` in the annotation file. Pixel (1, 1) is at the top left. The script rejects duplicate labels on one object and points outside retained regions.

```r
fit <- run_pipeline("data/local/images.csv", "data/local/labels.csv",
                    output_dir = "out/local/training")
fit$confusion
saveRDS(fit$model, "out/local/training/forest.rds")

# For new images, use a manifest without a split column.
predictions <- run_pipeline("data/local/new_fields.csv",
                            model = readRDS("out/local/training/forest.rds"),
                            output_dir = "out/local/predictions")
```

Use a separate output directory per analysis. Git ignores `data/local/` and `out/local/`. Keep the versioned example directories for generated data only.

## Installation

The example was tested with R 4.6.1, EBImage 4.54.0, randomForest 4.7-1.2 and png 0.1-9. EBImage comes from Bioconductor. The other packages are available from CRAN.

```r
install.packages(c("BiocManager", "randomForest", "png"))
BiocManager::install("EBImage")
```

To run the example and the [checks](./tests/check.R) in a terminal, start in the project root.

```sh
Rscript run_example.R
Rscript tests/check.R
```

## Citation and data access

Houngbo, M. E., Desfontaines, L., Irep, J.-L., Dibi, K. E. B., Couchy, M., Otegbayo, B. O. & Cornet, D. (2024). [Starch granule size and shape characterization of yam (*Dioscorea alata* L.) flour using automated image analysis](https://doi.org/10.1002/jsfa.12861). *Journal of the Science of Food and Agriculture*, **104**(8), 4680–4688. First published online on 2 August 2023.

The article's data availability statement directs requests for the experimental data to the corresponding author, Denis Cornet. The [publisher's page](https://scijournals.onlinelibrary.wiley.com/doi/10.1002/jsfa.12861) links to the supporting information, including Appendices S3 and S4. See [CITATION.cff](./CITATION.cff) for citation metadata.
