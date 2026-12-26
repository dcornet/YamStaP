# YamStaP – Yam Starch Granule Phenotyping Pipeline

![Florido micrographs, segmentation, dimensions of one granule and field medians for Belep and Florido](./docs/Pipeline.png)

<br>

## Table of Contents

1. [Overview](#overview) · [Projects](#projects) · [Running example](#running-example)
2. [Read the microscope images](#1-read-the-microscope-images)
3. [Segment starch granules](#2-segment-starch-granules)
4. [Measure size and shape](#3-measure-size-and-shape)
5. [Compare microscope fields](#4-compare-microscope-fields)
6. [Run the local archive](#run-the-local-archive)
7. [Use your own images](#use-your-own-images) · [Classify shapes](#classify-shapes) · [Import a morphology table](#import-a-morphology-table)
8. [Installation](#installation) · [Citation and data access](#citation-and-data-access)

<br>

## Overview

YamStaP measures starch granules in yam (*Dioscorea alata* L.) flour. The [running example](#running-example) starts with **12 original RGB micrographs** of Belep and Florido from the AgroEcoDiv archive. Follow an individual granule from its contour to its projected area, or compare the distributions across microscope fields.

The R workflow uses the segmentation and morphometry approach described by [Houngbo et al.](https://doi.org/10.1002/jsfa.12861). The AgroEcoDiv profile reproduces the image settings and filters in the project's historical `StarchGrain_Batch.R` and the calibration in `StarchGrain_Stat.R`. The paper reports a larger study of 47 genotypes and 1,214 images. The correspondence of these 12 files to the publication's individual observations has not been established.

### Projects

The example uses fields from Godet, Guadeloupe, in the AgroEcoDiv 2016 collection. The publication acknowledges [RTBfoods](https://rtbfoods.cirad.fr/) through grant OPP1178942 to CIRAD. Companion pipelines cover [yam growth and canopy development](https://github.com/dcornet/YamGroP) and [tuber shape and colour](https://github.com/dcornet/YamSCoP).

### Running example

Open [YamStaP.Rproj](./YamStaP.Rproj) in RStudio. After [installing the libraries](#installation), run the following command from the project root.

```r
source("run_example.R")
```

[The launcher](./run_example.R) reads the [image manifest](./data/example/images.csv), processes the original JPEGs and rebuilds the figures, including the [pipeline illustration](./docs/illustrate.R). The expected output is **590 retained objects across 12 fields**.

| Question | Where to look |
|---|---|
| Which objects did the algorithm keep? | [Original images](./data/example/images/) and [contours for every field](./out/example/overlays.png) |
| What did the filters remove? | [Quality checks by field](./out/example/quality.csv) |
| What are the measurements for one granule? | [All 13 descriptors](./out/example/granules.csv) |
| How much does granule size vary? | [Field summaries](./out/example/fields.csv), [group summaries](./out/example/groups.csv) and [boxplots](./out/example/area_by_field.png) |

<br>

## 1. Read the microscope images

Each variety has three fields per objective, all from material dried at 60 °C. For example, [Godet_Florido_T60_x40_p1.jpeg](./data/example/images/Godet_Florido_T60_x40_p1.jpeg) identifies the site, genotype, drying temperature, objective and field number. A field number is specific to its image series. The filenames contain no tuber identifiers.

| Objective | Total magnification | Original RGB image | Working image | Closing disc diameter |
|---|---|---|---|---|
| 10× | 100× | 2560 × 1920 at 0.44 µm/px | 640 × 480 at 1.76 µm/px | 5 px |
| 40× | 400× | 2560 × 1920 at 0.11 µm/px | 640 × 480 at 0.44 µm/px | 25 px |

[The manifest builder](./R/00_AgroEcoDiv.R) records the original calibration in `um_per_px`. Resizing divides both image dimensions by four, so `working_um_per_px` is four times the original scale. Pixel coordinates and contour measurements refer to the **640 × 480 working grid**.

## 2. Segment starch granules

[01_SegmentGranules.R](./R/01_SegmentGranules.R) resizes the RGB field, calculates luminance and applies a morphological closing. Otsu's threshold separates the dark granules from the background. A watershed on the distance map separates objects that touch.

![Original Florido field, Otsu mask, 11 retained objects and their outlines](./out/example/segmentation.png)

The historical filter rejects a region if its area is less than one tenth of the largest candidate's area or if its centroid lies within 0.45 major-axis lengths of the frame. The quality table counts a candidate failing both rules once, under `border_removed`.

**Check the borders.** The centroid rule leaves five of the 590 objects touching the frame. The [contact sheet](./out/example/overlays.png) marks them in pink, with all other retained contours in cyan. The archive comparison includes these five objects. To inspect how excluding them affects the field summaries, run the following after the example.

```r
inside <- subset(example_result$granules, !touches_border)
summarize_fields(inside)$groups
```

The colours in the watershed panel distinguish individual objects. There are no expert shape annotations in the bundled fields.

## 3. Measure size and shape

[02_MeasureGranules.R](./R/02_MeasureGranules.R) uses contours and geometric moments from EBImage. In the pipeline illustration, object 8 in the first Florido field at 40× has a projected area of 522.5 µm². Its major and minor axes measure 31.4 and 21.4 µm.

```r
subset(example_result$granules,
       image_id == "Godet_Florido_T60_x40_p1" & object_id == 8,
       select = c(x_px, y_px, area_um2, major_um, minor_um, axis_ratio))
```

Let *s* be the working calibration in µm per pixel, *a* and *b* the full major and minor axis lengths of the equivalent ellipse and *A* the projected area.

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

## 4. Compare microscope fields

[04_SummarizeTraits.R](./R/04_SummarizeTraits.R) calculates the median projected area and the median absolute deviation (MAD, scaling constant 1) within each field. It then groups fields by site, variety, drying temperature and objective. Each field contributes one median, irrespective of how many granules it contains.

| Variety | Objective | Fields | Granules | Median of field medians (µm²) |
|---|---|---:|---:|---:|
| Belep | 10× | 3 | 246 | 889.0 |
| Belep | 40× | 3 | 16 | 985.0 |
| Florido | 10× | 3 | 301 | 765.1 |
| Florido | 40× | 3 | 27 | 624.0 |

![Granule area distributions from the 12 original fields, grouped by objective and genotype](./out/example/area_by_field.png)

At 40× each frame covers a smaller area of the slide. The two objectives also use different closing discs. Interpret these summaries separately. Three fields per combination describe the images available here and cannot establish differences between independent tubers.

<br>

## Run the local archive

If you have the AgroEcoDiv collection, point [run_archive.R](./run_archive.R) to its project directory. It expects JPEGs under `pic/` and the original variety corrections in `data/conformite2.csv`. The directory containing the bundled example needs no external files.

```r
source("run_archive.R")
archive <- run_archive("path/to/INRA_Lucienne_AgrocEcoDiv_Amidon")
```

The importer applies each site-specific variety correction once, selects *D. alata* following the archive's species coding and preserves the original filename stem as `image_id`. It reports distinct files that share the same metadata. Check such pairs before pooling fields.

If both `df_10x.rds` and `df_40x.rds` are available, the script compares each field's object count and sorted calibrated areas with the archived measurements. The resulting `area_check.csv` tests agreement with the historical software. An independent manual measurement would be needed to assess accuracy. Full-archive outputs remain under the Git-ignored directory `out/local/AgroEcoDiv/`.

## Use your own images

For a calibrated image set with known tubers, use the standard profile. Create `data/local/images.csv` with columns `image_id`, `file`, `genotype`, `tuber` and `um_per_px`. Use a path relative to the manifest for each image. Measure your own microscope calibration and use the scale of the actual input file. This profile processes the input at its supplied dimensions.

```r
source("R/pipeline.R")
measurements <- run_pipeline("data/local/images.csv", brush_px = 5,
                             tolerance = 2, min_area_px = 25)
```

Adjust the settings to the smallest visible objects. Use `dark = FALSE` for pale objects on a dark background. The standard profile removes objects touching the frame and summarises measurements by tuber and genotype.

### Classify shapes

[03_ClassifyShapes.R](./R/03_ClassifyShapes.R) provides an optional random forest for the standard profile. It uses radius SD, eccentricity, radius ratio, axis ratio and the two shape factors selected by Houngbo et al. No trained model or shape predictions are supplied for AgroEcoDiv.

Add a `split` column to the manifest with `train`, `test` or `predict` for each field. Keep all fields of a tuber in one split. In `labels.csv`, supply `image_id`, `x_px`, `y_px` and `shape`. Each point must fall inside one retained object. Pixel (1, 1) is at the top left. Provide representative training examples of all four classes, *ellipsoidal*, *polyhedral*, *round* and *triangular*, and evaluate on separate tubers.

```r
fit <- run_pipeline("data/local/images.csv", "data/local/labels.csv",
                    output_dir = "out/local/training")
fit$confusion
saveRDS(fit$model, "out/local/training/forest.rds")
```

### Import a morphology table

For existing semicolon-separated measurements, [05_ImportMorphology.R](./R/05_ImportMorphology.R) works with base R. It requires the identifiers `Var`, `Loc`, `Year`, `Experiment`, `Zoom`, `TuberNo`, `PicNo` and the columns `s.area`, `s.radius.min`, `s.radius.max`, `m.eccentricity`. It checks `CoefApl` if present, preserves area units and keeps magnifications separate.

```r
source("R/05_ImportMorphology.R")
tables <- summarize_morphology("data/local/morphology.csv")
tables$quality
```

## Installation

The example was tested with R 4.6.1, EBImage 4.54.0 and jpeg 0.1-11. Use Bioconductor for EBImage and CRAN for the other libraries.

```r
install.packages(c("BiocManager", "jpeg"))
BiocManager::install("EBImage")

# Additional packages for the optional classifier and its tests
install.packages(c("randomForest", "png"))
```

From the project root, run the [example](./run_example.R) and the [regression checks on the real fields](./tests/real_fields.R).

```sh
Rscript run_example.R
Rscript tests/real_fields.R
```

The [full test suite](./tests/check.R) also generates temporary labelled shapes to test the optional classifier. These fixtures never enter the example images, figures or result tables.

## Citation and data access

Houngbo, M. E., Desfontaines, L., Irep, J.-L., Dibi, K. E. B., Couchy, M., Otegbayo, B. O. & Cornet, D. (2024). [Starch granule size and shape characterization of yam (*Dioscorea alata* L.) flour using automated image analysis](https://doi.org/10.1002/jsfa.12861). *Journal of the Science of Food and Agriculture*, **104**(8), 4680–4688. First published online on 2 August 2023.

The original micrographs included here come from the AgroEcoDiv project archive. The article directs requests for the study data to the corresponding author, Denis Cornet. The [publisher's page](https://scijournals.onlinelibrary.wiley.com/doi/10.1002/jsfa.12861) links to the supporting information. See [CITATION.cff](./CITATION.cff) for citation metadata.
