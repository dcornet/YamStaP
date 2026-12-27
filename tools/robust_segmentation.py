"""Calibrated instance segmentation for transmitted-light starch micrographs.

Inputs are uint8 BGR (or grayscale) images and a measured pixel size. Output
labels are consecutive positive integers on the working grid. Nothing in this
module uses variety names, sites, field counts or target area distributions.
"""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import cv2 as cv
import numpy as np
from skimage.segmentation import watershed

if __package__:
    from .shape_geometry import COLUMNS, describe
else:
    from shape_geometry import COLUMNS, describe


def disc(radius):
    r = max(1, int(round(radius)))
    return cv.getStructuringElement(cv.MORPH_ELLIPSE, (2*r + 1, 2*r + 1))


def flatten(gray, scale):
    """Estimate incident light at low resolution, ignoring dark particles."""
    h, w = gray.shape
    # Coarse closing finds a first estimate of the background. The subsequent
    # masked mean avoids the upward bias of a local maximum under noise.
    factor = max(1, round(2.64 / scale))
    small = cv.resize(gray, (max(1, w // factor), max(1, h // factor)),
                      interpolation=cv.INTER_AREA)
    pitch = scale * factor
    rough = cv.morphologyEx(small, cv.MORPH_CLOSE, disc(42 / pitch))
    light = (small >= 0.85 * rough).astype(np.float32)
    sigma = max(1.0, 18.0 / pitch)
    def blur(a):
        return cv.GaussianBlur(a, (0, 0), sigma, borderType=cv.BORDER_REFLECT)
    wt = blur(light)
    bg = np.where(wt > 0.08, blur(small * light) / np.maximum(wt, 0.08), rough)
    bg = cv.resize(bg, (w, h), interpolation=cv.INTER_LINEAR)
    signal = 1.0 - gray / np.maximum(bg, 8.0)
    signal = cv.GaussianBlur(signal, (0, 0), max(0.5, 0.65 / scale))
    return signal, bg


def split_component(binary, scale, min_area, prominence):
    """Use only distance peaks separated by a neck as watershed seeds."""
    padded = np.pad(binary, 2)
    d = cv.distanceTransform(padded, cv.DIST_L2, cv.DIST_MASK_PRECISE)
    d = cv.GaussianBlur(d, (0, 0), max(0.6, 0.88 / scale))
    # Suppress ridges and short-distance duplicate maxima, then test for a
    # saddle along the line between peaks. This keeps long single ellipses whole.
    min_radius = 0.45 * np.sqrt(min_area / np.pi) / scale
    peaks = (d >= cv.dilate(d, disc(3.0/scale))) & (d >= min_radius) & (padded > 0)
    n, regions = cv.connectedComponents(peaks.astype(np.uint8))
    if n <= 2:
        return binary
    y, x = np.where(peaks)
    strongest = {}
    for j in np.argsort(-d[y, x], kind="stable"):
        strongest.setdefault(regions[y[j], x[j]], (y[j], x[j]))
    seeds = []
    for y0, x0 in strongest.values():
        keep = True
        for y1, x1 in seeds:
            length = int(np.ceil(np.hypot(y0 - y1, x0 - x1))) + 1
            row = np.rint(np.linspace(y0, y1, length)).astype(int)
            col = np.rint(np.linspace(x0, x1, length)).astype(int)
            neck = d[row, col].min()
            if d[y0, x0] - neck < max(prominence / scale, 0.12 * d[y0, x0]):
                keep = False
                break
        if keep:
            seeds.append((y0, x0))
    if len(seeds) <= 1:
        return binary
    markers = np.zeros_like(padded, dtype=np.int32)
    for k, point in enumerate(seeds, 1):
        markers[point] = k
    # Stabilise almost tied slopes under different SIMD alignments. Precision
    # is 0.001 working pixel, only used for assigning the shared boundary.
    relief = -np.rint(d * 1000).astype(np.int32)
    return watershed(relief, markers, mask=padded.astype(bool), connectivity=2)[2:-2, 2:-2]


def segment(image, um_per_px, *, min_area_um2=100.0, working_um=0.44,
            prominence_um=0.65, dark=True, diagnostics=None, instances=None):
    """Return labels and field QC. Optional diagnostics receives preview arrays."""
    if not all(np.isfinite(v) and v > 0 for v in
               (um_per_px, min_area_um2, working_um, prominence_um)):
        raise ValueError("Pixel pitch, area floor and peak prominence must be positive.")
    if image is None or image.dtype != np.uint8 or image.ndim not in (2, 3):
        raise ValueError("Use a single 8-bit grayscale or BGR field.")
    if image.ndim == 3 and image.shape[2] != 3:
        raise ValueError("Expected three BGR channels.")
    h0, w0 = image.shape[:2]
    ratio = min(1.0, um_per_px / working_um)
    h, w = round(h0 * ratio), round(w0 * ratio)
    if min(h, w) < 32:
        raise ValueError("Working field smaller than 32 pixels. Check the calibration.")
    if (h, w) != (h0, w0):
        image = cv.resize(image, (w, h), interpolation=cv.INTER_AREA)
    scale = um_per_px * np.sqrt((h0*w0) / (h*w))
    # In the amber transmission images, red often clips and blue is dim.
    # Keep one fixed band across objectives so tints cannot change the weights.
    channel = "green" if image.ndim == 3 else "gray"
    if image.ndim == 3:
        image = image[:, :, 1]
    gray = image.astype(np.float32)
    if not dark:
        gray = 255.0 - gray
    signal, bg = flatten(gray, scale)
    # Otsu on fractional attenuation adapts to exposure changes. A noise
    # floor prevents a blank field being divided into two artificial classes.
    # Restrict MAD to the near-background mode. Estimating it on the whole
    # image mistakes real granules for noise on densely loaded slides.
    sample = signal[::3, ::3]
    sample = sample[np.abs(sample) < 0.075]
    insufficient = sample.size < 32
    if insufficient:
        sample = np.zeros(32)
    med = np.median(sample)
    noise = float(1.4826 * np.median(np.abs(sample - med)))
    score = np.clip(np.rint(signal * 255), 0, 255).astype(np.uint8)
    otsu = cv.threshold(score, 0, 255, cv.THRESH_OTSU)[0]
    level = max(otsu / 255.0, 0.055, float(med) + 4 * noise)
    mask = (signal > level).astype(np.uint8)
    # Leave internal gaps open. Filling holes before the distance transform
    # can turn an entire ring of touching particles into one large maximum.
    mask = cv.morphologyEx(mask, cv.MORPH_OPEN, disc(1.7 / scale))
    if diagnostics is not None:
        diagnostics.update(background=bg, signal=score, foreground=mask)
    count, components, stats, _ = cv.connectedComponentsWithStats(mask, connectivity=8)
    labels = np.zeros((h, w), np.uint16)
    kept = border = tiny = divided = children = 0
    records = []
    min_px = int(np.ceil(min_area_um2 / scale**2))
    for k in range(1, count):
        x, y, width, height, size = stats[k]
        if size < min_px:
            tiny += 1
            continue
        roi = np.s_[y:y+height, x:x+width]
        part = (components[roi] == k).astype(np.uint8)
        pieces = split_component(part, scale, min_area_um2, prominence_um)
        sizes = np.bincount(pieces.ravel())
        divided += int(len(sizes) > 2)
        children += len(sizes) - 2
        for j in range(1, len(sizes)):
            obj = pieces == j
            if ((x == 0 and obj[:, 0].any()) or (y == 0 and obj[0, :].any()) or
                (x+width == w and obj[:, -1].any()) or (y+height == h and obj[-1, :].any())):
                border += 1
                continue
            if sizes[j] < min_px:
                tiny += 1
                continue
            kept += 1
            if kept > 65535:
                raise ValueError("Too many instances for a 16-bit mask.")
            labels[roi][obj] = kept
            records.append(describe(obj, kept, k, len(sizes) - 1))

    if instances is not None:
        instances.extend(records)
    split_objects = sum(r["parts"] > 1 for r in records)
    possible_merges = sum("possible_merge" in r["cluster_alert"] for r in records)
    alerted = [r for r in records if r["cluster_alert"] != "none"]

    flags = []
    foreground = float(np.mean(mask))
    p05, p95 = np.percentile(bg[::4, ::4], [5, 95])
    attenuation = float(np.median(signal[mask > 0])) if foreground else 0.0
    clipped = float(np.mean(gray >= 254))
    # Median slope at foreground edges, relative to foreground contrast.
    # The units are inverse micrometres. This is a focus proxy, not a PSF.
    edge = cv.morphologyEx(mask, cv.MORPH_GRADIENT, disc(1)) > 0
    slope = 0.0
    if edge.any():
        dx = cv.Sobel(signal, cv.CV_32F, 1, 0)[edge]
        dy = cv.Sobel(signal, cv.CV_32F, 0, 1)[edge]
        slope = float(np.median(np.hypot(dx, dy))) / (8 * scale * max(attenuation, 0.055))
    if p05 < 35:
        flags.append("dark_background")
    if insufficient:
        flags.append("insufficient_background")
    if p05 < 0.65 * p95:
        flags.append("uneven_light")
    if slope < 0.15 and kept:
        flags.append("soft_edges")
    if clipped > 0.10:
        flags.append("clipping")
    if foreground > 0.40:
        flags.append("dense")
    if attenuation < 0.18:
        flags.append("weak_contrast")
    if noise > 0.035:
        flags.append("noise")
    if kept < 5:
        flags.append("few_objects")
    if scale > 1.0:
        flags.append("coarse_pixels")
    capture_status = "empty" if kept == 0 else ("review" if flags else "ok")
    if divided:
        flags.append("cluster_split")
    if possible_merges:
        flags.append("possible_merge")
    status = "empty" if kept == 0 else ("review" if flags else "ok")
    qc = dict(status=status, flags="|".join(flags), kept=kept, channel=channel,
              capture_status=capture_status, cluster_objects=len(alerted),
              split_objects=split_objects, possible_merges=possible_merges,
              width_px=w, height_px=h, working_um_per_px=float(scale),
              original_width=w0, original_height=h0, um_per_px=float(um_per_px),
              min_area_um2=float(min_area_um2), prominence_um=float(prominence_um),
              threshold=level, noise=noise, attenuation=attenuation,
              edge_slope_per_um=slope, polarity="dark" if dark else "light",
              background_p05=float(p05), background_p95=float(p95),
              clipped_fraction=clipped, foreground_fraction=foreground,
              components=count-1, clusters_split=divided, added_regions=children,
              border_removed=border, small_removed=tiny)
    return labels, qc


def read_field(path):
    # Read bytes explicitly for paths with accented characters on Windows.
    image = cv.imdecode(np.fromfile(path, dtype=np.uint8), cv.IMREAD_UNCHANGED)
    if image is None:
        raise ValueError(f"Cannot decode {path.name}.")
    return image


def process(row, args):
    key = row["image_id"]
    image = read_field(args.manifest.parent / row["file"])
    instances = []
    labels, qc = segment(image, float(row["um_per_px"]), min_area_um2=args.min_area_um2,
                         prominence_um=args.prominence_um, dark=not args.light, instances=instances)
    ok, encoded = cv.imencode(".png", labels, [cv.IMWRITE_PNG_COMPRESSION, 2])
    if not ok:
        raise OSError(f"Cannot encode mask for {key}")
    encoded.tofile(args.output / "masks" / (key + ".png"))
    return dict(image_id=key, **qc), instances


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=Path("data/example/images.csv"))
    parser.add_argument("--output", type=Path, default=Path("out/example/robust"))
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--min-area-um2", type=float, default=100.0)
    parser.add_argument("--prominence-um", type=float, default=0.65)
    parser.add_argument("--light", action="store_true", help="Light objects on a dark background")
    args = parser.parse_args()
    with args.manifest.open(encoding="utf-8-sig", newline="") as fp:
        rows = list(csv.DictReader(fp))
    if not rows or not {"file", "image_id", "um_per_px"}.issubset(rows[0]):
        parser.error("Provide image_id, file and um_per_px for each image.")
    keys = [r["image_id"] for r in rows]
    if (len({k.casefold() for k in keys}) != len(rows) or
            any(not k.strip() or k in (".", "..") or any(c in k for c in "/\\:") for k in keys)):
        parser.error("Image identifiers must be unique, nonempty file names.")
    (args.output / "masks").mkdir(parents=True, exist_ok=True)
    cv.setNumThreads(1)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results, details = zip(*pool.map(lambda row: process(row, args), rows))
    with (args.output / "contours.csv").open("w", newline="", encoding="utf-8") as fp:
        writer = csv.DictWriter(fp, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        for key, records in zip(keys, details):
            writer.writerows(dict(image_id=key, **r) for r in records)
    splits = sum(r["clusters_split"] for r in results)
    merges = sum(r["possible_merges"] for r in results)
    if splits or merges:
        print(f"CLUSTER ALERT | {splits} components split, {merges} possible residual merges. "
              "Inspect the flagged contours at higher magnification.")
    with (args.output / "quality.csv").open("w", newline="", encoding="utf-8") as fp:
        writer = csv.DictWriter(fp, fieldnames=results[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    print(f"{len(rows)} fields, {sum(r['kept'] for r in results)} objects, "
          f"{sum(r['status'] != 'ok' for r in results)} fields flagged.")


if __name__ == "__main__":
    main()
