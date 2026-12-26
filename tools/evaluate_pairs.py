"""Evaluate three instance segmentations on the same registered fields.

Run with Python 3, NumPy and OpenCV, for example
    python tools/evaluate_pairs.py --registration data/example/registration.csv \
        --historical out/local/masks/historical --common out/local/masks/common_100 \
        --robust out/local/masks/robust --output out/local/pair_check

Each mask directory contains <image_id>.png with one uint16 channel, background
0 and a distinct positive integer per retained object. A 40x mask must measure
640 x 480 pixels. A 10x mask can be 640 x 480 (historical) or 2560 x 1920.
Only rows marked 'accepted' in the registration CSV are used. Missing masks
raise an error. Empty masks and fields with no pairs stay in the denominators.

Outputs
    fields.csv and summary.csv: counts, coverage and paired errors by method.
    pairs.csv: every 10x/40x match. stable.csv: the common subset in long format.
    retention.csv: for each source and target method, how many source pairs were
    lost and whether the same objects were detected at either magnification.

The all panel includes all matches of each method. The stable panel requires
mutual matches across every pair of methods at BOTH magnifications, as well as
a mutual match between magnifications for each method. Stable errors alone can
hide losses. Report them alongside the all panel, detection counts and retention.
Every physical area is measured on its original mask. Registration is used only
for correspondence. A signed error is A40 - A10, or 100 * (A40 / A10 - 1).
These are differences between measurements, not errors against a ground truth.
"""

import argparse
import csv
from itertools import combinations
from pathlib import Path

import cv2
import numpy as np


METHODS = ("historical", "common_100", "robust")
PAIR_KEYS = ("object_10", "object_40", "area_10", "area_40", "iou",
             "delta_um2", "abs_delta_um2", "delta_pct", "abs_delta_pct", "stable_id")
FIELD_KEYS = ("image_id_10", "image_id_40")
PITCH = 0.44
MIN_IOU = 0.5
Y, X = np.indices((480, 640), dtype=np.float64)


def read_mask(folder, image_id, zoom):
    if not image_id or Path(image_id).name != image_id:
        raise ValueError(f"Bad image ID {image_id!r}")
    path = folder / (image_id + ".png")
    mask = cv2.imread(str(path), cv2.IMREAD_UNCHANGED)
    dims = [(480, 640)] if zoom == 40 else [(480, 640), (1920, 2560)]
    if mask is None or mask.dtype != np.uint16 or mask.shape not in dims:
        raise ValueError(f"Expected a single-channel uint16 mask of dimensions {dims} at {path}")
    return mask


def projection(row, scale):
    """Match R/06_CompareObjectives.R::project_low, including rounding at edges."""
    a, b, tx, c, d, ty = (float(row[key]) for key in ("a", "b", "tx", "c", "d", "ty"))
    det = abs(a*d - b*c)
    if not np.isfinite([a, b, c, d, tx, ty, det]).all() or det <= 0:
        raise ValueError("Invalid affine registration")
    u = np.floor((a*X + b*Y + tx + 0.5)/scale).astype(np.int32)
    v = np.floor((c*X + d*Y + ty + 0.5)/scale).astype(np.int32)
    valid = (u >= 0) & (v >= 0) & (u < 2560//scale) & (v < 1920//scale)
    if not valid.any():
        raise ValueError("Accepted transform has no overlap")
    return valid, v[valid], u[valid], det


def sizes(mask):
    return np.bincount(mask.ravel()).astype(np.float64)


def mutual(left, right, area_left, area_right):
    """Reciprocal maximum intersections, lowest label first on ties, IoU >= 0.5."""
    if left.shape != right.shape:
        raise ValueError("Masks must be on the same grid to compute intersections")
    overlap = (left > 0) & (right > 0)
    if not overlap.any():
        return {}
    # Use sparse counts so that original, possibly nonconsecutive IDs survive.
    stride = len(area_right)
    key = left[overlap].astype(np.int64)*stride + right[overlap]
    codes, counts = np.unique(key, return_counts=True)
    i, j = np.divmod(codes, stride)

    def preferred(labels):
        # Codes are sorted, so equal counts break ties by smallest opposite ID.
        order = np.argsort(-counts, kind="stable")
        _, first = np.unique(labels[order], return_index=True)
        return order[first]

    k = np.intersect1d(preferred(i), preferred(j))
    # Use the whole object even for clipped areas, as in the original R check.
    iou = counts[k] / (area_left[i[k]] + area_right[j[k]] - counts[k])
    return {int(i[idx]): (int(j[idx]), float(score))
            for idx, score in zip(k, iou) if score >= MIN_IOU}


def same_window(mapped, native10, native40, valid):
    """Compare all full objects in the same footprint, including unmatched ones.

    Crop an existing label map. Repeating segmentation on a crop would
    change background estimation, thresholds and distance peaks.
    """
    a = native10[1:][native10[1:] > 0] * PITCH**2
    b = native40[1:][native40[1:] > 0] * PITCH**2
    full10 = float(np.median(a)) if len(a) else None
    full40 = float(np.median(b)) if len(b) else None
    result = dict(complete_footprint=int(valid.all()), frame10_um2=full10,
                  frame40_um2=full40, frame_delta_pct=None, window10_n=None,
                  window10_um2=None, window_delta_pct=None)
    if full10 and full40:
        result["frame_delta_pct"] = 100 * (full40 / full10 - 1)
    if not valid.all():
        return result
    rim = np.r_[mapped[0], mapped[-1], mapped[:, 0], mapped[:, -1], 0]
    ids = np.setdiff1d(np.unique(mapped), rim)
    result["window10_n"] = len(ids)
    if len(ids):
        area = float(np.median(native10[ids])) * PITCH**2
        result["window10_um2"] = area
        if full40:
            result["window_delta_pct"] = 100 * (full40 / area - 1)
    return result


def within_method(low, high, geometry):
    """Pair objects and count all detections intersecting the common field."""
    scale = 2560 // low.shape[1]
    valid, v, u, det = geometry[scale]
    mapped = np.zeros_like(high)
    mapped[valid] = low[v, u]
    # The affine determinant changes intersection units only. The original
    # low-resolution and high-resolution areas retain their own calibrations.
    native10 = sizes(low) * scale**2
    native40 = sizes(high)
    projected10 = native10 / det
    pairs = mutual(mapped, high, projected10, native40)
    counts = {"overlap": float(valid.mean())}
    counts.update(same_window(mapped, native10, native40, valid))
    for zoom, visible, full in [(10, mapped[valid], projected10), (40, high[valid], native40)]:
        seen = np.bincount(visible, minlength=len(full))
        counts[f"n_{zoom}"] = int(np.sum(seen[1:] > 0))
        counts[f"n_half_{zoom}"] = int(np.sum((seen[1:] > 0) & (2*seen[1:] >= full[1:])))
        # Every IoU >= 0.5 pair must have at least half of each object visible.
        if len(pairs) > counts[f"n_half_{zoom}"]:
            raise ValueError(f"More pairs than visible objects at {zoom}x")
    measurements = {}
    for i, (j, iou) in pairs.items():
        a, b = native10[i] * PITCH**2, native40[j] * PITCH**2
        delta = 100 * (b/a - 1)
        measurements[i] = dict(object_10=i, object_40=j, area_10=a, area_40=b, iou=iou,
                               delta_um2=b-a, abs_delta_um2=abs(b-a), delta_pct=delta,
                               abs_delta_pct=abs(delta), stable_id="")
    return counts, measurements


def cross_method(left, right):
    """Match complete masks at one objective, mapping 10x to a common grid."""
    if left.shape != right.shape:
        if left.shape[1] == 640:
            left = cv2.resize(left, (2560, 1920), interpolation=cv2.INTER_NEAREST)
        else:
            right = cv2.resize(right, (2560, 1920), interpolation=cv2.INTER_NEAREST)
    return {i: j for i, (j, _) in mutual(left, right, sizes(left), sizes(right)).items()}


def track_pairs(ids, masks, by_method):
    """Audit losses in both directions. Require a consistent three-way cycle."""
    links, retention = {}, []
    for m, n in combinations(METHODS, 2):
        mappings = [cross_method(left, right) for left, right in zip(masks[m], masks[n])]
        reverse = [{j: i for i, j in mapping.items()} for mapping in mappings]
        for src, dst, (lo, hi) in [(m, n, mappings), (n, m, reverse)]:
            # Counts refer to detections that have a reciprocal overlap match
            # with a source object on the same objective.
            n10, n40 = 0, 0
            preserved = {}
            for i, pair in by_method[src].items():
                j = pair["object_40"]
                n10 += i in lo
                n40 += j in hi
                if lo.get(i) in by_method[dst] and by_method[dst][lo[i]]["object_40"] == hi.get(j):
                    preserved[i] = lo[i]
            links[src, dst] = preserved
            total = len(by_method[src])
            retention.append(dict(**ids, source=src, target=dst, source_pairs=total,
                                  detected_10=n10, detected_40=n40, preserved=len(preserved),
                                  lost=total-len(preserved)))
    a, b, c = METHODS
    for i in by_method[a]:
        j, k = links[a, b].get(i), links[a, c].get(i)
        if j is not None and k is not None and links[b, c].get(j) == k:
            tag = f"{ids['image_id_40']}:{i}"
            for method, obj in zip(METHODS, (i, j, k)):
                by_method[method][obj]["stable_id"] = tag
    return retention


def ratio(a, b):
    return a / b if b else None


def errors(records):
    out = {}
    for key in ("iou", "delta_pct", "abs_delta_pct", "delta_um2", "abs_delta_um2"):
        x = [r[key] for r in records]
        out["median_" + key] = float(np.median(x)) if x else None
        out["mean_" + key] = float(np.mean(x)) if x else None
    out["p90_abs_delta_pct"] = float(np.percentile(
        [r["abs_delta_pct"] for r in records], 90)) if records else None
    return out


def statistics(counts, records):
    # n_* counts every object with at least one visible pixel in common, whereas
    # n_half_* requires at least half its area. Rates are fractions from 0 to 1.
    n = len(records)
    return dict(**counts, n_pairs=n,
                match_rate_10=ratio(n, counts["n_10"]),
                match_rate_40=ratio(n, counts["n_40"]),
                match_rate_half_10=ratio(n, counts["n_half_10"]),
                match_rate_half_40=ratio(n, counts["n_half_40"]),
                paired_fraction=ratio(2*n, counts["n_10"] + counts["n_40"]),
                **errors(records))


def aggregate(fields, pairs):
    rows = []
    for method in METHODS:
        for panel in ("all", "stable"):
            f = [x for x in fields if x["method"] == method and x["panel"] == panel]
            p = [x for x in pairs if x["method"] == method and (panel == "all" or x["stable_id"])]
            total = {k: sum(x[k] for x in f) for k in ("n_10", "n_40", "n_half_10", "n_half_40")}
            if len(p) != sum(x["n_pairs"] for x in f):
                raise ValueError("Inconsistent field totals")
            row = dict(method=method, panel=panel, n_fields=len(f),
                       n_fields_paired=sum(x["n_pairs"] > 0 for x in f),
                       **statistics(total, p))
            # These descriptive summaries weight each paired field once.
            for key in ("median_delta_pct", "median_abs_delta_pct", "median_iou"):
                values = [x[key] for x in f if x[key] is not None]
                row["field_" + key] = float(np.median(values)) if values else None
            rows.append(row)
    return rows


def write_csv(path, rows, columns=None):
    if columns is None:
        columns = list(rows[0])
    with path.open("w", encoding="utf-8", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def evaluate(registration, folders, output):
    with registration.open(encoding="utf-8-sig", newline="") as fp:
        accepted = [row for row in csv.DictReader(fp) if row["status"] == "accepted"]
    if not accepted or len({r["image_id_40"] for r in accepted}) != len(accepted):
        raise ValueError("Expected accepted registrations with unique x40 image IDs")
    fields, pairs, retention = [], [], []
    for row in accepted:
        ids = {key: row[key] for key in FIELD_KEYS}
        masks = {method: (read_mask(folder, ids["image_id_10"], 10),
                          read_mask(folder, ids["image_id_40"], 40))
                 for method, folder in folders.items()}
        geometry = {k: projection(row, k) for k in (1, 4)}
        counts, by_method = {}, {}
        for m in METHODS:
            counts[m], by_method[m] = within_method(*masks[m], geometry)
        retention.extend(track_pairs(ids, masks, by_method))
        for m in METHODS:
            matched = list(by_method[m].values())
            stable = [x for x in matched if x["stable_id"]]
            pairs.extend(dict(**ids, method=m, **x) for x in matched)
            for panel, subset in [("all", matched), ("stable", stable)]:
                fields.append(dict(**ids, method=m, panel=panel, **statistics(counts[m], subset)))
    summary = aggregate(fields, pairs)
    output.mkdir(parents=True, exist_ok=True)
    columns = [*FIELD_KEYS, "method", *PAIR_KEYS]
    write_csv(output / "pairs.csv", pairs, columns)
    write_csv(output / "stable.csv", [x for x in pairs if x["stable_id"]], columns)
    write_csv(output / "fields.csv", fields)
    write_csv(output / "retention.csv", retention)
    write_csv(output / "summary.csv", summary)
    return summary


def main():
    parser = argparse.ArgumentParser(description="Compare area measurements of the same granules.")
    for name in ("registration", "historical", "common", "robust", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    folders = dict(zip(METHODS, (args.historical, args.common, args.robust)))
    summary = evaluate(args.registration, folders, args.output)
    print("method        panel   fields  pairs    10x    40x     IoU    delta %   |delta| %")
    for row in summary:
        def fmt(key):
            return f"{row[key]:.3f}" if row[key] is not None else "NA"
        print(f"{row['method']:13} {row['panel']:6} {row['n_fields_paired']:3}/{row['n_fields']:<3}"
              f" {row['n_pairs']:6} {row['n_10']:6} {row['n_40']:6} {fmt('median_iou'):>7}"
              f" {fmt('median_delta_pct'):>10} {fmt('median_abs_delta_pct'):>11}")
    print(f"Median statistics. All tables are in {args.output}")


if __name__ == "__main__":
    main()
