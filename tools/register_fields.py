"""Locate overlapping AgroEcoDiv fields independently of the granule measurements.

Run from the repository root with Python 3, NumPy and OpenCV (opencv-python).
By default only the 12 bundled images are read. To process a local archive use
    python tools/register_fields.py --manifest out/local/AgroEcoDiv/images.csv

For each x40 field, search all x10 fields from its site, genotype and temperature.
A full field and a central crop provide candidate translations. An affine ECC
fit refines each of the three most promising candidates. Initial alignment uses
the nominal 4:1 lens ratio, so this is a local check, not an absolute calibration.
No bound on the fitted magnification is used as an acceptance criterion.

The pixel centres are zero-based. The six affine coefficients map the 640 x 480
working grid of the x40 field into the native 2560 x 1920 image of the x10 field:
    u = a*x + b*y + tx
    v = c*x + d*y + ty
For R's one-based working grids, first subtract 1 from x40 indices. Then convert
(u,v) to x10 working indices with 1 + ((u,v) - 1.5)/4, accounting for the centres
of the 4 x 4 pixel blocks. Only use accepted transforms to match granules.
"""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import cv2 as cv
import numpy as np


COLUMNS = [
    "image_id_40", "image_id_10", "score", "second_score", "margin",
    "overlap", "scale_ratio", "a", "b", "tx", "c", "d", "ty", "status",
    "n_support", "second_id_10",
]


def read_field(path, objective):
    """Return coarse and fine versions of a soft, dark-foreground mask."""
    raw = cv.imread(str(path), cv.IMREAD_GRAYSCALE)
    if raw is None or raw.shape != (1920, 2560):
        raise ValueError(f"Expected a 2560 x 1920 JPEG at {path}")
    if objective == "x40":
        raw = cv.resize(raw, (640, 480), interpolation=cv.INTER_AREA)
    _, binary = cv.threshold(raw, 0, 1, cv.THRESH_BINARY_INV | cv.THRESH_OTSU)
    mask = cv.GaussianBlur(binary.astype("float32"), (9, 9), 1.6)
    return mask, cv.resize(mask, None, fx=0.25, fy=0.25, interpolation=cv.INTER_AREA)


def coarse_candidates(low, high):
    """Propose distinct translations from the full template and its inner 60%."""
    padded = cv.copyMakeBorder(low, 48, 48, 64, 64, cv.BORDER_CONSTANT)
    area = cv.integral(padded, sdepth=cv.CV_64F)
    candidates = []
    for dx, dy in [(0, 0), (32, 24)]:
        template = high[dy:120-dy, dx:160-dx]
        if template.std() < 0.08:
            continue
        h, w = template.shape
        # Normalized correlation can be unstable for nearly empty windows.
        total = area[h:, w:] + area[:-h, :-w] - area[h:, :-w] - area[:-h, w:]
        scores = cv.matchTemplate(padded, template, cv.TM_CCOEFF_NORMED)
        scores[total < 0.3 * float(template.sum())] = -1
        for _ in range(3):
            _, peak, _, (i, j) = cv.minMaxLoc(scores)
            if peak < 0.05:
                break
            candidates.append((peak, 4*(i - 64 - dx), 4*(j - 48 - dy)))
            scores[max(0, j-12):j+13, max(0, i-12):i+13] = -1
    seen = []
    for _, x, y in sorted(candidates, reverse=True):
        if not any(max(abs(x-u), abs(y-v)) < 45 for u, v in seen):
            seen.append((x, y))
            yield x, y


def compare(low, high, x, y, affine=None):
    """Correlate the common rectangle. Report its fraction of the x40 field."""
    x0, y0 = max(0, -x), max(0, -y)
    x1, y1 = min(640, 2560-x), min(480, 1920-y)
    overlap = (x1-x0)*(y1-y0)/(640*480)
    if overlap < 0.40:
        return None
    h = high[y0:y1, x0:x1]
    l = low[y+y0:y+y1, x+x0:x+x1]
    if affine is not None:
        w = affine.copy()
        delta = np.array([x0, y0], dtype="float32")
        w[:, 2] = w[:, 2] - [x, y] + (w[:, :2] - np.eye(2)) @ delta
        l = cv.warpAffine(l, w, (h.shape[1], h.shape[0]),
                          flags=cv.INTER_LINEAR | cv.WARP_INVERSE_MAP)
        # Discard the resampling boundary.
        h, l = h[5:-5, 5:-5], l[5:-5, 5:-5]
    if h.std() < 0.06 or l.std() < 0.06:
        return None
    score = float(((h-h.mean())*(l-l.mean())).mean()/(h.std()*l.std()))
    return score, overlap, h, l, x0, y0


def stable(linear):
    """Reject reflection, severe anisotropy and rotation, allowing uniform scale."""
    if not np.isfinite(linear).all() or np.linalg.det(linear) <= 0:
        return False
    angle = np.arctan2(linear[1, 0]-linear[0, 1], linear[0, 0]+linear[1, 1])
    return np.linalg.cond(linear) <= 1.15 and abs(angle) <= np.deg2rad(7)


def refine(low, high, x, y):
    score, overlap, h, l, x0, y0 = compare(low, high, x, y)
    mat = np.array([[1., 0., x], [0., 1., y]], dtype="float32")
    ratio = None
    if score > 0.55:
        criteria = (cv.TERM_CRITERIA_EPS | cv.TERM_CRITERIA_COUNT, 50, 1.e-7)
        try:
            _, w = cv.findTransformECC(h, l, np.eye(2, 3, dtype="float32"),
                                       cv.MOTION_AFFINE, criteria, None, 5)
        except cv.error:
            # OpenCV reports non-convergence for some unrelated fields.
            w = None
        if w is not None and stable(w[:, :2]):
            w[:, 2] += [x, y] - (w[:, :2] - np.eye(2)) @ np.array([x0, y0])
            fit = compare(low, high, x, y, w)
            if fit is not None:
                mat = w
                score, overlap, h, l = fit[:4]
                ratio = 4 / np.sqrt(np.linalg.det(mat[:, :2]))

    # A single round granule can produce a high correlation by chance. Count
    # substantial components for which the opposite mask covers at least 65%.
    _, lab, stats, _ = cv.connectedComponentsWithStats((h > 0.5).astype("uint8"))
    area = stats[1:, cv.CC_STAT_AREA]
    inter = np.bincount(lab[l > 0.5].ravel(), minlength=len(stats))[1:]
    count = int(((area >= 650) & (inter >= 0.65 * area)).sum())
    return score, overlap, count, ratio, mat


def find_match(high, lows):
    candidates = []
    for ident, (low, small) in lows.items():
        for x, y in coarse_candidates(small, high[1]):
            initial = compare(low, high[0], x, y)
            if initial is not None:
                candidates.append((initial[0], ident, x, y))
    if not candidates:
        return dict(status="rejected")

    evaluations = []
    for _, ident, x, y in sorted(candidates, reverse=True)[:3]:
        score, overlap, count, ratio, mat = refine(lows[ident][0], high[0], x, y)
        evaluations.append((score, ident, overlap, count, ratio, mat))
    evaluations.sort(key=lambda t: -t[0])
    score, ident, overlap, count, ratio, mat = evaluations[0]
    second, runner_up = evaluations[1][:2] if len(evaluations) > 1 else (0, "")

    # These are screening thresholds, not tests of biological significance.
    status = "ambiguous" if score >= 0.65 else "rejected"
    if (ratio is not None and score >= 0.84 and score-second >= 0.12
            and count >= 3 and overlap >= 0.60):
        status = "accepted"
    return dict(image_id_10=ident, score=score, second_score=second,
                margin=score-second, overlap=overlap, scale_ratio=ratio,
                a=mat[0, 0], b=mat[0, 1], tx=mat[0, 2],
                c=mat[1, 0], d=mat[1, 1], ty=mat[1, 2],
                status=status, n_support=count, second_id_10=runner_up)


def register(manifest):
    groups = defaultdict(list)
    ids = set()
    with manifest.open(encoding="utf-8-sig", newline="") as fp:
        for row in csv.DictReader(fp):
            ident = row["image_id"]
            if ident in ids or row["objective"] not in ("x10", "x40"):
                raise ValueError(f"Check image ID and objective for {ident}")
            ids.add(ident)
            groups[row["site"], row["temperature_C"], row["genotype"]].append(row)

    for key in sorted(groups):
        series = groups[key]
        lows = {row["image_id"]: read_field(manifest.parent / row["file"], "x10")
                for row in series if row["objective"] == "x10"}
        for row in series:
            if row["objective"] == "x40":
                high = read_field(manifest.parent / row["file"], "x40")
                yield dict(image_id_40=row["image_id"], **find_match(high, lows))


def main():
    parser = argparse.ArgumentParser(description="Register paired AgroEcoDiv microscope fields.")
    parser.add_argument("--manifest", type=Path, default=Path("data/example/images.csv"))
    parser.add_argument("--output", type=Path, default=Path("out/local/registration.csv"))
    args = parser.parse_args()
    if args.manifest.resolve() == args.output.resolve() or args.output.suffix.lower() != ".csv":
        parser.error("Choose an output CSV distinct from the manifest.")
    cv.setNumThreads(2)
    rows = list(register(args.manifest))
    if not rows:
        parser.error("No x40 fields in the manifest.")
    args.output.parent.mkdir(exist_ok=True, parents=True)
    with args.output.open("w", encoding="utf-8", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    for status in ("accepted", "ambiguous", "rejected"):
        print(f"{status}: {sum(r['status'] == status for r in rows)}")
    print(f"Registration results saved to {args.output}")


if __name__ == "__main__":
    main()
