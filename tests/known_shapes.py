"""Run with python -B tests/known_shapes.py. All reference images stay in memory.

These checks target the geometry of the segmentation, not biological accuracy.
Coordinates are in pixels of the 0.44 um working grid. The same specimen is
rendered at two native pitches, independently of the segmentation code.
"""

from pathlib import Path
import sys

import cv2
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from robust_segmentation import segment


STEP = 0.44
WIDTH, HEIGHT = 640, 480
SCALE = 4
BLUR_UM = 0.55
# Each shape specifies centre, radii, rotation in degrees and a radial harmonic.
# A small third or fifth harmonic gives rounded triangular or angular silhouettes.
SINGLES = [
    (84, 100, 19, 15, 17, 0),   # ~173 um², above the 100 um² minimum
    (224, 120, 47, 22, 38, 0),
    (386, 98, 30, 30, 0, 0),
    (525, 144, 37, 31, 24, 3),
    (169, 320, 36, 32, -25, 5),
]
LARGE = (467, 335, 92, 75, 12, 0)  # >20 times as large as the smallest target
REJECT = [
    (54, 236, 8, 8, 0, 0),      # ~39 um², below the minimum
    (4, 385, 38, 28, 0, 0),     # cut by the left frame
    (352, 471, 40, 35, 18, 0),  # cut by the bottom frame
]
PAIR = [(124, 200, 36, 31, 0, 0), (182, 203, 32, 32, 0, 0)]
CLUSTER = [
    (365, 270, 35, 32, 0, 0),
    (423, 253, 33, 33, 0, 0),
    (478, 270, 35, 32, 0, 0),
]


def silhouette(shapes):
    """Rasterise a physical silhouette at the finer acquisition pitch."""
    mask = np.zeros((HEIGHT * SCALE, WIDTH * SCALE), np.uint8)
    theta = np.linspace(0, 2 * np.pi, 360, endpoint=False)
    for x, y, a, b, angle, order in shapes:
        radius = 1 + 0.105 * np.cos(order * theta) if order else 1
        dx, dy = radius * a * np.cos(theta), radius * b * np.sin(theta)
        c, s = np.cos(np.deg2rad(angle)), np.sin(np.deg2rad(angle))
        points = np.column_stack((x + c * dx - s * dy, y + s * dx + c * dy))
        cv2.fillPoly(mask, [np.rint((points + 0.5) * SCALE - 0.5).astype(np.int32)], 255)
    return mask


def reference(shapes):
    fine = silhouette(shapes)
    return cv2.resize(fine, (WIDTH, HEIGHT), interpolation=cv2.INTER_AREA) >= 128


def image(shapes, pitch, slope):
    # Fixed optical blur in micrometres, then pixel integration and detector noise.
    m = cv2.GaussianBlur(silhouette(shapes), (0, 0), BLUR_UM / (STEP / SCALE))
    factor = round(STEP / pitch)
    w, h = WIDTH * factor, HEIGHT * factor
    alpha = cv2.resize(m, (w, h), interpolation=cv2.INTER_AREA).astype(np.float32) / 255
    x = np.linspace(-1, 1, w, dtype=np.float32)[None, :]
    y = np.linspace(-1, 1, h, dtype=np.float32)[:, None]
    light = 0.94 + slope * (0.75 * x + 0.25 * y) - 0.04 * (x*x + y*y)
    rng = np.random.default_rng(2023 + factor)
    noise = rng.standard_normal((h, w), dtype=np.float32) * 2.5
    bgr = np.empty((h, w, 3), np.uint8)
    for i, (bg, fg) in enumerate([(18, 16), (188, 52), (243, 83)]):
        bgr[:, :, i] = np.clip((bg + (fg - bg) * alpha) * light + noise, 0, 255)
    return bgr


def compare(actual, target, tolerance_px, context):
    # Symmetric difference divided by perimeter approximates mean contour error.
    # This penalises displaced shapes even when their measured areas coincide.
    outlines, _ = cv2.findContours(target.astype(np.uint8), cv2.RETR_EXTERNAL,
                                   cv2.CHAIN_APPROX_NONE)
    perimeter = sum(cv2.arcLength(c, True) for c in outlines)
    error_px = np.count_nonzero(actual ^ target) / perimeter
    assert error_px <= tolerance_px, f"{context}: boundary error {error_px:.2f} px"
    return error_px


def run(groups, pitch, slope, rejected=()):
    accepted = [item for group in groups for item in group]
    bgr = image(accepted + list(rejected), pitch, slope)
    records = []
    labels, qc = segment(bgr, pitch, instances=records)
    desc = f"pitch {pitch}, slope {slope}, {len(accepted)} targets"
    assert labels.dtype == np.uint16 and labels.shape == (HEIGHT, WIDTH), desc
    ids = [labels[y, x] for x, y, *_ in accepted]
    found = np.unique(labels[labels > 0])
    assert len(found) == len(accepted), f"{desc}: found {len(found)}, QC {qc}"
    assert [r["object_id"] for r in records] == list(range(1, len(found)+1))
    if groups == [PAIR, CLUSTER]:
        assert qc["clusters_split"] == 2 and qc["split_objects"] == 5
        assert qc["status"] == "review" and "cluster_split" in qc["flags"]
        assert sorted(r["parts"] for r in records) == [2, 2, 3, 3, 3]
        assert len({r["component_id"] for r in records}) == 2
        assert all("split" in r["cluster_alert"] for r in records)
    elif groups:
        assert not qc["cluster_objects"], f"False cluster alert {qc}"
    assert set(ids) == set(found), f"{desc}: lost or merged centres {ids}"
    assert all(labels[y, x] == 0 for x, y, *_ in rejected), f"{desc}: false positives"
    if not groups:
        assert qc["status"] == "empty", f"{desc}: QC {qc}"
        return []

    # For overlaps, test separation at known centres and compare the visible
    # union. Individual boundaries within the overlap are unobservable.
    masks = []
    errors = []
    for group in groups:
        observed = np.isin(labels, [labels[y, x] for x, y, *_ in group])
        truth = reference(group)
        # Allow one half-width at half maximum of the optical blur plus rounding.
        errors.append(compare(observed, truth, 2, f"{desc}, {group[0][:2]}"))
        masks.append(observed)
    print(f"{desc}: max boundary error {max(errors):.2f} working pixels")
    return masks


def main():
    singles = [[s] for s in SINGLES]
    baseline = run(singles, STEP, 0, REJECT)
    scenarios = [
        ("larger neighbour", run(singles + [[LARGE]], STEP, 0, REJECT)),
        ("uneven illumination", run(singles, STEP, 0.20, REJECT)),
        ("finer pitch", run(singles, STEP / SCALE, 0, REJECT)),
    ]
    for name, result in scenarios:
        for i, base in enumerate(baseline):
            compare(result[i], base, 1, f"{name}, object {i+1}")
    for pitch in (STEP, STEP / SCALE):
        run([PAIR, CLUSTER], pitch, -0.15)
        run([], pitch, 0.15)
    # More than half the field is granules. A whole-image MAD will estimate
    # particle contrast as noise and can reject this entire field.
    dense = [[(x, y, 34, 33, 0, 0)] for x in range(41, 630, 79)
             for y in range(42, 460, 78)]
    run(dense, STEP, 0.12)
    # Suppress the split deliberately. The unresolved waist must still warn.
    records = []
    _, qc = segment(image(PAIR, STEP, 0), STEP, prominence_um=50, instances=records)
    assert qc["possible_merges"] == 1 and qc["clusters_split"] == 0
    assert records[0]["cluster_alert"] == "possible_merge"
    for level in (0, 130, 255):
        labels, qc = segment(np.full((480, 640), level, np.uint8), STEP)
        assert qc["status"] == "empty" and not labels.any()
    bgr = image(SINGLES, STEP, 0)
    labels, qc = segment(bgr, STEP)
    inverted, _ = segment(255 - bgr[:, :, 1], STEP, dark=False)
    np.testing.assert_array_equal(labels, inverted)
    for invalid in (0, -0.44, float("nan")):
        try:
            segment(bgr, invalid)
        except ValueError:
            continue
        raise AssertionError("Invalid pitch accepted")
    print("Known-shape checks passed.")


if __name__ == "__main__":
    main()
