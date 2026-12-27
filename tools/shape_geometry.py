"""Dimensionless silhouette measurements for QC and shape screening."""
import cv2 as cv
import numpy as np


FEATURES = ("solidity", "notch_depth", "triangle_fill", "box_fill",
            "radial_cv", "harmonic_3", "harmonic_4", "harmonic_5", "harmonic_6")
COLUMNS = ("image_id", "object_id", "component_id", "parts", "cluster_alert", *FEATURES)


def geometry(binary):
    """Describe the outline without assuming a particular orientation or size."""
    contours, _ = cv.findContours(binary.astype(np.uint8), cv.RETR_EXTERNAL, cv.CHAIN_APPROX_NONE)
    contour = max(contours, key=cv.contourArea)
    area = cv.contourArea(contour)
    if area <= 0:
        raise ValueError("Degenerate object. Check pixel pitch and area floor.")
    hull = cv.convexHull(contour)
    solidity = area / cv.contourArea(hull)
    # Distance to the convex envelope, normalised by equivalent radius.
    # Convexity defects can fail on self-touching raster contours.
    try:
        defects = cv.convexityDefects(contour, cv.convexHull(contour, returnPoints=False))
        depth = float(defects[:, 0, 3].max()) / 256 if defects is not None else 0.0
    except cv.error:
        depth = max(cv.pointPolygonTest(hull, tuple(map(float, p)), True)
                    for p in contour[:, 0])
    notch = depth / np.sqrt(area / np.pi)
    # Fit the convex hull. Enclosing triangle and rectangle detect broad facets.
    triangle = cv.minEnclosingTriangle(hull)[0]
    width, height = cv.minAreaRect(hull)[1]
    # Remove elongation using the area covariance, then sample the convex
    # radial profile uniformly in angle. Fourier magnitudes ignore rotation.
    m = cv.moments(contour)
    center = np.array([m["m10"], m["m01"]]) / area
    cov = np.array([[m["mu20"], m["mu11"]], [m["mu11"], m["mu02"]]]) / area
    values, vectors = np.linalg.eigh(cov)
    xy = ((hull[:, 0] - center) @ vectors) / np.sqrt(np.maximum(values, 1e-8))
    # Sample each straight edge, not just vertices. Linear interpolation between
    # corner radii alone would turn a regular polygon into a circle.
    p = xy[:, None, :] + (np.roll(xy, -1, axis=0) - xy)[:, None, :] * (
        np.arange(24)[None, :, None] / 24)
    x, y = p.reshape(-1, 2).T
    angles = np.arange(128) * (2 * np.pi / 128)
    radius = np.interp(angles, np.arctan2(y, x), np.hypot(x, y), period=2*np.pi)
    radius /= radius.mean()
    harmonics = np.abs(np.fft.rfft(radius)[3:7]) * (2 / len(radius))
    return dict(zip(FEATURES, map(float, (solidity, notch, area / triangle,
                                        area / (width * height), radius.std(), *harmonics))))


def describe(binary, object_id, component_id, parts):
    features = geometry(binary)
    alerts = []
    if parts > 1:
        alerts.append("split")
    if features["solidity"] < 0.92 and features["notch_depth"] > 0.22:
        alerts.append("possible_merge")
    return dict(object_id=object_id, component_id=int(component_id),
                parts=parts, cluster_alert="|".join(alerts) or "none", **features)
