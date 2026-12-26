"""Reproducible capture stress test on original images. Run from YamStaP.

python tests/stress_capture.py --method historical --jobs 3
python tests/stress_capture.py --method robust --jobs 3
python tests/stress_capture.py --duclos /path/to/AgroEcoDiv/pic --out out/local/stress_duclos

For each method, compare each perturbed field to the same unperturbed field
on that method's grid. The reference measures stability, not segmentation
accuracy. The perturbations are digital sensitivity tests, not calibrated
estimates of camera response. No JPEG is re-encoded.

Both methods require R with jpeg and png so they receive the same pixels.
The historical profile additionally needs EBImage. For each method,
*_fields.csv stores signed percentage changes relative to the control and
the median absolute area error of matched objects. Status "ok" means a
nonempty output was available for comparison, not that it passed all QC.
In *_summary.csv, each field and perturbation has equal weight. Failed
segmentations contribute zero overlap and are excluded from undefined
area and count changes. The "all_changes" rows omit identity controls.
"""
import argparse
import csv
import os
import shutil
import subprocess
import sys
import tempfile
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from statistics import median

import cv2
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
cv2.setNumThreads(1)
SEED = 20261226
CASES = ("control", "dark", "bright", "cast", "gradient", "vignette",
         "gamma_dark", "gamma_light", "noise", "blur", "combined")


def variants(image, key):
    """Apply each change separately to the same native 8-bit BGR image."""
    def noise(sigma, name):
        rng = np.random.default_rng(SEED + zlib.crc32((key + name).encode()))
        return rng.standard_normal(image.shape, dtype=np.float32) * sigma

    def clip(x):
        return np.clip(np.rint(x), 0, 255).astype(np.uint8)

    yield "control", image
    yield "dark", cv2.convertScaleAbs(image, alpha=0.65)
    yield "bright", cv2.convertScaleAbs(image, alpha=1.35)
    yield "cast", clip(image * np.array([1.22, 0.87, 0.90], np.float32))
    h, w = image.shape[:2]
    x = np.linspace(-1, 1, w, dtype=np.float32)[None, :, None]
    y = np.linspace(-1, 1, h, dtype=np.float32)[:, None, None]
    yield "gradient", clip(image * (1 + 0.36 * x))
    yield "vignette", clip(image * (1 - 0.26 * (x*x + y*y)))
    levels = np.arange(256, dtype=np.float64) / 255
    yield "gamma_dark", cv2.LUT(image, clip(255 * levels**1.4))
    yield "gamma_light", cv2.LUT(image, clip(255 * levels**0.72))
    yield "noise", clip(image + noise(7, "noise"))
    yield "blur", cv2.GaussianBlur(image, (0, 0), sigmaX=2.0)
    # Moderate, simultaneous changes in focus, intensity, colour and noise.
    mix = cv2.GaussianBlur(image, (0, 0), sigmaX=1.4)
    mix = cv2.LUT(mix, clip(255 * levels**1.16))
    gain = (0.95 + 0.20*x - 0.11*(x*x + y*y)) * np.array([1.12, 0.95, 0.90], np.float32)
    yield "combined", clip(mix * gain + noise(4, "combined"))


def area_px(labels):
    return np.bincount(labels.ravel())[1:]


def compare(ref, alt, scale):
    """Foreground IoU and one-to-one instance F1 at IoU >= 0.5.

    Two disjoint instances can meet that threshold against the same object
    only in an exact 50/50 tie. Match ties once in label order.
    """
    if alt.shape != ref.shape:
        raise ValueError("Perturbation changed the label grid")
    a, b = area_px(ref), area_px(alt)
    n0, n1 = np.count_nonzero(a), np.count_nonzero(b)
    if not n0 or not n1:
        raise ValueError("Empty reference or segmentation")
    common = (ref > 0) & (alt > 0)
    overlap = int(common.sum())
    stride = len(b) + 1
    pairs, cnt = np.unique(ref[common].astype(np.int64)*stride + alt[common],
                           return_counts=True)
    i, j = pairs // stride - 1, pairs % stride - 1
    iou = cnt / (a[i] + b[j] - cnt)
    ma, mb, errors = set(), set(), []
    for k in np.flatnonzero(iou >= 0.5):
        if i[k] not in ma and j[k] not in mb:
            ma.add(i[k])
            mb.add(j[k])
            errors.append(abs(b[j[k]] / a[i[k]] - 1) * 100)
    med0 = float(np.median(a[a > 0])) * scale**2
    med1 = float(np.median(b[b > 0])) * scale**2
    return dict(control_n=n0, n=n1, control_median_um2=med0, median_um2=med1,
                count_delta_pct=100*(n1/n0 - 1), area_delta_pct=100*(med1/med0 - 1),
                foreground_iou=overlap / (int(a.sum()+b.sum()) - overlap),
                matched_n=len(ma), instance_f1=2*len(ma)/(n0+n1),
                matched_abs_area_pct=median(errors) if errors else None)


def run_r(exe, *args):
    cmd = [exe, "--vanilla", ROOT / "tests/stress_capture.R", *args]
    p = subprocess.run(cmd, cwd=ROOT, capture_output=True)
    if p.returncode:
        raise RuntimeError(p.stderr.decode(errors="replace").strip())


def historical(info, folder, rscript, image):
    for case, out in variants(image, info["image_id"]):
        if case != "control" and not cv2.imwrite(str(folder / (case+".png")), out,
                                                [cv2.IMWRITE_PNG_COMPRESSION, 1]):
            raise OSError("Temporary PNG write failed")
    run_r(rscript, info["file"], info["objective"], folder)
    for case in CASES:
        error = folder / (case+".error")
        if error.exists():
            yield case, None, error.read_text(errors="replace").strip()
        else:
            labels = np.fromfile(folder / (case+".bin"), dtype="<u2").reshape(480, 640)
            yield case, labels, ""


def robust(info, image):
    from robust_segmentation import segment
    for case, out in variants(image, info["image_id"]):
        try:
            labels, _ = segment(out.copy(), float(info["um_per_px"]))
            labels = np.asarray(labels)
            expected = image.shape[:2] if info["objective"] == "x10" else (480, 640)
            if labels.shape != expected or labels.dtype.kind not in "ui" or np.min(labels) < 0:
                raise ValueError("Invalid robust label array")
            yield case, labels, ""
        except Exception as exc:
            yield case, None, str(exc)


def run_field(info, method, folder, rscript):
    key = info["image_id"]
    image = cv2.imread(str(folder / "control.png"), cv2.IMREAD_COLOR)
    if image is None or image.shape != (1920, 2560, 3):
        raise ValueError(f"{key} is not a full native AgroEcoDiv field")
    scale = 4*float(info["um_per_px"]) if method == "historical" else 0.44
    data = historical(info, folder, rscript, image) if method == "historical" else robust(info, image)
    ref = None
    rows = []
    for case, labels, error in data:
        row = dict(method=method, image_id=key, objective=info["objective"],
                   case=case, working_um_per_px=scale, status="ok", error="")
        if case == "control":
            ref = labels
        try:
            if error or ref is None or labels is None:
                raise ValueError(error or "Control unavailable")
            row.update(compare(ref, labels, scale))
        except Exception as exc:
            # Failed variants receive zero overlap scores. Count and area
            # deviations are undefined and are reported separately.
            row.update(status="failed", error=str(exc), foreground_iou=0., instance_f1=0.)
        rows.append(row)
    if tuple(r["case"] for r in rows) != CASES:
        raise RuntimeError("Missing or repeated perturbation")
    print(f"{method} {key}: {sum(r['status']=='ok' for r in rows)}/{len(rows)}", flush=True)
    return rows


def summary(data):
    for obj in ("all", "x10", "x40"):
        for case in ("all_changes", *CASES):
            rows = [r for r in data if (obj == "all" or r["objective"] == obj) and
                    (r["case"] != "control" if case == "all_changes" else r["case"] == case)]
            if not rows:
                continue
            ok = [r for r in rows if r["status"] == "ok"]
            result = dict(method=rows[0]["method"], objective=obj, case=case,
                          n=len(rows), failed=len(rows)-len(ok))
            for metric in ("foreground_iou", "instance_f1"):
                values = [r[metric] for r in rows]
                result["median_"+metric] = median(values)
                result["mean_"+metric] = float(np.mean(values))
                result["p10_"+metric] = float(np.quantile(values, .1))
            for metric in ("count_delta_pct", "area_delta_pct", "matched_abs_area_pct"):
                values = [abs(r[metric]) for r in ok if r[metric] is not None]
                result["median_abs_"+metric] = median(values) if values else None
                result["p90_abs_"+metric] = float(np.quantile(values, .9)) if values else None
            yield result


def write_csv(path, rows):
    columns = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def fields(duclos):
    if duclos:
        # Prespecified independent site with the same varieties and temperature.
        for var, temp in (("Belep", "xT60"), ("Florido", "T60")):
            for zoom in ("x10", "x40"):
                for i in range(1, 4):
                    key = f"Duclos_{var}_{temp}_{zoom}_p{i}"
                    file = (duclos / (key+".jpeg")).resolve(strict=True)
                    yield dict(file=file, image_id=key, objective=zoom,
                               um_per_px=0.44 if zoom == "x10" else 0.11)
    else:
        manifest = ROOT / "data/example/images.csv"
        with manifest.open(newline="", encoding="utf-8") as file:
            for row in csv.DictReader(file):
                row["file"] = (manifest.parent / row["file"]).resolve(strict=True)
                yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", choices=("historical", "robust", "both"), default="both")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--duclos", type=Path, help="Local archive pic directory, instead of Godet")
    parser.add_argument("--jobs", type=int, choices=range(1, 5), default=3)
    parser.add_argument("--rscript", default=os.getenv("RSCRIPT") or shutil.which("Rscript"))
    args = parser.parse_args()
    if not args.rscript and os.name == "nt":
        home = Path(os.environ.get("ProgramFiles", "C:/Program Files")) / "R"
        args.rscript = max(home.glob("R-*/bin/Rscript.exe"), default=None)
    if not args.rscript:
        parser.error("Provide --rscript PATH or put Rscript on PATH.")
    out = args.out or ROOT / "out/local" / ("stress_duclos" if args.duclos else "stress")
    out.mkdir(parents=True, exist_ok=True)
    manifest = list(fields(args.duclos))
    if len(manifest) != 12 or len({m["image_id"] for m in manifest}) != 12:
        raise ValueError("Expected 12 distinct fields")
    if any(m["file"].stem != m["image_id"] or m["objective"] not in ("x10", "x40")
           for m in manifest):
        raise ValueError("Expected original AgroEcoDiv file names and objectives.")
    with tempfile.TemporaryDirectory(prefix="yamstap-") as work:
        folders = [Path(work) / m["image_id"] for m in manifest]
        run_r(args.rscript, "--decode", work, *(m["file"] for m in manifest))
        methods = ["historical", "robust"] if args.method == "both" else [args.method]
        for method in methods:
            with ThreadPoolExecutor(max_workers=args.jobs) as pool:
                tasks = [pool.submit(run_field, m, method, d, args.rscript)
                         for m, d in zip(manifest, folders)]
                data = [row for task in tasks for row in task.result()]
            write_csv(out / f"{method}_fields.csv", data)
            stats = list(summary(data))
            write_csv(out / f"{method}_summary.csv", stats)
            print(stats[0], flush=True)


if __name__ == "__main__":
    main()
