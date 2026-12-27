"""Check repeated watershed assignments on a real Florido cluster."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys

import cv2 as cv
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from robust_segmentation import read_field, segment


def main():
    key = "Godet_Florido_T60_x10_p1"
    cv.setNumThreads(1)
    image = read_field(ROOT / "data/example/images" / (key + ".jpeg"))

    def run(_):
        labels, _ = segment(image, 0.44)
        return labels

    reference = run(0)
    with ThreadPoolExecutor(3) as pool:
        for index, result in enumerate(pool.map(run, range(9))):
            np.testing.assert_array_equal(reference, result, err_msg=f"Repetition {index + 1}")
    print("Florido returned identical labels in 10 serial and parallel runs.")


if __name__ == "__main__":
    main()
