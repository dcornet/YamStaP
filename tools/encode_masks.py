"""Convert reference masks written by tools/reference_masks.R into 16-bit PNG."""
from pathlib import Path
import sys
import cv2
import numpy as np


def encode(folder, output):
    for profile in ("historical", "common"):
        dest = output / profile
        dest.mkdir(exist_ok=True, parents=True)
        for src in (folder / profile).glob("*.bin"):
            raw = np.fromfile(src, dtype="<u2")
            shape = (480, 640) if raw.size == 480 * 640 else (1920, 2560)
            image = raw.reshape(shape)
            if not cv2.imwrite(str(dest / (src.stem + ".png")), image):
                raise OSError(f"Cannot write {src.stem}")


if __name__ == "__main__":
    encode(Path(sys.argv[1]), Path(sys.argv[2]))
