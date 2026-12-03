"""
Makes a fake photo set from diffusion theory so the whole pipeline can be tested
before the real run. Known answer: D = 4.5e-10 m^2/s (each jar varies by about 10%).
Each photo gets its own brightness and a slightly non-linear camera response,
like a real phone over 3 days.

Run from the project folder:  python tests/make_fake_photos.py tests/fake
then:  cd tests/fake && python ../../analyse_group_photos.py
"""
import csv
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFilter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from release_theory import LOADED, WELLS, fraction_released  # noqa: E402

TRUE_D = 4.5e-10
TIMES = [0, 0.25, 0.5, 1, 2, 4, 8, 12, 24, 48, 72]
rng = np.random.default_rng(2611)

out = Path(sys.argv[1] if len(sys.argv) > 1 else "tests/fake")
(out / "photos").mkdir(parents=True, exist_ok=True)

names = ["CAL_0", "CAL_25", "CAL_50", "CAL_100"] + ["W2_rep1", "W1_rep1", "W3_rep1", "W2N_rep1", "W1_rep2",
                                                     "W3_rep2", "W2N_rep2", "W2_rep2", "W3_rep3", "W1_rep3",
                                                     "W2N_rep3", "W2_rep3", "W3C_rep1", "W3C_rep2", "W3C_rep3"]
GEL_G = {n: (0.50 if n.startswith(("W2N", "W3C")) else 1.00) for n in names if not n.startswith("CAL")}
jar_D = {n: TRUE_D * rng.normal(1, 0.10) for n in names if not n.startswith("CAL")}
W, H = 3600, 900
xs = np.linspace(0.05, 0.95, len(names))

with open(out / "jars.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["name", "x", "y", "gel_g"])
    for n, x in zip(names, xs):
        w.writerow([n, round(float(x), 4), 0.42, GEL_G.get(n, "")])

for t in TIMES:
    light = rng.uniform(0.78, 1.0)          # daylight / exposure changes
    gamma = rng.uniform(0.9, 1.1)            # camera tone curve changes
    im = Image.new("RGB", (W, H), tuple(int(c * light) for c in (245, 243, 238)))
    d = ImageDraw.Draw(im)
    for n, x in zip(names, xs):
        pct = float(n.split("_")[1]) if n.startswith("CAL") else \
            100 * GEL_G[n] * float(fraction_released(t, WELLS[n.split("_")[0]], jar_D[n], LOADED.get(n.split("_")[0])))
        A = 0.9 * pct / 100                  # absorbance of a full dose across the jar, red light
        r = 245 * light * (10 ** -A) ** gamma
        g = 243 * light * (10 ** (-0.25 * A)) ** gamma
        b = 238 * light * (10 ** (-0.05 * A))
        cx, jw = int(x * W), int(0.04 * W)
        d.rectangle([cx - jw // 2, int(0.15 * H), cx + jw // 2, int(0.85 * H)], fill=(int(r), int(g), int(b)),
                    outline=(180, 180, 180), width=3)
        d.rectangle([cx - 30, int(0.80 * H), cx + 30, int(0.85 * H)], fill=(230, 230, 230))  # the cup
    arr = np.asarray(im.filter(ImageFilter.GaussianBlur(1.5)), dtype=float)
    arr += rng.normal(0, 3.0, arr.shape)     # sensor noise
    Image.fromarray(np.clip(arr, 0, 255).astype(np.uint8)).save(out / "photos" / f"{t:g}.jpg", quality=90)

with open(out / "true_D.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["jar", "true_D_e-10"])
    for n, D in jar_D.items():
        w.writerow([n, round(D * 1e10, 2)])
print(f"Wrote {len(TIMES)} fake photos to {out}/photos, plus jars.csv and true_D.csv")
