#!/usr/bin/env python3
"""
bead_analysis.py - release curves from the Pi photos, fitted with diffusion out of a sphere.

One run = one stirred jar of beads. Folder layout (pi_capture.py makes it):
    run1/cal/0.jpg, cal/25.jpg, cal/50.jpg, cal/100.jpg   calibration jars, same spot, same camera lock
    run1/photos/0.000.jpg, 0.250.jpg ...                    the run
    run1/times.csv                                          real capture times
    run1/run.txt                                            radius_mm=1.5   (mean bead radius)
                                                            box=0.50,0.40,0.04   (x, y, half-size as fractions)

Commands:
    python3 bead_analysis.py check run1        draws the box on the first photo -> run1/check.jpg
    python3 bead_analysis.py fit run1          release curve + fit -> run1/release.csv, run1/fit.txt, run1/fit.png
    python3 bead_analysis.py compare run1 run2 run3 ...
                                               t50 against radius^2 across runs -> compare.png, compare.csv

The model: dye starts evenly through a sphere of radius a and leaves into well-stirred water,
    F(t) = f_inf * [1 - (6/pi^2) * sum_n exp(-n^2 pi^2 D t / a^2) / n^2]
f_inf is the share of the dose that ever comes out (below 1 if the gel binds some dye).
Half of the releasable dose is out at D t / a^2 = 0.0305, so t50 grows with a^2.
"""
import csv
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

CHANNEL = 0                 # red: blue dyes absorb red light, so red darkens most
SPHERE_T50 = 0.030546       # D * t50 / a^2 at half release (checked numerically)
N_TERMS = 200


def sphere_fraction(t_s, D, a_m):
    tau = np.atleast_1d(np.asarray(t_s, float)) * D / a_m ** 2
    n = np.arange(1, N_TERMS + 1)[:, None]
    s = (np.exp(-(n ** 2) * np.pi ** 2 * tau) / n ** 2).sum(0)
    return np.clip(1 - 6 / np.pi ** 2 * s, 0, 1)


def read_run(folder):
    cfg = {}
    for line in (folder / "run.txt").read_text().splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            cfg[k.strip()] = v.strip()
    x, y, h = (float(v) for v in cfg["box"].split(","))
    return float(cfg["radius_mm"]) / 1000, (x, y, h)


def box_px(im, box):
    x, y, h = box
    w, H = im.size
    s = h * w
    return int(x * w - s), int(y * H - s), int(x * w + s), int(y * H + s)


def absorbance(path, box):
    im = Image.open(path).convert("RGB")
    px = np.asarray(im.crop(box_px(im, box)), float)[:, :, CHANNEL]
    return -np.log10(max(float(np.median(px)), 1.0) / 255.0)


def calibration(folder, box):
    pts = sorted((float(p.stem), absorbance(p, box)) for p in (folder / "cal").glob("*.jpg"))
    if len(pts) < 3:
        sys.exit("Need at least 3 calibration photos in cal/ (e.g. 0.jpg, 50.jpg, 100.jpg)")
    pct, A = np.array(pts).T
    if np.any(np.diff(A) <= 0):
        print("Warning: calibration absorbance does not rise with dye; check the box and lighting.")
    return lambda a: np.interp(a, A, pct, left=0, right=None)


def release_curve(folder):
    a_m, box = read_run(folder)
    to_pct = calibration(folder, box)
    times = {}
    with open(folder / "times.csv", newline="", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            times[r["file"].strip()] = float(r["minutes"])
    rows = []
    for p in sorted((folder / "photos").glob("*.jpg"), key=lambda p: float(p.stem)):
        t_min = times.get(p.name, float(p.stem))
        rows.append((t_min, float(to_pct(absorbance(p, box)))))
    return a_m, np.array(rows)


def fit(t_s, frac, a_m):
    """Grid then refine over log D; f_inf solved exactly by least squares at each D."""
    def sse(logD):
        g = sphere_fraction(t_s, 10 ** logD, a_m)
        f_inf = float(np.clip((g @ frac) / max(g @ g, 1e-12), 0.05, 1.2))
        return ((frac - f_inf * g) ** 2).sum(), f_inf
    grid = np.linspace(-13, -7, 241)
    best = grid[np.argmin([sse(g)[0] for g in grid])]
    fine = np.linspace(best - 0.05, best + 0.05, 201)
    logD = fine[np.argmin([sse(g)[0] for g in fine])]
    err, f_inf = sse(logD)
    rmse = float(np.sqrt(err / len(frac)))
    return 10 ** logD, f_inf, rmse


def cmd_check(folder):
    _, box = read_run(folder)
    first = min((folder / "photos").glob("*.jpg"), key=lambda p: float(p.stem))
    im = Image.open(first).convert("RGB")
    ImageDraw.Draw(im).rectangle(box_px(im, box), outline=(255, 0, 0), width=4)
    im.save(folder / "check.jpg")
    print(f"Wrote {folder / 'check.jpg'}. The box must sit in clear water, above the beads and stir bar.")


def cmd_fit(folder):
    a_m, data = release_curve(folder)
    t_s, frac = data[:, 0] * 60, data[:, 1] / 100
    D, f_inf, rmse = fit(t_s, frac, a_m)
    t50_min = SPHERE_T50 * a_m ** 2 / D / 60
    with open(folder / "release.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["minutes", "pct_released", "pct_model"])
        for (tm, p), m in zip(data, f_inf * sphere_fraction(t_s, D, a_m) * 100):
            w.writerow([f"{tm:.3f}", f"{p:.2f}", f"{m:.2f}"])
    summary = (f"radius_mm={a_m * 1000:.3f}\nD_m2_per_s={D:.3e}\nf_inf={f_inf:.3f}\n"
               f"t50_min={t50_min:.2f}\nrmse_pct={rmse * 100:.2f}\n")
    (folder / "fit.txt").write_text(summary)
    print(summary, end="")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    tt = np.linspace(0, t_s.max(), 400)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(data[:, 0], data[:, 1], "o", ms=3, color="#1f4e79", label="measured")
    ax.plot(tt / 60, f_inf * sphere_fraction(tt, D, a_m) * 100, color="#c0392b",
            label=f"sphere fit, D = {D:.2e} m²/s")
    ax.set_xlabel("minutes in water")
    ax.set_ylabel("% of dose released")
    ax.set_title(f"{folder.name}: beads of radius {a_m * 1000:.2f} mm", loc="left")
    ax.legend(frameon=False)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(folder / "fit.png", dpi=160)


def cmd_compare(folders):
    rows = []
    for folder in folders:
        vals = dict(l.split("=") for l in (folder / "fit.txt").read_text().split())
        rows.append((folder.name, float(vals["radius_mm"]), float(vals["t50_min"]), float(vals["D_m2_per_s"])))
    names, r_mm, t50, D = zip(*rows)
    a2 = (np.array(r_mm) / 1000) ** 2
    t50_s = np.array(t50) * 60
    slope = float(a2 @ t50_s / (a2 @ a2))            # t50 = slope * a^2, line through zero
    D_all = SPHERE_T50 / slope
    week_r_mm = np.sqrt(3.5 * 86400 / slope) * 1000  # radius whose t50 is half a week
    inj_r_mm = 0.05
    inj_t50_s = slope * (inj_r_mm / 1000) ** 2
    with open("compare.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["run", "radius_mm", "t50_min", "D_m2_per_s"])
        w.writerows(rows)
    print(f"Pooled D from t50 vs a^2: {D_all:.2e} m^2/s")
    print(f"Bead radius for t50 = 3.5 days by diffusion alone: {week_r_mm:.0f} mm")
    print(f"Injectable bead (radius {inj_r_mm} mm): t50 = {inj_t50_s:.3f} s")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(np.array(r_mm) ** 2, t50, "o", color="#1f4e79")
    xx = np.linspace(0, max(r_mm) ** 2 * 1.1, 50)
    ax.plot(xx, slope * (xx / 1e6) / 60, color="#c0392b", label=f"t50 ∝ a², D = {D_all:.2e} m²/s")
    for n, x, y in zip(names, np.array(r_mm) ** 2, t50):
        ax.annotate(n, (x, y), textcoords="offset points", xytext=(4, 4), fontsize=8)
    ax.set_xlabel("bead radius² (mm²)")
    ax.set_ylabel("time to half release (min)")
    ax.legend(frameon=False)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig("compare.png", dpi=160)


if __name__ == "__main__":
    if len(sys.argv) < 3 or sys.argv[1] not in ("check", "fit", "compare"):
        sys.exit(__doc__)
    cmd, args = sys.argv[1], [Path(a) for a in sys.argv[2:]]
    {"check": lambda: cmd_check(args[0]), "fit": lambda: cmd_fit(args[0]),
     "compare": lambda: cmd_compare(args)}[cmd]()
