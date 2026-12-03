"""
analyse_group_photos.py - release curves from ONE photo of all jars per time point.

Every photo contains the calibration jars (CAL_0, CAL_25, CAL_50, CAL_100 ...), so
each photo calibrates itself. That cancels out changes in daylight and phone
exposure over 72 hours.

Files it needs:
  photos/0.jpg, photos/0.25.jpg, photos/0.5.jpg ... named by planned hours in water
  times.csv  (optional) if a photo was late:   file,hours
                                               24.jpg,25.3
  jars.csv   one line per jar:
      name,x,y
      CAL_0,0.06,0.45       <- calibration jars must be called CAL_<percent>
      CAL_25,0.13,0.45
      CAL_50,0.20,0.45
      CAL_100,0.27,0.45
      W1_rep1,0.34,0.45     <- <cup>_<anything>; cup must be W1, W2, W2N, W3 or W3C
      ...                      x, y = centre of the box as a fraction of photo width/height
  4th column gel_g (weighed gel in each test cup) corrects for differences in
  fill. Leave it blank for the calibration jars. REQUIRED for W2N and W3C cups,
  which hold only about 0.5 g of dye gel.

  Put the boxes in the stirred water, well ABOVE the cups and below the surface,
  at the same height on every jar.

Step 1, check the boxes land on the jars:
      python analyse_group_photos.py check
  -> results/check.jpg with a box drawn on each jar. Move x/y until right.
Step 2, analyse:
      python analyse_group_photos.py
  -> results/release_curves.csv   every jar, every time
     results/summary.csv          one row per jar (lag, t50, D fitted ...)
     results/shape_summary.csv    one row per cup shape (mean and range of 3 repeats)
     results/curves.png           measured points + best-fit diffusion curves

Needs: pip install numpy pillow matplotlib
"""
import csv
import math
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from release_theory import LOADED, WELLS, fit_D, fraction_released, t50_numeric

BOX = 0.02           # half-width of each measuring box, as a fraction of photo width
CHANNEL = 0          # 0 = red channel (use for BLUE dye), 1 = green (for RED dye)
LAG_THRESHOLD = 5.0  # % released that counts as "started"
PHOTOS = Path("photos")
OUT = Path("results")
COLOURS = {"W1": "#c0392b", "W2": "#d68910", "W2N": "#7d6608", "W3": "#1f4e79", "W3C": "#2e8b57"}


def _rows(path):
    """CSV rows with tidy keys and values. utf-8-sig copes with the hidden BOM Excel adds."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            r = {(k or "").strip().lower(): (v or "").strip() for k, v in r.items()}
            if r.get("name") or r.get("file"):
                yield r


def read_jars():
    return [(r["name"], float(r["x"]), float(r["y"])) for r in _rows("jars.csv")]


def read_doses():
    """Optional 4th column in jars.csv: gel_g = weighed gel in that cup. Corrects each jar
    to a 1.00 g dose, because the calibration jars are made for exactly 1.00 g."""
    return {r["name"]: float(r["gel_g"]) for r in _rows("jars.csv") if r.get("gel_g")}


def read_time_overrides():
    f = Path("times.csv")
    if not f.exists():
        return {}
    return {r["file"]: float(r["hours"]) for r in _rows(f)}


def box_for(im, x, y):
    w, h = im.size
    half = BOX * w
    return (int(x * w - half), int(y * h - half), int(x * w + half), int(y * h + half))


def darkness(im, x, y):
    """Apparent absorbance: -log10 of mean brightness in the dye's opposite colour channel.
    Median of rows, so a stray reflection or bubble doesn't drag the value."""
    px = np.asarray(im.crop(box_for(im, x, y)), dtype=float)[:, :, CHANNEL]
    return -np.log10(max(float(np.median(px)), 1.0) / 255.0)


def photos():
    files = [p for p in PHOTOS.iterdir() if p.suffix.lower() in (".jpg", ".jpeg", ".png")]
    return sorted(files, key=lambda p: float(p.stem.replace("h", "")))


def photo_hours(p, overrides):
    return overrides.get(p.name, float(p.stem.replace("h", "")))


def calibrate(cal_pct, cal_dark):
    """Turn darkness into % released by joining the calibration jars with straight lines.
    Phone cameras are not perfectly linear, so this beats one straight-line fit.
    Beyond the darkest jar, the last segment is extended."""
    order = np.argsort(cal_pct)
    pct, dark = np.asarray(cal_pct)[order], np.asarray(cal_dark)[order]
    dark = np.maximum.accumulate(dark)  # darkness must not fall as dye goes up
    r2 = np.corrcoef(pct, dark)[0, 1] ** 2 if np.ptp(dark) > 0 else 0.0

    def to_pct(d):
        if d <= dark[-1]:
            return float(np.interp(d, dark, pct))
        slope = (pct[-1] - pct[-2]) / max(dark[-1] - dark[-2], 1e-9)
        return float(pct[-1] + slope * (d - dark[-1]))

    return to_pct, r2


def cup_of(name):
    return name.split("_")[0].upper()


def check():
    OUT.mkdir(exist_ok=True)
    first = photos()[0]
    im = Image.open(first).convert("RGB")
    d = ImageDraw.Draw(im)
    for name, x, y in read_jars():
        b = box_for(im, x, y)
        d.rectangle(b, outline=(255, 0, 0), width=max(2, im.size[0] // 400))
        d.text((b[0], b[3] + 5), name, fill=(255, 0, 0))
    im.save(OUT / "check.jpg")
    print(f"Saved results/check.jpg using {first.name}. Every red box should sit in clear water above its cup.")


def analyse():
    OUT.mkdir(exist_ok=True)
    jars = read_jars()
    cal = [(float(n.split("_")[1]), x, y) for n, x, y in jars if n.upper().startswith("CAL_")]
    samples = [(n, x, y) for n, x, y in jars if not n.upper().startswith("CAL_")]
    if len(cal) < 3:
        sys.exit("Need at least 3 calibration jars named CAL_<percent> in jars.csv")
    overrides = read_time_overrides()
    doses = read_doses()

    data = {n: [] for n, _, _ in samples}
    for p in photos():
        t = photo_hours(p, overrides)
        im = Image.open(p).convert("RGB")
        to_pct, r2 = calibrate([c[0] for c in cal], [darkness(im, x, y) for _, x, y in cal])
        flag = "" if r2 >= 0.95 else "   <-- calibration jars look odd, check this photo"
        print(f"{p.name:>10} ({t:5.2f} h): calibration R^2 = {r2:.3f}{flag}")
        for n, x, y in samples:
            scale = 1.0 / doses[n] if n in doses else 1.0
            data[n].append((t, max(to_pct(darkness(im, x, y)) * scale, 0.0)))

    curves, summary = [], []
    for n, pts in data.items():
        t = np.array([q[0] for q in pts])
        pct = np.array([q[1] for q in pts])
        curves += [[n, round(ti, 3), round(pi, 2)] for ti, pi in zip(t, pct)]
        rate = np.diff(pct) / np.diff(t)
        lag = next((ti for ti, pi in zip(t, pct) if pi >= LAG_THRESHOLD), np.nan)
        final = pct[-1]
        rising = np.maximum.accumulate(pct)
        # t50 = time to half the DOSE (not half of whatever came out); blank if never reached
        t50 = float(np.interp(50.0, rising, t)) if rising[-1] >= 50 else np.nan
        mean_rate = final / (t[-1] - t[0]) if final > 0 else np.nan
        peaky = rate.max() / mean_rate if mean_rate == mean_rate else np.nan
        cup = cup_of(n)
        if cup in WELLS:
            D, rms = fit_D(t, pct / 100.0, WELLS[cup], LOADED.get(cup))
        else:
            D, rms = np.nan, np.nan
        summary.append([n, cup, round(lag, 2), round(t50, 2), round(final, 1), round(rate.max(), 2),
                        round(peaky, 2), D * 1e10 if D == D else np.nan,
                        round(rms * 100, 1) if rms == rms else np.nan])

    with open(OUT / "release_curves.csv", "w", newline="") as f:
        csv.writer(f).writerows([["jar", "hours", "pct_of_dose_released"]] + curves)
    with open(OUT / "summary.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["jar", "cup", "lag_h", "t_half_h", "final_pct", "max_rate_pct_per_h", "peakiness",
                    "D_fit_e-10_m2_per_s", "fit_rms_pct"])
        for r in summary:
            w.writerow(r[:7] + [round(r[7], 2) if r[7] == r[7] else "", r[8]])

    # one row per shape: mean and range across repeats
    shape_rows = []
    for cup in sorted({r[1] for r in summary}):
        rows = [r for r in summary if r[1] == cup]
        def stat(i):
            v = np.array([r[i] for r in rows], float)
            v = v[np.isfinite(v)]
            return (round(v.mean(), 2), round(v.min(), 2), round(v.max(), 2)) if len(v) else ("", "", "")
        t50m, t50lo, t50hi = stat(3)
        Dm, Dlo, Dhi = stat(7)
        pred = round(t50_numeric(WELLS[cup], loaded_mm=LOADED.get(cup)), 2) if cup in WELLS else ""
        shape_rows.append([cup, len(rows), WELLS.get(cup, ""), t50m, t50lo, t50hi, pred, Dm, Dlo, Dhi,
                           *stat(6)[:1]])
    base = next((r[3] for r in shape_rows if r[0] == "W1" and r[3] != ""), None)
    with open(OUT / "shape_summary.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cup", "n", "depth_mm", "t50_mean_h", "t50_min_h", "t50_max_h", "t50_predicted_h",
                    "D_mean_e-10", "D_min_e-10", "D_max_e-10", "peakiness_mean", "t50_ratio_to_W1"])
        for r in shape_rows:
            ratio = round(r[3] / base, 1) if base and r[3] != "" else ""
            w.writerow(r + [ratio])

    print()
    print(f"{'cup':<4} {'t50 measured (range)':<24} {'t50 predicted':<14} {'D fitted x1e-10 (range)':<26} ratio to W1")
    with open(OUT / "shape_summary.csv") as f:
        for r in csv.DictReader(f):
            print(f"{r['cup']:<4} {r['t50_mean_h']:>6} h ({r['t50_min_h']}-{r['t50_max_h']}){'':<6} "
                  f"{r['t50_predicted_h']:>6} h{'':<6} {r['D_mean_e-10']:>5} ({r['D_min_e-10']}-{r['D_max_e-10']}){'':<10} "
                  f"{r['t50_ratio_to_W1']}")
    print("Theory: t50 W1 : W2 : W3 = 1 : 4 : 16; W2N matches W2; W3C (barrier layer) starts late and has no burst; all D values agree.")

    plot(data, summary)
    print(f"Done: {len(samples)} jars. See results/shape_summary.csv and results/curves.png")


def plot(data, summary):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed, skipping the plot")
        return
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [1.25, 1]})
    D_by_cup = {}
    for r in summary:
        if r[7] == r[7]:
            D_by_cup.setdefault(r[1], []).append(r[7] * 1e-10)
    for ax, log in zip(axes, (False, True)):
        seen = set()
        for n, pts in sorted(data.items(), key=lambda kv: cup_of(kv[0])):
            cup = cup_of(n)
            c = COLOURS.get(cup, "0.4")
            tt = [q[0] for q in pts if (q[0] > 0 or not log)]
            pp = [q[1] for q in pts if (q[0] > 0 or not log)]
            ax.plot(tt, pp, "o", ms=3.5, color=c, alpha=0.75, mec="none",
                    label=None if cup in seen else f"{cup} measured")
            seen.add(cup)
        for cup, Ds in sorted(D_by_cup.items()):
            if cup not in WELLS:
                continue
            tmax = max(q[0] for pts in data.values() for q in pts)
            tt = np.logspace(-1.3, math.log10(tmax), 400) if log else np.linspace(0, tmax, 600)
            ax.plot(tt, fraction_released(tt, WELLS[cup], float(np.mean(Ds)), LOADED.get(cup)) * 100, color=COLOURS[cup], lw=1.6,
                    label=f"{cup} diffusion fit, D = {np.mean(Ds) * 1e10:.1f}e-10")
        ax.set_ylim(0, 110)
        ax.set_xlabel("Time in water (hours)")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        if log:
            ax.set_xscale("log")
            ax.minorticks_off()
            ax.set_xticks([0.25, 1, 4, 16, 64])
            ax.set_xticklabels(["0.25", "1", "4", "16", "64"])
            ax.set_title("Log time", loc="left", fontsize=10)
        else:
            ax.set_ylabel("% of dye dose released")
            ax.set_title("Measured release, 3 repeats per cup, with one-parameter diffusion fit", loc="left", fontsize=10)
            ax.legend(frameon=False, fontsize=7.5, loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "curves.png", dpi=200)


if __name__ == "__main__":
    check() if len(sys.argv) > 1 and sys.argv[1] == "check" else analyse()
