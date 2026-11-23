"""
release_theory.py - what diffusion theory predicts for each cup, BEFORE the experiment.

Each well is a straight-sided cylinder, open only at the top, filled with dye-loaded
agar gel. Dye can only leave through the top face, so this is one-dimensional
diffusion out of a slab of depth L with a sealed floor (Crank, "The Mathematics of
Diffusion", 1975, eq. 4.18; same maths as Siepmann & Siepmann 2012):

    F(t) = 1 - sum_n 8 / ((2n+1)^2 pi^2) * exp(-(2n+1)^2 pi^2 D t / (4 L^2))

F is the fraction of the dose released. Two things follow, and both are testable:
  1. Half-release time t50 = 0.1967 * L^2 / D. Same volume, but depth doubles from
     W1 to W2 to W3, so t50 should go up 4x each step (1 : 4 : 16).
  2. Early on, F = (2 / L) * sqrt(D t / pi). Release is fastest at the very start.

D (the dye's diffusion coefficient in the gel) is the one unknown. Reference points:
fluorescein (332 g/mol) has D of about 4.9 x 10^-10 m^2/s in water, and small
molecules in agarose gels diffuse only 10-20% slower than in water (Lead et al.
2003, Environ Sci Technol). Brilliant Blue FCF is a bigger molecule (793 g/mol), so
its D should be a little lower: about 4 x 10^-10 m^2/s, plausibly 3 to 6 x 10^-10.
The experiment measures D three times, once per shape. If the physics is right,
the three values should agree.

Run: python release_theory.py   ->  results/predicted_release.png, predicted_t50.csv
"""
import csv
import math
from pathlib import Path

import numpy as np

# Well depths measured from the STL files (mm). Opening areas: 312, 156, 78 mm^2.
# W2N is the control: same 6.4 mm depth as W2 but a narrow 10 mm well (0.5 cm^3,
# opening 78 mm^2). 1-D theory says depth alone sets the release speed, so W2N
# should release the same FRACTION of its dose over time as W2.
WELLS = {"W1": 3.2, "W2": 6.4, "W2N": 6.4, "W3": 12.8}
D_GUESS = 4e-10            # m^2/s, estimate; the experiment measures it
D_RANGE = (3e-10, 6e-10)   # plausible band, drawn as shading
T50_CONST = 0.19674        # D t50 / L^2 at F = 0.5 for this geometry
OUT = Path("results")


def fraction_released(t_h, depth_mm, D=D_GUESS, terms=200):
    """Fraction of dose released after t_h hours from a well of depth_mm (sealed floor)."""
    shape = np.shape(t_h)
    t = np.atleast_1d(np.asarray(t_h, dtype=float)) * 3600.0
    L = depth_mm / 1000.0
    n = np.arange(terms)[:, None]
    m = (2 * n + 1) ** 2
    s = (8.0 / (m * math.pi ** 2)) * np.exp(-m * math.pi ** 2 * D * t[None, :] / (4 * L ** 2))
    f = 1.0 - s.sum(axis=0)
    return np.clip(f, 0.0, 1.0).reshape(shape)


def t50_hours(depth_mm, D=D_GUESS):
    return T50_CONST * (depth_mm / 1000.0) ** 2 / D / 3600.0


def fit_D(t_h, frac, depth_mm):
    """Best-fit D (m^2/s) for measured fraction-released points. Grid search in log D,
    then refine. Plain least squares; good enough for 10 points and robust to NaNs."""
    t_h, frac = np.asarray(t_h, float), np.asarray(frac, float)
    ok = np.isfinite(t_h) & np.isfinite(frac)
    t_h, frac = t_h[ok], frac[ok]
    if len(t_h) < 3:
        return np.nan, np.nan
    grid = np.logspace(-11, -8, 400)
    sse = np.array([np.sum((fraction_released(t_h, depth_mm, d) - frac) ** 2) for d in grid])
    i = int(np.argmin(sse))
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    fine = np.linspace(lo, hi, 200)
    sse_f = np.array([np.sum((fraction_released(t_h, depth_mm, d) - frac) ** 2) for d in fine])
    j = int(np.argmin(sse_f))
    rms = math.sqrt(sse_f[j] / len(t_h))
    return float(fine[j]), rms


def main():
    OUT.mkdir(exist_ok=True)
    t = np.linspace(0, 72, 1441)

    with open(OUT / "predicted_t50.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cup", "depth_mm", "t50_h_at_D_guess", "t50_h_low_D", "t50_h_high_D", "pct_released_at_72h"])
        for cup, L in WELLS.items():
            w.writerow([cup, L, round(t50_hours(L), 2), round(t50_hours(L, D_RANGE[0]), 2),
                        round(t50_hours(L, D_RANGE[1]), 2), round(100 * float(fraction_released(72, L)), 1)])
            print(f"{cup}: depth {L} mm -> predicted t50 {t50_hours(L):.1f} h "
                  f"(range {t50_hours(L, D_RANGE[1]):.1f}-{t50_hours(L, D_RANGE[0]):.1f} h), "
                  f"{100 * float(fraction_released(72, L)):.0f}% out by 72 h")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed, skipping the plot")
        return

    colours = {"W1": "#c0392b", "W2": "#d68910", "W2N": "#7d6608", "W3": "#1f4e79"}
    photo_times = [0.25, 0.5, 1, 2, 4, 8, 12, 24, 48, 72]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [1.25, 1]})
    tl = np.logspace(-1, np.log10(72), 600)
    for ax, tt in zip(axes, (t, tl)):
        for cup, L in WELLS.items():
            lo = fraction_released(tt, L, D_RANGE[0]) * 100
            hi = fraction_released(tt, L, D_RANGE[1]) * 100
            ax.fill_between(tt, lo, hi, color=colours[cup], alpha=0.15, lw=0)
            h = t50_hours(L)
            ax.plot(tt, fraction_released(tt, L) * 100, color=colours[cup], lw=2, ls="--" if cup == "W2N" else "-",
                    label=f"{cup}: {L} mm deep, t50 ≈ {h:.1f} h" if h < 10 else f"{cup}: {L} mm deep, t50 ≈ {h:.0f} h")
        for x in photo_times:
            ax.axvline(x, color="0.87", lw=0.6, zorder=0)
        ax.set_ylim(0, 102)
        ax.set_xlabel("Hours in water  (grey lines = photo times)")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0].set_xlim(0, 72)
    axes[0].set_ylabel("% of dye dose released")
    axes[0].set_title("Prediction before the run: same 1.0 cm³, only depth changes", loc="left", fontsize=10)
    axes[0].legend(frameon=False, fontsize=8.5, loc="lower right")
    axes[1].set_xscale("log")
    axes[1].set_xlim(0.1, 72)
    axes[1].set_xticks([0.25, 1, 4, 16, 64])
    axes[1].minorticks_off()
    axes[1].set_xticklabels(["0.25", "1", "4", "16", "64"])
    axes[1].set_title("Log time: double the depth, 4x later", loc="left", fontsize=10)
    fig.text(0.01, 0.01, "Shading: D from 3 to 6 × 10⁻¹⁰ m²/s. Theory: 1-D diffusion from a sealed-floor slab (Crank 1975).",
             fontsize=7, color="0.4")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(OUT / "predicted_release.png", dpi=200)
    print("Saved results/predicted_release.png")


if __name__ == "__main__":
    main()
