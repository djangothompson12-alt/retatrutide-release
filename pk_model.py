"""
pk_model.py - what does the SHAPE and SPEED of release do to drug levels in the blood?

A teaching model, not a prediction of real retatrutide levels.

Drug facts used: half-life about 6 days (Urva et al. 2022, Lancet) and once-a-week
dosing (Jastreboff et al. 2023, NEJM). Everything else is a one-compartment model:

    change in blood level = (drug arriving from the depot) - k * level,   k = ln2 / half-life

"Drug arriving" comes from a release curve F(t), the fraction of each dose out by
time t. Two curve shapes:
    first-order   F = 1 - exp(-t / tau)                 (the textbook default)
    well/diffusion F from release_theory.py              (what the cups actually do:
                                                          fast start, long tail)
Both are set by one number, the release half-time t50, so they can be compared fairly.

Outputs (in results/):
    pk_levels.png    blood level over 6 weeks: instant vs the three cups
    pk_sweep.png     peak-to-trough in week 6 against release t50, both curve shapes
    pk_summary.csv   peak, trough, peak-to-trough for each case

The cups are linked to the body with ONE stated assumption: STRETCH, the factor that
turns hours in the jar into hours after an injection. Default: 72 h in the jar = 7 days.
That number is a choice, not a fact. pk_sweep.png shows the answer for every t50, so
the conclusion doesn't hang on it.

If results/summary.csv exists (from analyse_group_photos.py), the cups use your
fitted D values. Otherwise they use the theory guess and are labelled "predicted".

Run: python pk_model.py
"""
import csv
import math
from pathlib import Path

import numpy as np

from release_theory import D_GUESS, LOADED, T50_CONST, WELLS, fraction_released, t50_numeric

HALF_LIFE_H = 6 * 24
DOSE_EVERY_H = 7 * 24
WEEKS = 6
DT = 0.25
STRETCH = (7 * 24) / 72.0
OUT = Path("results")


def F_first_order(t, t50):
    return 1.0 - np.exp(-np.maximum(t, 0) * math.log(2) / t50)


def F_diffusion(t, t50, terms=200):
    """Sealed-floor slab release, scaled so F(t50) = 0.5. tau = D t / L^2."""
    tau = T50_CONST * np.maximum(np.asarray(t, float), 0) / t50
    m = ((2 * np.arange(terms) + 1) ** 2)[:, None]
    s = (8 / (m * math.pi ** 2)) * np.exp(-m * math.pi ** 2 * tau[None, :] / 4)
    return np.clip(1 - s.sum(0), 0, 1)


def F_instant(t, _t50=None):
    return (np.asarray(t) > 0).astype(float)


def simulate(F, t50):
    """Exact decay between steps; each dose adds the increment of its release curve."""
    k = math.log(2) / HALF_LIFE_H
    n = int(WEEKS * DOSE_EVERY_H / DT) + 1
    t = np.arange(n) * DT
    released = np.zeros(n)
    for d in np.arange(0, WEEKS * DOSE_EVERY_H, DOSE_EVERY_H):
        released += F(t - d + 1e-9, t50)
    arriving = np.diff(released, prepend=0.0)
    level = np.zeros(n)
    level[0] = arriving[0]
    decay = math.exp(-k * DT)
    for i in range(1, n):
        level[i] = level[i - 1] * decay + arriving[i]
    return t, level


def week_stats(t, level, week=WEEKS):
    m = (t >= (week - 1) * DOSE_EVERY_H) & (t < week * DOSE_EVERY_H)
    peak, trough = level[m].max(), level[m].min()
    return peak, trough, peak / trough


def cup_cases():
    """Each cup's own theoretical release curve, with your fitted D if the analysis has run,
    stretched in time so 72 h in the jar = 7 days."""
    f = OUT / "summary.csv"
    fitted = {}
    if f.exists():
        with open(f) as fh:
            for r in csv.DictReader(fh):
                try:
                    fitted.setdefault(r["cup"], []).append(float(r["D_fit_e-10_m2_per_s"]) * 1e-10)
                except (KeyError, ValueError):
                    pass
    out = []
    for cup, L in WELLS.items():
        if cup == "W2N":   # control cup, same release shape as W2
            continue
        D = float(np.mean(fitted[cup])) if fitted.get(cup) else D_GUESS
        src = "measured" if fitted.get(cup) else "predicted"
        h = LOADED.get(cup)
        F = lambda t, _x, L=L, D=D, h=h: fraction_released(np.maximum(np.asarray(t, float), 0) / STRETCH, L, D, h)
        t50_body = t50_numeric(L, D, h) * STRETCH
        out.append((cup, src, F, t50_body))
    return out


def main():
    OUT.mkdir(exist_ok=True)
    cases = [("instant", F_instant, None, None)]
    for cup, src, F, t50_body in cup_cases():
        label = f"{cup} {'coated depot' if cup in LOADED else 'cup'} ({src}), t50 {t50_body / 24:.2f} d"
        cases.append((label, F, t50_body, cup))

    rows, curves = [], []
    for name, F, t50, cup in cases:
        t, lv = simulate(F, t50)
        peak, trough, ratio = week_stats(t, lv)
        rows.append([name, "" if t50 is None else round(t50 / 24, 3), peak, trough, ratio])
        curves.append((name, cup, t, lv))
        print(f"{name:>40}: peak-to-trough in week {WEEKS} = {ratio:.2f}")

    # sweep: how slow does release have to be before the weekly swing shrinks?
    t50s_d = np.logspace(-2, math.log10(7), 40)
    sweep = {"first-order": [], "well (diffusion)": []}
    for t50d in t50s_d:
        sweep["first-order"].append(week_stats(*simulate(F_first_order, t50d * 24))[2])
        sweep["well (diffusion)"].append(week_stats(*simulate(F_diffusion, t50d * 24))[2])
    inst = week_stats(*simulate(F_instant, None))[2]

    top = max(r[2] for r in rows)
    with open(OUT / "pk_summary.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "release_t50_days_after_stretch", "week6_peak_rel", "week6_trough_rel", "peak_to_trough"])
        for r in rows:
            w.writerow([r[0], r[1], round(r[2] / top, 3), round(r[3] / top, 3), round(r[4], 2)])
        w.writerow([])
        w.writerow(["sweep: release_t50_days", "peak_to_trough_first_order", "peak_to_trough_well_diffusion"])
        for a, b, c in zip(t50s_d, sweep["first-order"], sweep["well (diffusion)"]):
            w.writerow([round(a, 3), round(b, 3), round(c, 3)])
    for label, target in (("first-order", 0.5), ("well (diffusion)", 0.5)):
        arr = np.array(sweep[label])
        cut = (inst - 1) * target + 1
        idx = np.argmax(arr <= cut)
        if arr[idx] <= cut:
            print(f"{label}: release t50 needed to halve the swing above 1.0 = about {t50s_d[idx]:.1f} days")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed, skipping plots")
        return

    col = {None: "0.55", "W1": "#c0392b", "W2": "#d68910", "W2N": "#7d6608", "W3": "#1f4e79", "W3C": "#2e8b57"}
    fig, ax = plt.subplots(figsize=(8, 4.2))
    for name, cup, t, lv in curves:
        ax.plot(t / 24, lv / top * 100, color=col[cup], lw=1.5 if cup else 1.1, label=name)
    ax.set_xlabel("Days since first weekly dose")
    ax.set_ylabel("Blood level (% of highest peak)")
    ax.set_title(f"Weekly dose, 6-day half-life. Cups stretched: 72 h in jar = 7 days (an assumption)",
                 loc="left", fontsize=9.5)
    ax.legend(frameon=False, fontsize=7.5, loc="lower right")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "pk_levels.png", dpi=200)

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    ax.plot(t50s_d, sweep["first-order"], color="0.55", lw=1.6, ls="--", label="first-order release")
    ax.plot(t50s_d, sweep["well (diffusion)"], color="#1f4e79", lw=2, label="well-shaped release (like the cups)")
    ax.axhline(inst, color="0.75", lw=0.8)
    ax.text(t50s_d[0], inst + 0.03, f"instant: {inst:.2f}", fontsize=7.5, color="0.4")
    for name, F, t50, cup in cases[1:]:
        r = week_stats(*simulate(F, t50))[2]
        ax.plot(t50 / 24, r, "o", color=col[cup], ms=6)
        ax.annotate(cup, (t50 / 24, r), textcoords="offset points", xytext=(5, 5), fontsize=8, color=col[cup])
    ax.set_xscale("log")
    ax.minorticks_off()
    ax.set_xticks([0.01, 0.1, 1, 7])
    ax.set_xticklabels(["15 min", "2.4 h", "1 day", "7 days"])
    ax.set_xlabel("Release half-time after injection (log scale)")
    ax.set_ylabel("Peak ÷ trough in week 6")
    ax.set_title("How slow must release be before the weekly swing shrinks?", loc="left", fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "pk_sweep.png", dpi=200)
    print("Saved results/pk_levels.png and results/pk_sweep.png")


if __name__ == "__main__":
    main()
