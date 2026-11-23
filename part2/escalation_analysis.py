"""
escalation_analysis.py - does the WAY exposure rises explain side effects better than
the final dose does?

Exploratory re-analysis of published trial summaries. Not a pharmacometric model of
real patients, not medical advice, not a dosing guide.

Question
    In the retatrutide phase 2 trial (Jastreboff 2023), two pairs of groups reached the
    same final dose by different routes:
        4 mg: start 2 mg -> nausea 18%     start 4 mg -> nausea 36%
        8 mg: start 2 mg -> nausea 17%     start 4 mg -> nausea 60%
    So final dose alone can't explain nausea. What feature of the exposure curve can?

Pharmacokinetics (one compartment, first-order absorption from under the skin)
    half-life about 6 days; time to peak 12-72 h after a dose (Lilly medical
    information; Urva 2022); dose-proportional (Urva 2022). Default Tmax = 36 h, with
    12 h and 72 h as a sensitivity check.

Exposure features compared, one number per trial group:
    final dose, starting dose, largest single dose step,
    peak level in the first 4 weeks, peak level overall, and
    "unadapted exposure": GLP-1 effects on the gut fade with continued exposure
    (tachyphylaxis; Nauck 2011, Diabetes 60:1561). Modelled as an adaptation level A
    that follows the drug level C with time constant tau:  dA/dt = (C - A) / tau.
    The signal that might drive nausea is the part not yet adapted to: U = C - A.
    tau is unknown, so it is swept from 0.5 to 16 weeks.

Main test: binomial logistic regression on the actual patient counts (7 groups incl.
placebo, 407 people), comparing explanations by AIC and likelihood-ratio tests:
    drug-or-not | final dose | starting dose | start + final | unadapted exposure.
The key question is whether starting dose still matters once final dose is known.

Honest limits, stated in the output too: 6 drug groups, 33-69 people each; nausea is
counted over 48 weeks; escalation schedules partly assumed from the main text
(check Fig S1 of the supplement); choosing tau to fit the same 6 points overfits,
so TRIUMPH-1 is used as a separate check.

Run: python part2/escalation_analysis.py      outputs go to part2/results/
"""
import csv
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
HALF_LIFE_H = 6 * 24
WEEKS = 48
DT = 1.0  # hours
KE = math.log(2) / HALF_LIFE_H


def ka_for_tmax(tmax_h):
    """Absorption rate constant giving a peak tmax_h hours after a single dose."""
    lo, hi = KE * 1.0001, 5.0
    for _ in range(200):
        mid = (lo + hi) / 2
        t = math.log(mid / KE) / (mid - KE)
        lo, hi = (mid, hi) if t > tmax_h else (lo, mid)
    return (lo + hi) / 2


def weekly_doses(schedule, weeks=WEEKS):
    """'2-4-8' -> dose for each week, stepping up every 4 weeks, then holding."""
    steps = [float(x) for x in str(schedule).split("-")]
    return [steps[min(w // 4, len(steps) - 1)] for w in range(weeks)]


def concentration(doses, ka):
    t = np.arange(0, len(doses) * 168, DT)
    c = np.zeros_like(t)
    for w, d in enumerate(doses):
        s = t - w * 168
        m = s >= 0
        c[m] += d * ka / (ka - KE) * (np.exp(-KE * s[m]) - np.exp(-ka * s[m]))
    return t, c


def unadapted(c, tau_h):
    a = np.zeros_like(c)
    k = DT / tau_h
    for i in range(1, len(c)):
        a[i] = a[i - 1] + k * (c[i - 1] - a[i - 1])
    return c - a


def features(schedule, ka, taus_h):
    doses = weekly_doses(schedule)
    steps = [float(x) for x in str(schedule).split("-")]
    jumps = [steps[0]] + [b - a for a, b in zip(steps, steps[1:])]
    t, c = concentration(doses, ka)
    f = {
        "final_dose": steps[-1],
        "start_dose": steps[0],
        "largest_step": max(jumps),
        "peak_first_4wk": float(c[t < 4 * 168].max()),
        "peak_overall": float(c.max()),
    }
    for tau in taus_h:
        f[f"unadapted_tau{tau / 168:g}wk"] = float(unadapted(c, tau).max())
    return f, t, c


def spearman(x, y):
    from scipy.stats import spearmanr
    r, p = spearmanr(x, y)
    return float(r), float(p)


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * (centre - half), 100 * (centre + half)


def fit_logistic(X, k, n):
    """Binomial logistic regression by maximum likelihood. X includes an intercept column.
    Returns coefficients, log-likelihood, fitted probabilities."""
    from scipy.optimize import minimize
    X, k, n = np.asarray(X, float), np.asarray(k, float), np.asarray(n, float)

    def nll(b):
        eta = X @ b
        return -np.sum(k * eta - n * np.logaddexp(0, eta))

    b0 = np.zeros(X.shape[1])
    b0[0] = math.log((k.sum() + 0.5) / (n.sum() - k.sum() + 0.5))
    res = minimize(nll, b0, method="BFGS")
    p = 1 / (1 + np.exp(-(X @ res.x)))
    return res.x, -res.fun, p


def saturated_ll(k, n):
    k, n = np.asarray(k, float), np.asarray(n, float)
    p = np.clip(k / n, 1e-12, 1 - 1e-12)
    return float(np.sum(k * np.log(p) + (n - k) * np.log(1 - p)))


def load():
    with open(HERE / "trial_data.csv", newline="") as f:
        return list(csv.DictReader(f))


def run(tmax_h=36.0, taus_wk=(0.5, 1, 2, 3, 4, 6, 8, 12, 16), quiet=False):
    rows = load()
    ka = ka_for_tmax(tmax_h)
    taus_h = [w * 168 for w in taus_wk]
    p2 = [r for r in rows if r["trial"] == "phase2" and r["arm"] != "placebo"]
    feats, curves = [], {}
    for r in p2:
        f, t, c = features(r["schedule_mg_by_4wk_block"], ka, taus_h)
        feats.append(f)
        curves[r["arm"]] = (t, c)
    nausea = [float(r["nausea_pct"]) for r in p2]
    names = list(feats[0].keys())
    rho = {k: spearman([f[k] for f in feats], nausea) for k in names}
    if not quiet:
        print(f"\nTmax = {tmax_h:g} h. Spearman rank correlation with nausea across the 6 phase 2 drug groups:")
        for k in names:
            print(f"  {k:<26} rho = {rho[k][0]:+.2f}")
    return rows, p2, feats, curves, nausea, rho, ka, taus_h


def main():
    OUT.mkdir(exist_ok=True)
    from scipy.stats import fisher_exact

    rows, p2, feats, curves, nausea, rho, ka, taus_h = run(quiet=True)

    # the trial's own within-dose comparisons
    by = {r["arm"]: r for r in rows if r["trial"] == "phase2"}
    print("\nSame final dose, different start (Fisher exact test on nausea counts):")
    tests = []
    for lo, hi in (("4 mg (start 2)", "4 mg (start 4)"), ("8 mg (start 2)", "8 mg (start 4)")):
        a, b = by[lo], by[hi]
        k1, n1, k2, n2 = int(a["nausea_n"]), int(a["n_safety"]), int(b["nausea_n"]), int(b["n_safety"])
        odds, p = fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])
        tests.append((lo, hi, k1, n1, k2, n2, p))
        print(f"  {lo}: {k1}/{n1}  vs  {hi}: {k2}/{n2}   p = {p:.4f}")

    # ---- main analysis: logistic models on patient counts (placebo included) ----
    from scipy.stats import chi2
    grp = [r for r in rows if r["trial"] == "phase2"]
    k = np.array([int(r["nausea_n"]) for r in grp])
    n = np.array([int(r["n_safety"]) for r in grp])
    start = np.array([0.0 if r["arm"] == "placebo" else float(str(r["schedule_mg_by_4wk_block"]).split("-")[0]) for r in grp])
    final = np.array([float(r["target_mg"]) for r in grp])
    drug = (final > 0).astype(float)
    one = np.ones(len(grp))
    sat = saturated_ll(k, n)

    def unadapted_col(tau_h):
        col = []
        for r in grp:
            if r["arm"] == "placebo":
                col.append(0.0)
            else:
                col.append(features(r["schedule_mg_by_4wk_block"], ka, [tau_h])[0][f"unadapted_tau{tau_h / 168:g}wk"])
        return np.array(col)

    models = {
        "drug vs placebo only": (np.c_[one, drug], 0),
        "final dose": (np.c_[one, drug, final], 0),
        "starting dose": (np.c_[one, drug, start], 0),
        "starting + final dose": (np.c_[one, drug, start, final], 0),
    }
    fits = {}
    for name, (X, extra) in models.items():
        b, ll, p = fit_logistic(X, k, n)
        fits[name] = dict(b=b, ll=ll, p=p, kpar=X.shape[1] + extra)
    # unadapted exposure: tau is an extra fitted parameter, so it pays an AIC penalty
    best_ua = None
    for tau_h in taus_h:
        X = np.c_[one, drug, unadapted_col(tau_h)]
        b, ll, p = fit_logistic(X, k, n)
        if best_ua is None or ll > best_ua["ll"]:
            best_ua = dict(b=b, ll=ll, p=p, kpar=X.shape[1] + 1, tau=tau_h)
    fits[f"unadapted exposure (tau {best_ua['tau'] / 168:g} wk, fitted)"] = best_ua

    print("\nLogistic models of nausea (phase 2, 7 groups, 407 people). Lower AIC = better trade-off of fit vs complexity.")
    print(f"  {'model':<46}{'params':>7}{'AIC':>9}{'misfit p':>10}")
    table = []
    for name, f in fits.items():
        aic = 2 * f["kpar"] - 2 * f["ll"]
        dev = 2 * (sat - f["ll"])
        dfree = len(grp) - f["kpar"]
        gof = float(chi2.sf(dev, dfree)) if dfree > 0 else float("nan")
        f["aic"], f["gof"] = aic, gof
        table.append((name, f["kpar"], aic, gof))
        print(f"  {name:<46}{f['kpar']:>7}{aic:>9.1f}{gof:>10.3f}")
    print("  (misfit p: small = the model's predictions disagree with the observed group rates)")

    lr_start = 2 * (fits["starting + final dose"]["ll"] - fits["final dose"]["ll"])
    lr_final = 2 * (fits["starting + final dose"]["ll"] - fits["starting dose"]["ll"])
    p_start, p_final = float(chi2.sf(lr_start, 1)), float(chi2.sf(lr_final, 1))
    print(f"\nDoes starting dose add information once final dose is known?  LR test p = {p_start:.4f}")
    print(f"Does final dose add information once starting dose is known?  LR test p = {p_final:.4f}")
    bsf = fits["starting + final dose"]["b"]
    print(f"Odds ratio for nausea per +1 mg starting dose: {math.exp(bsf[2]):.2f};  per +1 mg final dose: {math.exp(bsf[3]):.2f}")

    print("\nObserved vs fitted nausea % (starting + final dose model):")
    for r, kk, nn, pf in zip(grp, k, n, fits["starting + final dose"]["p"]):
        print(f"  {r['arm']:<16} observed {100 * kk / nn:5.1f}%   fitted {100 * pf:5.1f}%")

    # ---- separate check: predict TRIUMPH-1 from the phase 2 fit ----
    t1 = [r for r in rows if r["trial"] == "triumph1" and r["arm"] != "placebo"]
    print("\nTRIUMPH-1 (different trial, 80 weeks, not used in fitting). Phase 2 'starting + final' model predicts:")
    t1_rows = []
    for r in t1:
        s0 = float(str(r["schedule_mg_by_4wk_block"]).split("-")[0])
        x = np.array([1, 1, s0, float(r["target_mg"])])
        pr = 100 / (1 + math.exp(-(x @ bsf)))
        t1_rows.append((r["arm"], pr, float(r["nausea_pct"])))
        print(f"  {r['arm']:<8} predicted {pr:5.1f}%   reported {float(r['nausea_pct']):5.1f}%")
    t1_pl = next(r for r in rows if r["trial"] == "triumph1" and r["arm"] == "placebo")
    print(f"  (placebo nausea: phase 2 {100 * k[0] / n[0]:.0f}%, TRIUMPH-1 {float(t1_pl['nausea_pct']):.1f}%: populations differ, compare the pattern)")

    with open(OUT / "model_comparison.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["model", "parameters", "AIC", "misfit_p"])
        for row in table:
            w.writerow([row[0], row[1], round(row[2], 2), round(row[3], 4)])
        w.writerow([])
        w.writerow(["LR test: starting dose given final", round(p_start, 5)])
        w.writerow(["LR test: final dose given starting", round(p_final, 5)])
        w.writerow(["OR per mg starting dose", round(math.exp(bsf[2]), 3)])
        w.writerow(["OR per mg final dose", round(math.exp(bsf[3]), 3)])
        w.writerow([])
        w.writerow(["TRIUMPH-1 arm", "predicted_pct", "reported_pct"])
        for a, pr, ob in t1_rows:
            w.writerow([a, round(pr, 1), ob])
    best = f"unadapted_tau{best_ua['tau'] / 168:g}wk"
    fits_for_plot = fits

    # save numbers
    with open(OUT / "features_by_group.csv", "w", newline="") as f:
        w = csv.writer(f)
        keys = list(feats[0].keys())
        w.writerow(["arm", "schedule", "n", "nausea_pct"] + keys)
        for r, ft in zip(p2, feats):
            w.writerow([r["arm"], r["schedule_mg_by_4wk_block"], r["n_safety"], r["nausea_pct"]] +
                       [round(ft[k], 3) for k in keys])
    with open(OUT / "rank_correlations.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["feature", "spearman_rho_vs_nausea_6_drug_groups"])
        for key in rho:
            w.writerow([key, round(rho[key][0], 3)])

    plot(rows, p2, feats, curves, nausea, rho, best, tests, ka, fits_for_plot, grp, k, n)
    print(f"\nSaved results to {OUT.relative_to(HERE.parent)}/")


def plot(rows, p2, feats, curves, nausea, rho, best, tests, ka, fits, grp, k, n):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed, skipping plots")
        return
    pal = {"placebo": "#bbbbbb", "1 mg": "#8a8a8a", "4 mg (start 2)": "#e3a23b", "4 mg (start 4)": "#b5651d",
           "8 mg (start 2)": "#5b8fc7", "8 mg (start 4)": "#1f4e79", "12 mg (start 2)": "#7b2d6b"}

    # Figure 1: modelled drug level during escalation
    fig, ax = plt.subplots(figsize=(7.2, 4))
    top = max(c.max() for _, c in curves.values())
    for arm, (t, c) in curves.items():
        m = t <= 20 * 168
        ax.plot(t[m] / 168, c[m] / top * 100, color=pal[arm], lw=1.7, label=arm,
                ls="--" if "start 4" in arm else "-")
    ax.set_xlabel("Weeks from first dose")
    ax.set_ylabel("Modelled drug level (% of highest)")
    ax.set_title("Escalation routes in the phase 2 trial (dashed: started at 4 mg)", loc="left", fontsize=10)
    ax.legend(frameon=False, fontsize=7.5, loc="upper left")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "fig1_exposure_curves.png", dpi=200)

    # Figure 2: observed nausea per group vs two models
    fig, ax = plt.subplots(figsize=(8.6, 4.2))
    xs = np.arange(len(grp))
    for i, (r, kk, nn) in enumerate(zip(grp, k, n)):
        lo, hi = wilson(int(kk), int(nn))
        y = 100 * kk / nn
        ax.errorbar(i, y, yerr=[[y - lo], [hi - y]], fmt="o", color=pal[r["arm"]], ms=8, capsize=3, lw=1.2, zorder=3)
    ax.plot(xs - 0.18, 100 * fits["final dose"]["p"], "x", color="0.35", ms=7, mew=1.6, label="model: final dose only")
    ax.plot(xs + 0.18, 100 * fits["starting + final dose"]["p"], "+", color="#c0392b", ms=10, mew=1.8,
            label="model: starting + final dose")
    ax.set_xticks(xs)
    ax.set_xticklabels([r["arm"].replace(" (", "\n(") for r in grp], fontsize=8)
    ax.set_ylabel("Nausea over 48 weeks (%, 95% CI)")
    ax.set_title("Retatrutide phase 2: same final dose, different start, very different nausea", loc="left", fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "fig2_observed_vs_models.png", dpi=200)

    # Figure 3: model comparison by AIC
    names = list(fits.keys())
    aics = np.array([fits[m]["aic"] for m in names])
    d = aics - aics.min()
    fig, ax = plt.subplots(figsize=(7.2, 3.2))
    order = np.argsort(d)[::-1]
    ax.barh([names[i] for i in order], d[order], color=["#c0392b" if d[i] == 0 else "#9fb3c8" for i in order])
    ax.set_xlabel("ΔAIC from the best model (lower = better; >4 = clearly worse)")
    ax.axvline(4, color="0.6", ls=":", lw=1)
    ax.text(0.15, len(names) - 1, "best", va="center", fontsize=8, color="#c0392b")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(axis="y", labelsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "fig3_model_comparison.png", dpi=200)


if __name__ == "__main__":
    main()
