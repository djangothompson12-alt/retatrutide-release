"""
replication.py - does the starting-dose effect replicate in a second, independent trial?

The retatrutide type 2 diabetes phase 2 trial (Rosenstock et al. 2023, Lancet 402:529,
Table 3; 36 weeks, different patients from the obesity trial) used the same design:
4 mg and 8 mg each reached from a 2 mg start and from a 4 mg start.

Three tests, from least to most model-dependent:
  1. Matched pairs. Four pairs of groups (4 mg and 8 mg, in each trial) that share
     a trial and a final dose but differ in starting dose. Mantel-Haenszel common
     odds ratio for 4 mg vs 2 mg start, with the Cochran-Mantel-Haenszel test and a
     homogeneity check across pairs. No dose-response model at all.
  2. Out-of-sample prediction. The obesity-trial model (starting + final dose) is
     applied to the diabetes trial with only its baseline nausea level re-fitted.
  3. Pooled model. Both trials, separate baselines, shared starting- and final-dose
     effects, plus a test of whether the starting-dose effect differs by trial.

Run: python part2/replication.py   (writes part2/results/replication.csv and fig4)
"""
import csv
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2, norm

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"


def load():
    with open(HERE / "trial_data.csv", newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["trial"] in ("phase2", "t2d_phase2")]
    for r in rows:
        r["k"] = int(r["nausea_n"])
        r["n"] = int(r["n_safety"])
        r["final"] = float(r["target_mg"])
        r["start"] = 0.0 if r["arm"] == "placebo" else float(str(r["schedule_mg_by_4wk_block"]).split("-")[0])
        r["drug"] = 0.0 if r["arm"] == "placebo" else 1.0
        r["t2d"] = 1.0 if r["trial"] == "t2d_phase2" else 0.0
    return rows


def fit(X, k, n, offset=None):
    X, k, n = np.asarray(X, float), np.asarray(k, float), np.asarray(n, float)
    off = np.zeros(len(k)) if offset is None else np.asarray(offset, float)

    def nll(b):
        eta = X @ b + off
        return -np.sum(k * eta - n * np.logaddexp(0, eta))

    res = minimize(nll, np.zeros(X.shape[1]), method="BFGS")
    eta = X @ res.x + off
    return res.x, -res.fun, 1 / (1 + np.exp(-eta)), res.hess_inv


def mantel_haenszel(pairs):
    """pairs: list of (a, n1, c, n0): events/total in exposed (start 4) and unexposed (start 2)."""
    num = den = 0.0
    cmh_num = cmh_var = 0.0
    rgb_p = rgb_pq = rgb_q = 0.0
    R = S = 0.0
    for a, n1, c, n0 in pairs:
        b, d = n1 - a, n0 - c
        N = n1 + n0
        R_i, S_i = a * d / N, b * c / N
        R += R_i
        S += S_i
        P_i, Q_i = (a + d) / N, (b + c) / N
        rgb_p += P_i * R_i
        rgb_pq += P_i * S_i + Q_i * R_i
        rgb_q += Q_i * S_i
        m1 = a + c
        cmh_num += a - n1 * m1 / N
        cmh_var += n1 * n0 * m1 * (N - m1) / (N * N * (N - 1))
    or_mh = R / S
    se_log = math.sqrt(rgb_p / (2 * R * R) + rgb_pq / (2 * R * S) + rgb_q / (2 * S * S))  # Robins-Breslow-Greenland
    cmh = (abs(cmh_num) - 0.5) ** 2 / cmh_var
    return or_mh, (or_mh * math.exp(-1.96 * se_log), or_mh * math.exp(1.96 * se_log)), float(chi2.sf(cmh, 1))


def breslow_day_like(pairs, or_mh):
    """Homogeneity of odds ratios: Woolf test on log odds ratios (0.5 added to every cell)."""
    logs, ws = [], []
    for a, n1, c, n0 in pairs:
        a_, b_, c_, d_ = a + .5, n1 - a + .5, c + .5, n0 - c + .5
        lo = math.log(a_ * d_ / (b_ * c_))
        v = 1 / a_ + 1 / b_ + 1 / c_ + 1 / d_
        logs.append(lo)
        ws.append(1 / v)
    logs, ws = np.array(logs), np.array(ws)
    mean = np.sum(ws * logs) / np.sum(ws)
    q = float(np.sum(ws * (logs - mean) ** 2))
    return q, float(chi2.sf(q, len(pairs) - 1))


def main():
    OUT.mkdir(exist_ok=True)
    rows = load()
    by = {(r["trial"], r["arm"]): r for r in rows}

    # ---- 1. matched pairs ----
    pairs, labels = [], []
    for trial, tname in (("phase2", "obesity"), ("t2d_phase2", "type 2 diabetes")):
        for dose in ("4", "8"):
            hi, lo = by[(trial, f"{dose} mg (start 4)")], by[(trial, f"{dose} mg (start 2)")]
            pairs.append((hi["k"], hi["n"], lo["k"], lo["n"]))
            labels.append((tname, f"{dose} mg", lo, hi))
    print("Matched pairs: same trial, same final dose, starting dose 4 mg vs 2 mg")
    pair_rows = []
    for (tname, dose, lo, hi), (a, n1, c, n0) in zip(labels, pairs):
        o = ((a + .5) * (n0 - c + .5)) / ((n1 - a + .5) * (c + .5))
        print(f"  {tname:<16} {dose}: start 2 mg {c}/{n0} ({100 * c / n0:.0f}%)   start 4 mg {a}/{n1} ({100 * a / n1:.0f}%)   OR {o:.2f}")
        pair_rows.append([tname, dose, c, n0, a, n1, round(o, 2)])
    or_all, ci_all, p_all = mantel_haenszel(pairs)
    or_t2d, ci_t2d, p_t2d = mantel_haenszel(pairs[2:])
    q, p_het = breslow_day_like(pairs, or_all)
    print(f"  Common odds ratio, all 4 pairs:        {or_all:.2f} (95% CI {ci_all[0]:.2f}-{ci_all[1]:.2f}), CMH p = {p_all:.5f}")
    print(f"  Diabetes trial alone (2 pairs):        {or_t2d:.2f} (95% CI {ci_t2d[0]:.2f}-{ci_t2d[1]:.2f}), CMH p = {p_t2d:.3f}")
    print(f"  Do the 4 pairs disagree? Woolf test p = {p_het:.2f} (large p = consistent)")

    # ---- 2. out-of-sample prediction ----
    ob = [r for r in rows if r["trial"] == "phase2"]
    t2 = [r for r in rows if r["trial"] == "t2d_phase2"]
    Xo = [[1, r["drug"], r["start"], r["final"]] for r in ob]
    b_ob, _, _, _ = fit(Xo, [r["k"] for r in ob], [r["n"] for r in ob])
    # keep obesity drug/start/final effects; re-fit only the diabetes trial's baseline
    off = [b_ob[1] * r["drug"] + b_ob[2] * r["start"] + b_ob[3] * r["final"] for r in t2]
    b0, ll_pred, p_pred, _ = fit([[1] for r in t2], [r["k"] for r in t2], [r["n"] for r in t2], offset=off)
    k2 = np.array([r["k"] for r in t2]); n2 = np.array([r["n"] for r in t2])
    pr = np.clip(k2 / n2, 1e-9, 1 - 1e-9)
    sat = float(np.sum(k2 * np.log(pr) + (n2 - k2) * np.log(1 - pr)))
    dev = 2 * (sat - ll_pred)
    p_fit = float(chi2.sf(dev, len(t2) - 1))
    # comparison: the same exercise with final dose only
    Xf = [[1, r["drug"], r["final"]] for r in ob]
    bf, _, _, _ = fit(Xf, [r["k"] for r in ob], [r["n"] for r in ob])
    off_f = [bf[1] * r["drug"] + bf[2] * r["final"] for r in t2]
    _, ll_pf, p_pf, _ = fit([[1] for r in t2], k2, n2, offset=off_f)
    dev_f = 2 * (sat - ll_pf)
    print("\nOut-of-sample: obesity-trial model applied to the diabetes trial (only its baseline re-fitted)")
    for r, pp, pf in zip(t2, p_pred, p_pf):
        print(f"  {r['arm']:<16} observed {100 * r['k'] / r['n']:5.1f}%   start+final model {100 * pp:5.1f}%   final-only model {100 * pf:5.1f}%")
    print(f"  Misfit: start+final deviance {dev:.1f} on {len(t2) - 1} df (p = {p_fit:.2f});  final-only deviance {dev_f:.1f} (p = {float(chi2.sf(dev_f, len(t2) - 1)):.3f})")

    # ---- 3. pooled model with trial-specific baseline ----
    k = np.array([r["k"] for r in rows]); n = np.array([r["n"] for r in rows])
    base = [[1, r["t2d"], r["drug"], r["drug"] * r["t2d"]] for r in rows]
    X_sf = [b + [r["start"], r["final"]] for b, r in zip(base, rows)]
    X_f = [b + [r["final"]] for b, r in zip(base, rows)]
    X_int = [b + [r["start"], r["final"], r["start"] * r["t2d"]] for b, r in zip(base, rows)]
    b_sf, ll_sf, _, H = fit(X_sf, k, n)
    _, ll_f, _, _ = fit(X_f, k, n)
    b_int, ll_int, _, _ = fit(X_int, k, n)
    p_start = float(chi2.sf(2 * (ll_sf - ll_f), 1))
    p_inter = float(chi2.sf(2 * (ll_int - ll_sf), 1))
    se_s = math.sqrt(H[4, 4])
    print("\nPooled model, both trials (separate baselines; shared dose effects)")
    print(f"  Odds ratio per mg of starting dose: {math.exp(b_sf[4]):.2f} (95% CI {math.exp(b_sf[4] - 1.96 * se_s):.2f}-{math.exp(b_sf[4] + 1.96 * se_s):.2f});  "
          f"per mg of final dose: {math.exp(b_sf[5]):.2f}")
    print(f"  Starting dose adds information beyond final dose: LR p = {p_start:.6f}")
    print(f"  Starting-dose effect differs between trials? LR p = {p_inter:.2f} (large p = consistent)")

    with open(OUT / "replication.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["matched pair (trial, final dose)", "", "start2_events", "start2_n", "start4_events", "start4_n", "odds_ratio"])
        w.writerows(pair_rows)
        w.writerow([])
        w.writerow(["Mantel-Haenszel OR, 4 pairs", round(or_all, 3), "CI", round(ci_all[0], 3), round(ci_all[1], 3), "CMH p", round(p_all, 6)])
        w.writerow(["Mantel-Haenszel OR, diabetes trial only", round(or_t2d, 3), "CI", round(ci_t2d[0], 3), round(ci_t2d[1], 3), "CMH p", round(p_t2d, 4)])
        w.writerow(["Homogeneity across pairs (Woolf) p", round(p_het, 3)])
        w.writerow(["Out-of-sample deviance p (start+final)", round(p_fit, 3)])
        w.writerow(["Pooled: OR per mg start", round(math.exp(b_sf[4]), 3), "per mg final", round(math.exp(b_sf[5]), 3)])
        w.writerow(["Pooled: start given final LR p", round(p_start, 7), "trial interaction p", round(p_inter, 3)])

    plot(labels, pairs, or_all, ci_all)


def plot(labels, pairs, or_all, ci_all):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return
    fig, ax = plt.subplots(figsize=(8, 3.6))
    ys = list(range(len(pairs) + 1))[::-1]
    for y, (tname, dose, lo, hi), (a, n1, c, n0) in zip(ys[:-1], labels, pairs):
        for k, n_, col, dy in ((c, n0, "#8a8a8a", 0.13), (a, n1, "#1f4e79", -0.13)):
            p = k / n_
            z = 1.96
            d_ = 1 + z * z / n_
            cen = (p + z * z / (2 * n_)) / d_
            h = z * math.sqrt(p * (1 - p) / n_ + z * z / (4 * n_ * n_)) / d_
            ax.plot([100 * (cen - h), 100 * (cen + h)], [y + dy] * 2, color=col, lw=2)
            ax.plot(100 * p, y + dy, "o", color=col, ms=7)
        ax.text(-2, y, f"{tname}, {dose}", ha="right", va="center", fontsize=9)
    ax.text(-2, ys[-1], f"All 4 pairs: odds ratio {or_all:.1f} ({ci_all[0]:.1f}–{ci_all[1]:.1f})", ha="right", va="center", fontsize=9, fontweight="bold")
    ax.set_xlim(0, 80)
    ax.set_ylim(-0.6, len(pairs) + 0.5)
    ax.set_yticks([])
    ax.set_xlabel("Nausea (%), 95% interval   grey: started at 2 mg   blue: started at 4 mg")
    ax.set_title("Starting at 4 mg raised nausea in both retatrutide phase 2 trials", loc="left", fontsize=10)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "fig4_replication.png", dpi=200, bbox_inches="tight")


if __name__ == "__main__":
    main()
