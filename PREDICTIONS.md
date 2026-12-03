# Predictions, written before the experiment

Written 21 Nov 2026, before any cups were filled or photographed. **Commit this file to GitHub (or email it to yourself) before the run starts**, so its date provably comes before the data. Don't edit it afterwards. If something turns out wrong, the report says so; that's the point.

## Setup it applies to

Three PLA cup shapes, each with a 1.0 cm³ straight-sided well, open only at the top:

| Cup | Well depth | Opening area |
|---|---|---|
| W1 | 3.2 mm | 312 mm² |
| W2 | 6.4 mm | 156 mm² |
| W3 | 12.8 mm | 78 mm² |
| W2N (control) | 6.4 mm | 78 mm² (well holds 0.5 cm³) |

W1 to W3 hold the same volume, so a deeper well also has a smaller opening. W2N separates the two: same depth as W2, same opening as W3.

Each well is filled with 1.5% agar gel containing blue food dye (Brilliant Blue FCF), set in 400 mL water at room temperature, stirred gently before each photo, 72 hours, 3 cups per shape. Release is measured as a percentage of each cup's own weighed dose.

## Theory

Dye can only leave through the top face, so release is one-dimensional diffusion out of a slab with a sealed floor (Crank 1975; Siepmann & Siepmann 2012). The half-release time is

  **t50 = 0.197 × L² / D**

where L is the well depth and D is the dye's diffusion coefficient in the gel. My estimate for D is about 4 × 10⁻¹⁰ m²/s, with a plausible range of 3 to 6 × 10⁻¹⁰. Basis: fluorescein, a smaller dye (332 g/mol), diffuses at about 4.9 × 10⁻¹⁰ m²/s in water; small molecules in agarose gels diffuse only 10–20% slower than in water (Lead et al. 2003, doi:10.1021/es025840n; fluorescein value quoted in ACS Omega 2025, doi:10.1021/acsomega.4c06984); Brilliant Blue FCF is larger (793 g/mol), so a bit slower.

## Predictions

1. **Ratio.** Half-release times go up about 4× per shape: **W1 : W2 : W3 ≈ 1 : 4 : 16.** I'll count this as supported if the measured ratios fall within about 3–6 for W2/W1 and 10–25 for W3/W1.
2. **Absolute times** (for D = 4 × 10⁻¹⁰, range in brackets):
   - W1: about 1.4 h (0.9–1.9 h)
   - W2 and W2N: about 5.6 h (3.7–7.5 h)
   - W3: about 22 h (15–30 h)
3. **Same D from every shape.** Fitting the theory curve to each cup gives a D value. If diffusion is the only thing going on, the three shapes' average D values should agree within about 25%.
4. **Deep cup isn't finished at 72 h.** W1 and W2 should be essentially 100% released; W3 about 75–92%.
5. **Depth, not opening size, sets the speed.** W2N should release the same *percentage* of its dose over time as W2 (t50 within the spread of the repeats), even though its opening is half the size. If instead W2N behaves like W3, which has the same opening, then opening area matters and the 1-D picture is wrong.
6. **Shape of the curve.** Release is fastest at the very start and slows down: the amount out goes roughly with the square root of time for the first half of release.

## What it would mean if I'm wrong

- **All three faster than predicted, ratio still about 1 : 4 : 16:** D is higher than my estimate. Fine; the scaling law still holds.
- **Ratio much smaller than 16 (deep cup too fast):** something besides diffusion is moving dye. Likely suspects: gel pulling away from the wall and letting water in, or stirring reaching into the well.
- **W2N a little faster than W2:** dye escaping a small opening spreads sideways into still water more easily than from a wide one. That would show the water around the cups isn't perfectly mixed between stirs.
- **D differs a lot between shapes:** the one-dimensional model is missing something. Check the close-up photos.
- **Calibration jars don't form a smooth line:** the photo method is the problem, not the cups.

## A note on the water side

The theory assumes the water carries dye away as fast as it leaves the gel. Between stirs it doesn't quite. If the water were completely still, the problem would still have only one length scale (the depth), so the 1 : 4 : 16 ratio would still hold; only the fitted D would come out lower. That's why the ratio test is the main prediction and the absolute D value is secondary.

## What this experiment can't show

It says nothing about retatrutide itself, the body, or side effects. The drug-level model (pk_model.py) only illustrates what a given release shape would do to weekly peaks and troughs, and the link from jar hours to body days is an assumption.

## Addendum, 3 December 2026 (still before any data)

Added after realising the right real-world analogy is an **injectable gel depot under the skin** (retatrutide is a subcutaneous injection), and that real long-acting injectables often add a drug-free rate-controlling layer.

New cup **W3C**: a W3 cup (12.8 mm deep, 78 mm² opening) with 0.5 cm³ of dye gel in its bottom 6.4 mm and drug-free gel above it. Same dye dose and opening as W2N, so **W2N vs W3C isolates the barrier layer**. Same diffusion theory, same D (4 × 10⁻¹⁰ m²/s), solved for a dye-loaded bottom layer:

| | W2N (no barrier) | W3C (6.4 mm barrier) |
|---|---|---|
| First 5% released | about 6 minutes | about 7 hours |
| Half released | about 5.6 h | about 38 h (range 26–51 h) |
| Fastest release | at the start (a burst) | about 13 h in, roughly 360× slower |
| Released by 72 h | about 100% | about 76% |

6. **The barrier removes the burst.** W3C should show a lag of several hours before release starts, and no initial burst; W2N should release fastest at the very start.
7. **Same material, same D.** The D fitted to W3C with the two-layer model should agree with the other cups'. If W3C releases much faster than predicted, the layers may not have bonded (a gap or crack lets water reach the dye).
