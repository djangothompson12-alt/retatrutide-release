# Does a cup's depth set its release speed?

A home experiment testing diffusion theory, and what release speed would mean for a once-weekly drug.

The cups model an **injectable gel depot under the skin**. Three 3D-printed PLA cups each hold the same 1.0 cm³ of dye-loaded agar gel, in wells 3.2, 6.4 and 12.8 mm deep. Dye can only leave through the open top, so release should follow one-dimensional diffusion: half-release time scales with depth squared, giving a predicted ratio of **1 : 4 : 16**. A fourth, control cup is as deep as the middle one but as narrow as the deepest. It tests whether depth or opening size sets the speed; theory says depth. A fifth design, the **coated depot**, puts a drug-free gel layer over the dye gel: theory predicts it removes the initial burst entirely (prediction added 3 Dec, still before any data). Release is measured over 72 hours by photographing all jars together, with calibration jars in every photo.

A simple one-compartment drug-level model then asks how release speed changes weekly peaks and troughs for a drug with a 6-day half-life and once-weekly dosing (as reported for retatrutide). This is a teaching model, not a prediction of real drug levels, and not medical advice. No drugs are used: only food dye, agar and water.

## Interactive summary

`docs/index.html` is a one-page interactive summary (live diffusion simulation and the trial re-analysis). With GitHub Pages switched on (Settings → Pages → branch `main`, folder `/docs`) it is served at `https://djangothompson12-alt.github.io/retatrutide-release/`.

## Part 2

[`part2/`](part2/) re-analyses the retatrutide phase 2 trial: two pairs of groups reached the same final dose from different starting doses. Does the starting dose explain nausea beyond the final dose? It does, and the result replicates in the separate type 2 diabetes phase 2 trial.

## Predictions first

[`PREDICTIONS.md`](PREDICTIONS.md) was committed **before the experiment ran**. Check its commit date against the data.

## Files

| File | What it does |
|---|---|
| `print-files/` | STL files for the cups, a one-cup test print and the 20-cup QIDI Q2 plate |
| `release_theory.py` | Diffusion prediction for each cup |
| `analyse_group_photos.py` | Photos → release curves, half-release times and a fitted diffusion coefficient per cup |
| `pk_model.py` | Release speed → weekly peak-to-trough ratio |
| `part2/` | Re-analysis of published trial data: starting vs final dose and nausea |
| `tests/` | Generates fake photos with a known answer and runs the whole pipeline |
| `example-output/` | Predictions and a fake-data run, made before any real data |

```
pip install numpy pillow matplotlib
python release_theory.py
sh tests/run_pipeline_test.sh
```

## Status

- [x] Predictions committed
- [ ] Experiment run
- [x] Part 2 trial re-analysis (data to be double-checked against the papers)
- [ ] Results and write-up

## References

- Crank J (1975). *The Mathematics of Diffusion*, 2nd ed. Oxford University Press.
- Siepmann J, Siepmann F (2012). Modeling of diffusion controlled drug delivery. *J Control Release* 161:351–362.
- Urva S et al. (2022). LY3437943 in type 2 diabetes: phase 1b trial. *Lancet* 400:1869–1881.
- Jastreboff AM et al. (2023). Triple-hormone-receptor agonist retatrutide for obesity: phase 2 trial. *NEJM* 389:514–526.

## AI use

Claude (Anthropic) helped plan the experiment, design the print files, write the theory, analysis and model code, and check sources. The experiment and the write-up are my own.
