# Bead release runs: protocol

One run = one jar of dyed alginate beads in stirred water, photographed by the Pi every 5 s.

## Stock solutions (make once, label, keep in the fridge up to a week)

| Stock | Recipe |
|---|---|
| Blue alginate | 1.5 g sodium alginate + 100 ml distilled water + E133 to a clear mid-blue (note exactly how much). Blend or stir until smooth, then rest 1 h for bubbles to rise. |
| Methylene-blue alginate | Same, with methylene blue instead of E133, to a similar shade. Gloves on. |
| Calcium bath, standard | 1.0 g calcium chloride in 100 ml distilled water |
| Calcium bath, strong | 4.0 g calcium chloride in 100 ml distilled water |

Use distilled water throughout. Tap-water calcium starts gelling the alginate early.

## Bead sizes

| Size | How | Expected radius |
|---|---|---|
| Small | 5 ml syringe + 25G blunt needle | about 1 mm |
| Medium | 3 ml plastic pipette | about 1.7 mm |
| Large | 5 ml measuring spoon, tipped in gently | about 4-5 mm |

Drip from 5 cm above the calcium bath. Leave beads in the bath **10 minutes** (same every time), then lift out with the tea strainer and rinse for **5 seconds** in distilled water. Pat dry on kitchen roll.

**Radius:** weigh 20 beads together. Radius in mm = 10 x (3 x mass_g / (4 x 3.1416 x 20))^(1/3). Gel density is close to water, so this is better than a ruler. Write it in run.txt.

## Calibration jars (they set the 100% line)

Each run uses **2.00 g of beads in 100 ml of water**. So 100% means "2.00 g of the same dyed alginate fully mixed into 100 ml":

| Jar | Dyed alginate stock stirred into 100 ml distilled water |
|---|---|
| 0 | none |
| 25 | 0.50 g |
| 50 | 1.00 g |
| 100 | 2.00 g |

Make a fresh set from each stock (blue and methylene blue need their own).

## A run

1. Stirrer in its slot on the rig, light pad on, lab lights the same every time (curtains shut).
2. `python3 pi_capture.py run --every 5 --minutes 30 --out run01_small_std --cal 0,25,50,100`
   Use `--minutes 120` for large beads.
3. Photograph each calibration jar when asked, on the stirrer at the slowest steady speed.
4. Put the run jar (100 ml distilled water + stir bar) in place, stirring.
5. Weigh 2.00 g of beads, tip them in, press Enter **at the same moment**.
6. After the run, write `run.txt`:
   ```
   radius_mm=1.02
   box=0.50,0.35,0.04
   ```
7. `python3 bead_analysis.py check run01_small_std`. The red box must sit in clear water above the beads and stir bar. Adjust `box` and re-check.
8. `python3 bead_analysis.py fit run01_small_std`

## The run list (3 repeats each)

| Runs | Beads | Bath | Dye | Tests |
|---|---|---|---|---|
| 1-3 | small | standard | E133 | size |
| 4-6 | medium | standard | E133 | size |
| 7-9 | large | standard | E133 | size |
| 10-12 | medium | strong | E133 | crosslinking |
| 13-15 | medium | standard | methylene blue | binding |

Then: `python3 bead_analysis.py compare run01* run02* ... run09*` gives the t50 against radius² line, the pooled D, and the bead size a week-long diffusion depot would need.

## Predictions (date these in PREDICTIONS.md before run 1)

1. t50 is proportional to radius²: the large beads take about 20 times longer than the small ones.
2. The strong calcium bath slows release, but by less than 2 times (the pores still pass a small dye).
3. Methylene blue (smaller than E133) still comes out slower, and not all of it: f_inf clearly below 1, because it binds to the negatively charged alginate.
4. Extrapolating the line, a bead would need a radius of several centimetres to take a week by diffusion alone.

## Known weak points (say them first)

- Beads shrink or swell a little in water; radius is measured before the run only.
- The first few seconds of a small-bead run are the least reliable (pressing Enter by hand).
- Distilled water slowly pulls calcium out of alginate; runs are short enough that this should be small. Check one large-bead run for beads softening.
- A dye is not a peptide; alginate is not PLGA. The runs test the physics, not a product.
