# Printing the cups on the QIDI Q2

One plate, 20 cups, about 65 g of PLA. Print `QIDI_Q2_test_cup_W1.3mf` first (one cup, about 20 minutes) to check adhesion. The time estimate appears in QIDI Studio when you slice; expect a few hours.

## Open the plate

Open **`QIDI_Q2_plate_20_cups.3mf`** in QIDI Studio (File → Open, or drag it in). All 20 cups come in already placed and named (W1-1 … W3C-S), centred on the plate, 15 mm apart. If QIDI Studio asks whether to load geometry only, say **yes**. The settings come from the steps below.

If the 3MF gives you any trouble, import `QIDI_Q2_plate_20_cups.stl` instead: same 20 cups, as one object.

Check it against `plate_layout.png`: 5 rows (W1, W2, W2N, W3, W3C), 4 cups per row, spares on the right. W3C cups are identical to W3; they get a different filling.

## Settings

1. **Printer:** QIDI Q2, 0.4 mm nozzle.
2. **Filament:** your PLA profile (QIDI's generic PLA is fine).
3. **Process settings to change** (leave everything else at default):

| Setting | Where in QIDI Studio | Value | Why |
|---|---|---|---|
| Layer height | Quality | **0.2 mm** | Well depths are exact multiples (16, 32 and 64 layers) |
| Wall loops | Strength | **2** | With 100% infill the cup is solid anyway |
| Top shell layers | Strength | **5** | Solid rim |
| Bottom shell layers | Strength | **5** | Solid well floor |
| Sparse infill density | Strength | **100%** | No gaps for water to get into |
| Supports | Support | **Off** | Cups print upright, nothing overhangs |
| Brim | Others | **On, 5 mm** | Stops cups lifting off the plate |
| Bed temperature | Filament | **60–65 °C** | Better grip for PLA |
| First layer speed | Speed | **30 mm/s** | Better first layer |

4. **PLA on the Q2:** set chamber temperature to **0 / off**, keep the front door shut, and **slide the top lid back about halfway** for the whole print. Heat building up in the closed chamber can soften PLA in the nozzle and jam it (heat creep).

5. Slice. In the preview, scrub to the last layers and check each well is an open hole all the way down to a solid floor.

6. Print. Clean the plate first (washing-up liquid and warm water, or isopropyl alcohol) for a good first layer.

## After printing

- **Leak test:** fill one spare cup (W1-S is easiest) with water, leave it on kitchen roll for 10 minutes. Wet paper means reprint with 4 wall loops.
- **Volume check:** on the 0.01 g scale, tare a dry cup and fill the well with water exactly to the rim. W1, W2 and W3 should hold 1.00 g (±0.05); W2N 0.50 g. Check one of each and write the numbers down.
- **Rims:** should be flat. Lightly sand any blob.
- **Label** each cup underneath with a marker, using the names in the layout. W2N and W3 look alike from above; W3 and W3C are the tall ones (14.8 mm vs 8.4 mm); keep the W3C row separate and label it straight away.
