#!/usr/bin/env python3
"""
pi_capture.py - time-lapse photos of the bead-release jars on a Raspberry Pi camera.

Photos are named by minutes since you pressed Enter (0.000.jpg, 0.250.jpg ...), and every
real capture time goes into times.csv, so the analysis never relies on the schedule.

Exposure, gain and white balance are locked after a short warm-up. Auto-exposure would
quietly brighten the picture as the water turns blue and fake the colour change.

Usage on the Pi:
    python3 pi_capture.py preview                 one photo -> preview.jpg, to check framing
    python3 pi_capture.py run --every 5 --minutes 30 --out run1 --cal 0,25,50,100
                                                   calibration photos first, then one run:
                                                   a photo every 5 s for 30 min
"""
import argparse
import csv
import sys
import time
from pathlib import Path

try:
    from picamera2 import Picamera2
except ImportError:
    sys.exit("picamera2 not found. On Raspberry Pi OS: sudo apt install -y python3-picamera2")


def start_camera(warmup_s=3.0):
    cam = Picamera2()
    cam.configure(cam.create_still_configuration(main={"size": (2304, 1296)}))
    cam.start()
    time.sleep(warmup_s)                      # let auto-exposure settle on the backlight
    m = cam.capture_metadata()
    cam.set_controls({
        "AeEnable": False,
        "AwbEnable": False,
        "ExposureTime": m["ExposureTime"],
        "AnalogueGain": m["AnalogueGain"],
        "ColourGains": m["ColourGains"],
    })
    time.sleep(1.0)                           # controls take a couple of frames to apply
    print(f"Locked: exposure {m['ExposureTime']} us, gain {m['AnalogueGain']:.2f}, "
          f"colour gains {m['ColourGains'][0]:.2f}/{m['ColourGains'][1]:.2f}")
    return cam


def preview():
    cam = start_camera()
    cam.capture_file("preview.jpg")
    cam.stop()
    print("Saved preview.jpg. Check every jar is in frame, evenly lit and not overexposed.")


def run(every_s, minutes, out, cal):
    if every_s < 2:
        sys.exit("Use --every 2 or more; a full-resolution capture takes about a second.")
    out = Path(out)
    photos = out / "photos"
    photos.mkdir(parents=True, exist_ok=True)
    if any(photos.iterdir()):
        sys.exit(f"{photos} already has photos. Use a new --out name for each run.")

    cam = start_camera()
    if cal:                                    # same camera lock as the run, so they compare directly
        (out / "cal").mkdir(exist_ok=True)
        for pct in cal:
            input(f"Put calibration jar {pct}% on the stirrer (stirring), then press Enter... ")
            time.sleep(2)
            cam.capture_file(str(out / "cal" / f"{pct}.jpg"))
        input("Calibration done. Put the run jar (water only, stirring) in place, then press Enter... ")
    n_shots = int(minutes * 60 // every_s) + 1
    input(f"{n_shots} photos, one every {every_s} s. Drop the beads in, then press Enter at once... ")
    t0 = time.monotonic()

    with open(out / "times.csv", "w", newline="") as f:
        log = csv.writer(f)
        log.writerow(["file", "minutes"])
        for i in range(n_shots):
            target = t0 + i * every_s
            while time.monotonic() < target:
                time.sleep(min(0.05, target - time.monotonic()))
            planned = i * every_s / 60
            name = f"{planned:.3f}.jpg"
            cam.capture_file(str(photos / name))
            actual = (time.monotonic() - t0) / 60
            log.writerow([name, f"{actual:.4f}"])
            f.flush()                          # keep times.csv complete if the run is stopped
            print(f"\r{i + 1}/{n_shots}  {actual:6.2f} min", end="", flush=True)
    cam.stop()
    print(f"\nDone. Photos in {photos}, times in {out / 'times.csv'}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    sub.add_parser("preview")
    r = sub.add_parser("run")
    r.add_argument("--every", type=float, default=15, help="seconds between photos (default 15)")
    r.add_argument("--minutes", type=float, default=60, help="run length in minutes (default 60)")
    r.add_argument("--out", required=True, help="folder for this run, e.g. run1_small_beads")
    r.add_argument("--cal", default="0,25,50,100",
                   help="calibration jar percentages to photograph first; '' to skip")
    a = p.parse_args()
    preview() if a.cmd == "preview" else run(a.every, a.minutes, a.out, [c for c in a.cal.split(",") if c.strip()])
