#!/usr/bin/env python3
"""
make_rig.py - one-piece base that fixes the camera, the stirrer and the light pad in the same
places for every run, so every photo of every run is framed the same.

Side view along the base (x):
    [camera post]  ---- 120 mm ---->  [stirrer + jar]  ---- 70 mm ---->  [light pad slot]

Measure your kit, then regenerate:
    python3 make_rig.py --stirrer-w 120 --stirrer-top 45 --jar-h 70 --pad-t 6

All parts are boxes, so slicers treat the overlaps as one solid. Print flat side down,
3 walls, 15% infill (it carries no load; 100% infill would waste hours).
"""
import argparse
import struct

import numpy as np


def box(x0, y0, z0, x1, y1, z1):
    v = np.array([[x, y, z] for x in (x0, x1) for y in (y0, y1) for z in (z0, z1)], float)
    faces = [(0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3)]
    tris = []
    for a, b, c, d in faces:
        tris += [(v[a], v[b], v[c]), (v[a], v[c], v[d])]
    return tris


def build(a):
    T = []
    L = a.camera_dist + a.stirrer_w / 2 + a.pad_gap + 20       # spine length
    W = 40
    T += box(0, -W / 2, 0, L, W / 2, a.base_t)                   # spine

    # camera post and plate; lens window centred at the jar's mid-height
    cam_z = a.base_t + a.stirrer_top + a.jar_h / 2
    T += box(0, -30, 0, 40, 30, a.base_t)                        # wider foot
    T += box(5, -10, a.base_t, 25, 10, cam_z + 22)               # post
    px0, px1 = 25, 28                                            # plate faces +x
    win = 7                                                      # half-width of the 14 mm lens window
    T += box(px0, -20, cam_z - 22, px1, 20, cam_z - win)
    T += box(px0, -20, cam_z + win, px1, 20, cam_z + 22)
    T += box(px0, -20, cam_z - win, px1, -win, cam_z + win)
    T += box(px0, win, cam_z - win, px1, 20, cam_z + win)

    # stirrer stops: back and both sides, so the stirrer drops into the same spot every time
    sx0 = 28 + a.camera_dist - a.stirrer_w / 2
    sx1 = sx0 + a.stirrer_w
    hw = a.stirrer_w / 2
    T += box(sx1, -hw - 6, a.base_t, sx1 + 6, hw + 6, a.base_t + 12)       # back stop
    T += box(sx0, -hw - 6, 0, sx1 + 6, -hw, a.base_t + 12)                  # side stop
    T += box(sx0, hw, 0, sx1 + 6, hw + 6, a.base_t + 12)                    # side stop
    T += box(sx0, -hw - 6, 0, sx1 + 6, hw + 6, a.base_t)                    # floor under stirrer

    # light-pad slot: two rails across the spine
    rx = sx1 + a.pad_gap
    T += box(rx, -80, 0, rx + 8, 80, a.base_t + 25)
    T += box(rx + 8 + a.pad_t, -80, 0, rx + 16 + a.pad_t, 80, a.base_t + 25)
    T += box(rx, -80, 0, rx + 16 + a.pad_t, 80, a.base_t)
    return T, cam_z


def write_stl(tris, path):
    with open(path, "wb") as f:
        f.write(b"release rig base".ljust(80, b" "))
        f.write(struct.pack("<I", len(tris)))
        for t in tris:
            t = np.array(t)
            n = np.cross(t[1] - t[0], t[2] - t[0])
            n = n / (np.linalg.norm(n) or 1)
            f.write(struct.pack("<12fH", *n, *t.ravel(), 0))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--stirrer-w", type=float, default=110, help="stirrer width/depth, mm (square footprint)")
    p.add_argument("--stirrer-top", type=float, default=45, help="height of the stirrer's top surface, mm")
    p.add_argument("--jar-h", type=float, default=70, help="jar height, mm")
    p.add_argument("--camera-dist", type=float, default=120, help="lens to jar centre, mm")
    p.add_argument("--pad-gap", type=float, default=15, help="stirrer back to light pad, mm")
    p.add_argument("--pad-t", type=float, default=6, help="light pad thickness, mm")
    p.add_argument("--base-t", type=float, default=4)
    p.add_argument("--out", default="rig_base.stl")
    a = p.parse_args()
    tris, cam_z = build(a)
    write_stl(tris, a.out)
    pts = np.array(tris).reshape(-1, 3)
    print(f"{a.out}: {len(tris)} triangles, footprint {np.ptp(pts[:, 0]):.0f} x {np.ptp(pts[:, 1]):.0f} mm, "
          f"height {pts[:, 2].max():.0f} mm, lens centre {cam_z:.0f} mm above the bed")
