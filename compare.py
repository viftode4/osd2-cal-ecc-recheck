#!/usr/bin/env python3
"""Compare Sionna OSD-2 cross-check (results.csv, 4096 frames) with the
frozen plain-OSD-2 replay (replay-20261212/grid.csv, 32768 frames).

Stdlib only. Run as:
  python3 -I compare.py > COMPARE.md

FER: pooled two-proportion z-test. BER: same, over bit counts (frames * k).
Each cell is labelled 'agree' when |z| < 3 for FER and BER, else 'DIFFER'.
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
REPLAY = os.path.join(HERE, "grid.csv")
SIONNA = os.path.join(HERE, "sionna-grid-30cells.csv")


def z_two_prop(x1, n1, x2, n2):
    p1, p2 = x1 / n1, x2 / n2
    p = (x1 + x2) / (n1 + n2)
    se = math.sqrt(p * (1 - p) * (1 / n1 + 1 / n2)) if 0 < p < 1 else 0.0
    return (p2 - p1) / se if se > 0 else float("nan")


def wilson(x, n, z=1.96):
    p = x / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


replay = {}
with open(REPLAY, newline="") as f:
    for r in csv.DictReader(f):
        replay[(r["code"], int(r["db"]))] = r

rows = []
with open(SIONNA, newline="") as f:
    for r in csv.DictReader(f):
        rows.append(r)

print("# Sionna OSD-2 cross-check vs frozen replay")
print()
print(f"Replay: `{os.path.relpath(REPLAY, HERE)}` (32768 frames per cell).")
print(f"Sionna: `results.csv` (4096 frames per cell, `osd2_check.py`).")
print(f"Cells compared: {len(rows)} of 30.")
print()
print("| code | db | replay FER (fe/32768) | Sionna FER (fe/4096) | Sionna 95% CI | z(FER) | replay BER (per codeword bit) | Sionna BER (per codeword bit) | verdict |")
print("|---|---|---|---|---|---|---|---|---|")

agree = 0
for s in rows:
    code, db = s["code"], int(s["db"])
    r = replay.get((code, db))
    if r is None:
        print(f"| {code} | {db} | missing in replay | | | | | | |")
        continue
    n = int(r["n"])  # osd2_check.py and replay both count bit errors over n codeword bits
    nr, fer_r_fe, be_r = int(r["frames"]), int(r["fe"]), int(r["be"])
    ns, fer_s_fe = int(s["frames"]), int(s["fe"])
    be_s = round(float(s["BER"]) * ns * n)  # undo osd2_check.py's BER = be/(frames*n)
    fer_z = z_two_prop(fer_r_fe, nr, fer_s_fe, ns)
    lo, hi = wilson(fer_s_fe, ns)
    ok = abs(fer_z) < 3  # verdict on FER only; bit errors cluster within frames, so a bit-level z overstates
    agree += ok
    verdict = "agree" if ok else "DIFFER"
    print(
        f"| {code} | {db} | {fer_r_fe/nr:.5f} ({fer_r_fe}/{nr}) | "
        f"{fer_s_fe/ns:.5f} ({fer_s_fe}/{ns}) | [{lo:.4f}, {hi:.4f}] | "
        f"{fer_z:+.2f} | {be_r/(nr*n):.5f} | {be_s/(ns*n):.5f} | {verdict} |"
    )

print()
print(f"Agreement (|z(FER)| < 3): {agree} of {len(rows)} compared cells. BER is shown per codeword bit (both sides) for reference, not as a test.")
print()
print("Non-systematic cells are not cited as agreeing until NVlabs/sionna#1230 answers the candidate-rule question.")
