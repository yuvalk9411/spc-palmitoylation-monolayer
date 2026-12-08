#!/usr/bin/env python3
"""Read-only check: how far each cysp r1 helix centre sits beyond the PO4 plane at s2 and s4,
and the longest continuous run above the 1.2 nm exclusion threshold (50 frames = 5 ns needed).
LOCAL (R = 2.5 nm, the measure the exclusion rule uses) is the one that counts; GLOBAL shown for comparison."""
import os
import pandas as pd
F = os.path.expanduser("~/gromacs_projects/monolayer_benchmark/analysis/depth/depth_tilt_frames.csv.gz")
d = pd.read_csv(F)
s = d[(d.system == "sim30_cyspnd") & (d.replica == "ladder_r1") & d.stage.isin(["s2", "s4"])].copy()

def longest(x, thr=1.2):
    run = best = 0
    for v in x:
        run = run + 1 if v > thr else 0
        best = max(best, run)
    return best

for label, dc, pc in [("LOCAL R = 2.5 nm (used by the rule)", "depth_R2.5", "po4_R2.5"),
                      ("global (comparison only)", "depth_global", "po4_global")]:
    s["beyond"] = s[dc] - s[pc]
    print(f"\n{label}")
    print(f"{'stage':6s}{'protein':>8s}{'mean beyond PO4':>17s}{'max':>7s}{'longest run >1.2 nm':>22s}")
    for (stg, p), g in s.sort_values("time_ps").groupby(["stage", "protein"]):
        b = g["beyond"].dropna()
        n = longest(b.values)
        print(f"{stg:6s}{p:>8}{b.mean():17.2f}{b.max():7.2f}{n:>12d} frames ({n/10:.1f} ns)")
