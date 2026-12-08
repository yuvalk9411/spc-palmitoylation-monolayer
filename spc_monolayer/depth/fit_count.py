#!/usr/bin/env python3
"""
Count-only scan (no depth/tilt): how often does each patch radius have fewer than
MIN_BEADS own-monolayer PO4 or tail-end beads around each helix centre?
Every 5th saved frame in 50-100 ns, sim30_cys and sim30_cyspnd, r1-r3, s1-s8.
Uses the same selections as depth_tilt.py (imported from it).
"""
import os
import numpy as np
import pandas as pd
import MDAnalysis as mda
from depth_tilt import (setup, leaflets, start_leaflets, helix_geom, mi, BASE, OUT,
                        SYSTEMS, REPLICAS, STAGES, START_PS, END_PS, MIN_BEADS)

RADII = [1.5, 2.0, 2.5, 3.0]   # nm
STRIDE = 5                     # every 5th saved frame (0.5 ns)

rows = []
for sysn in SYSTEMS:
    for rep in REPLICAS:
        d = os.path.join(BASE, sysn, rep)
        u1 = mda.Universe(os.path.join(d, "s1.gro"), os.path.join(d, "s1.xtc"))
        start = start_leaflets(u1, setup(u1))
        for st in STAGES:
            u = mda.Universe(os.path.join(d, f"{st}.gro"), os.path.join(d, f"{st}.xtc"))
            sel = setup(u)
            u.trajectory[0]
            lp, lt = leaflets(sel, u.dimensions[2])
            for ts in u.trajectory[::STRIDE]:
                if ts.time < START_PS - 1e-6 or ts.time > END_PS + 1e-6:
                    continue
                box = ts.dimensions[:3].astype(float)
                P, T = sel["po4"].positions, sel["tails"].positions
                for i, h in enumerate(sel["helix"]):
                    c, _ = helix_geom(h, box)
                    k = start[i]
                    dP = mi(P[lp == k] - c, box)
                    dT = mi(T[lt == k] - c, box)
                    rP = dP[:, 0] ** 2 + dP[:, 1] ** 2
                    rT = dT[:, 0] ** 2 + dT[:, 1] ** 2
                    for R in RADII:
                        nP = int((rP < (R * 10) ** 2).sum())
                        nT = int((rT < (R * 10) ** 2).sum())
                        rows.append(dict(system=sysn, replica=rep, stage=st, protein=i + 1,
                                         R_nm=R, n_po4=nP, n_tail=nT,
                                         fail=(nP < MIN_BEADS) or (nT < MIN_BEADS)))
            print(f"{sysn} {rep} {st} done")

df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "fit_count.csv"), index=False)
pd.set_option("display.width", 200)
print(f"\n=== % of protein-frames that FAIL (< {MIN_BEADS} PO4 or tail beads), by system and radius ===")
print((df.groupby(["system", "R_nm"]).fail.mean() * 100).unstack().round(1).to_string())
print("\n=== % failing by system x stage, R = 2 nm ===")
print((df[df.R_nm == 2.0].groupby(["system", "stage"]).fail.mean() * 100).unstack().round(1).to_string())
print("\n=== Worst single box x protein at R = 2 nm (% failing) ===")
w = df[df.R_nm == 2.0].groupby(["system", "replica", "stage", "protein"]).fail.mean() * 100
print(w.sort_values(ascending=False).head(10).round(1).to_string())
print("\n=== Median PO4 beads in patch, by system and radius ===")
print(df.groupby(["system", "R_nm"]).n_po4.median().unstack().to_string())
