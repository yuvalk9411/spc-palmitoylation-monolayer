#!/usr/bin/env python3
"""Geometry reference numbers for the 'helix out of the film' rule. Uses NO depth/position results.
 A) Headgroup offset (sim30_none): how far DPPC NC3 and POPG GL0 beads sit beyond their monolayer's mean PO4 z,
    measured along tails -> PO4 (= toward the water). Mean and 90th percentile, per stage.
 B) Helix radius (sim30_cys, sim30_cyspnd): residues 9-34 of each SP-C (shared beads, no palmitoyl beads);
    distance of beads from the helix principal axis (fitted to BB beads). BB only, and BB + side chains.
    A Martini bead radius (BEAD_R) is added to give the outer edge.
Every 10th frame (1 ns) in 50-100 ns of each stage."""
import csv, os
import numpy as np
import MDAnalysis as mda

ROOT = os.path.expanduser("~/gromacs_projects/monolayer_benchmark")
OUT = os.path.join(ROOT, "analysis", "depth")
REPLICAS = ["ladder_r1", "ladder_r2", "ladder_r3"]
STAGES = [f"s{i}" for i in range(1, 9)]
START_PS, STRIDE = 50000, 10
BEAD_R = 0.235            # nm, Martini regular bead radius (sigma 0.47 nm / 2)
NONPROT = "DPPC POPG CHOL W WF NA CL ION"
PALM = ["C1", "C2", "C3", "C4"]

def mi(d, L):
    return d - L * np.round(d / L)

def frames(u):
    i0 = int(round((START_PS - u.trajectory[0].time) / u.trajectory.dt))
    return u.trajectory[i0::STRIDE]

rows = []
# ---------- A) headgroup offset beyond PO4 ----------
print("A) Headgroup offset beyond the PO4 layer, toward the water (sim30_none, nm)")
print(f"{'stage':5} {'NC3 mean':>9} {'NC3 p90':>8} {'GL0 mean':>9} {'GL0 p90':>8}")
allA = {"NC3": [], "GL0": []}
for stg in STAGES:
    off = {"NC3": [], "GL0": []}
    for rep in REPLICAS:
        d = os.path.join(ROOT, "sim30_none", rep)
        u = mda.Universe(os.path.join(d, stg + ".gro"), os.path.join(d, stg + ".xtc"))
        po4 = u.select_atoms("resname DPPC POPG and name PO4")
        tails = u.select_atoms("resname DPPC POPG and name C4A C4B")
        nc3 = u.select_atoms("resname DPPC and name NC3")
        gl0 = u.select_atoms("resname POPG and name GL0")
        u.trajectory[0]; bz0 = u.trajectory.ts.dimensions[2]
        lowres = po4[(po4.positions[:, 2] % bz0) < bz0 / 2].resindices
        for ts in frames(u):
            bz = ts.dimensions[2]
            for lower in (True, False):
                sel = lambda g: g[np.isin(g.resindices, lowres) == lower]
                p, t = sel(po4), sel(tails)
                pz = (p.positions[:, 2] % bz).mean(); tz = (t.positions[:, 2] % bz).mean()
                sign = np.sign(mi(pz - tz, bz))
                for name, g in (("NC3", sel(nc3)), ("GL0", sel(gl0))):
                    off[name] += list(mi(g.positions[:, 2] - pz, bz) * sign / 10)
    r = {"part": "A_headgroup", "stage": stg}
    for name in ("NC3", "GL0"):
        v = np.array(off[name]); allA[name] += list(v)
        r[f"{name}_mean_nm"] = round(float(v.mean()), 3); r[f"{name}_p90_nm"] = round(float(np.percentile(v, 90)), 3)
    rows.append(r)
    print(f"{stg:5} {r['NC3_mean_nm']:9.3f} {r['NC3_p90_nm']:8.3f} {r['GL0_mean_nm']:9.3f} {r['GL0_p90_nm']:8.3f}")
A_mean = max(np.mean(allA["NC3"]), np.mean(allA["GL0"]))
A_p90 = max(np.percentile(allA["NC3"], 90), np.percentile(allA["GL0"], 90))

# ---------- B) helix radius ----------
print("\nB) Helix radius, residues 9-34 (distance from helix axis, nm; bead centres, before adding bead radius)")
print(f"{'system':13} {'BB mean':>8} {'BB p90':>7} {'BB+SC mean':>11} {'BB+SC p90':>10}")
allB = {}
for sysname in ("sim30_cys", "sim30_cyspnd"):
    bb_d, all_d = [], []
    for rep in REPLICAS:
        for stg in STAGES:
            d = os.path.join(ROOT, sysname, rep)
            u = mda.Universe(os.path.join(d, stg + ".gro"), os.path.join(d, stg + ".xtc"))
            prot = u.select_atoms(f"not resname {NONPROT}")
            n = prot.n_atoms // 4
            hel = []
            for i in range(4):
                c = prot[i * n:(i + 1) * n]
                h = c[(c.resids >= 9) & (c.resids <= 34) & ~np.isin(c.names, PALM)]
                hel.append((h, h.names == "BB"))
            for ts in frames(u):
                L = ts.dimensions[:3]
                for h, isbb in hel:
                    x = h.positions.copy()
                    x = x - L * np.round((x - x[0]) / L)          # make the helix whole across the box edge
                    bb = x[isbb]; c0 = bb.mean(axis=0)
                    a = np.linalg.svd(bb - c0)[2][0]              # principal axis of the BB beads
                    v = x - c0
                    dist = np.linalg.norm(v - np.outer(v @ a, a), axis=1) / 10
                    bb_d += list(dist[isbb]); all_d += list(dist)
    bb_d, all_d = np.array(bb_d), np.array(all_d)
    allB[sysname] = all_d
    r = {"part": "B_helix", "stage": sysname, "BB_mean_nm": round(float(bb_d.mean()), 3),
         "BB_p90_nm": round(float(np.percentile(bb_d, 90)), 3), "all_mean_nm": round(float(all_d.mean()), 3),
         "all_p90_nm": round(float(np.percentile(all_d, 90)), 3)}
    rows.append(r)
    print(f"{sysname:13} {r['BB_mean_nm']:8.3f} {r['BB_p90_nm']:7.3f} {r['all_mean_nm']:11.3f} {r['all_p90_nm']:10.3f}")
B_outer = np.percentile(np.concatenate(list(allB.values())), 90) + BEAD_R

with open(os.path.join(OUT, "geometry_reference.csv"), "w", newline="") as f:
    keys = sorted({k for r in rows for k in r}, key=lambda k: (k != "part", k != "stage", k))
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)

print("\nSummary (inputs for YOUR threshold; the choice of combination and any margin is yours)")
print(f"  headgroup offset beyond PO4: mean {A_mean:.2f} nm, 90th percentile {A_p90:.2f} nm  (larger of NC3/GL0)")
print(f"  helix outer radius (90th pct of BB+SC distance from axis + bead radius {BEAD_R}): {B_outer:.2f} nm")
print(f"  e.g. mean headgroup offset + helix outer radius = {A_mean + B_outer:.2f} nm beyond the PO4 layer")
print(f"       90th-pct headgroup offset + helix outer radius = {A_p90 + B_outer:.2f} nm beyond the PO4 layer")
print(f"Saved {OUT}/geometry_reference.csv")
