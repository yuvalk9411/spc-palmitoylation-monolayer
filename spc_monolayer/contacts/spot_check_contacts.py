#!/usr/bin/env python3
"""Spot check of popg_contacts.py: for a few frames, compare its setup()/count() per protein with an
independent brute-force count (all protein beads vs all headgroup beads, minimum image done by hand).
Read-only. Counts must match exactly."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.expanduser("~/gromacs_projects/monolayer_benchmark/analysis/contacts"))
import popg_contacts as pc

BOXES = [("sim30_cys", "ladder_r1", "s1"), ("sim30_cys", "ladder_r1", "s4"),
         ("sim30_cyspnd", "ladder_r1", "s1"), ("sim30_cyspnd", "ladder_r1", "s4")]
TIMES_PS = [50000, 75000, 100000]
CUT = pc.CUTOFF_NM * 10                      # Angstrom

def brute(prot_group, head, hres, htype, box):
    if prot_group.n_atoms == 0:
        return np.zeros(3)
    L = box[:3]
    d = head.positions[None, :, :] - prot_group.positions[:, None, :]
    d -= L * np.round(d / L)                 # minimum image (orthorhombic box)
    near = np.any(np.sqrt((d ** 2).sum(axis=2)) <= CUT, axis=0)
    res = {}
    for r, t in zip(hres[near], htype[near]):
        res[r] = t                           # one entry per lipid molecule
    return np.bincount(np.array(list(res.values()), dtype=int), minlength=3)[:3] if res else np.zeros(3)

total = bad = 0
print(f"{'box':28s}{'time':>8s}{'prot':>5s}{'part':>7s}   code [POPG DPPC CHOL]   brute force       ")
for sysname, rep, stg in BOXES:
    u = pc.universe(sysname, rep, stg)
    copies, shared, palm, head, htype, hres, nmol = pc.setup(u)
    times = np.array([ts.time for ts in u.trajectory[::1]]) if False else None
    for want in TIMES_PS:
        i = int(np.argmin(np.abs(np.array([u.trajectory[k].time for k in (0, len(u.trajectory) - 1)]) - want)))
        # find the frame closest to the wanted time
        dt = u.trajectory.dt
        t0 = u.trajectory[0].time
        k = int(round((want - t0) / dt)); k = max(0, min(k, len(u.trajectory) - 1))
        ts = u.trajectory[k]
        box = ts.dimensions
        if not np.allclose(box[3:], 90):
            sys.exit(f"box is not orthorhombic ({box[3:]}) - brute force assumes 90 degree angles")
        parts = [("shared", shared)] + ([("palm", palm)] if sum(p.n_atoms for p in palm) else [])
        for pname, grp in parts:
            code = pc.count(grp, head, htype, hres, box)
            for j, g in enumerate(grp):
                b = brute(g, head, hres, htype, box)
                ok = np.array_equal(code[j].astype(int), b.astype(int))
                total += 1; bad += (not ok)
                flag = "" if ok else "   <-- MISMATCH"
                print(f"{sysname + ' ' + rep + ' ' + stg:28s}{ts.time/1000:7.0f}ns{j + 1:>5d}{pname:>7s}"
                      f"   {str(code[j].astype(int).tolist()):22s}{str(b.astype(int).tolist()):18s}{flag}")
print(f"\n{total - bad} of {total} comparisons match" + ("  -> ALL MATCH" if bad == 0 else "  -> paste this output to Claude"))
