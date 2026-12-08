#!/usr/bin/env python3
"""What is each SP-C next to? For one system/replica, every 10th frame in 50-100 ns of each stage:
  lipid-headgroup molecules (DPPC NC3/PO4, POPG GL0/PO4), water beads (W) and other SP-C copies within 0.6 nm
  of the protein's shared beads, plus the helix (BB 9-34) height relative to its nearest PO4 layer.
Helps tell apart: left into the water (many W, few lipids), into the vacuum (few of everything),
or clustered with another protein (other-protein contact = 1)."""
import sys, os
import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance

SYS, REP = (sys.argv[1], sys.argv[2]) if len(sys.argv) > 2 else ("sim30_cys", "ladder_r2")
STAGES = ["s3", "s4", "s5", "s6", "s7", "s8"]
ROOT = os.path.expanduser("~/gromacs_projects/monolayer_benchmark")
CUT = 6.0                       # Angstrom = 0.6 nm
NONPROT = "DPPC POPG CHOL W WF NA CL ION"
PALM = ["C1", "C2", "C3", "C4"]

print(f"{SYS} {REP}  (means over every 10th frame, 50-100 ns)")
print(f"{'stg':3} {'prot':4} {'lipids':>7} {'water':>7} {'other SP-C':>10} {'helix z - PO4 layer (nm)':>25}")
for stg in STAGES:
    d = os.path.join(ROOT, SYS, REP)
    u = mda.Universe(os.path.join(d, stg + ".gro"), os.path.join(d, stg + ".xtc"))
    prot = u.select_atoms(f"not resname {NONPROT}")
    per = prot.n_atoms // 4
    copies = [prot[i * per:(i + 1) * per] for i in range(4)]
    shared = [c[~np.isin(c.names, PALM)] for c in copies]
    helix = [c.select_atoms("name BB and resid 9:34") for c in copies]
    heads = u.select_atoms("(resname DPPC and name NC3 PO4) or (resname POPG and name GL0 PO4)")
    po4 = u.select_atoms("resname DPPC POPG and name PO4")
    wat = u.select_atoms("resname W WF")
    i0 = int(round((50000 - u.trajectory[0].time) / u.trajectory.dt))
    acc = np.zeros((4, 4)); nf = 0
    for ts in u.trajectory[i0::10]:
        box = ts.dimensions; bz = box[2]
        pz = po4.positions[:, 2] % bz
        lay = [pz[pz < bz / 2].mean(), pz[pz >= bz / 2].mean()]
        for i in range(4):
            g = shared[i].positions
            pr = capped_distance(g, heads.positions, CUT, box=box, return_distances=False)
            nl = len(np.unique(heads.resindices[pr[:, 1]])) if len(pr) else 0
            pw = capped_distance(g, wat.positions, CUT, box=box, return_distances=False)
            nw = len(np.unique(pw[:, 1])) if len(pw) else 0
            others = [j for j in range(4) if j != i and
                      len(capped_distance(g, shared[j].positions, CUT, box=box, return_distances=False)) > 0]
            hz = helix[i].positions[:, 2].mean() % bz
            dz = min(lay, key=lambda L: abs(hz - L))
            acc[i] += [nl, nw, len(others), (hz - dz) / 10]
        nf += 1
    for i in range(4):
        a = acc[i] / nf
        print(f"{stg:3} {i+1:4d} {a[0]:7.1f} {a[1]:7.1f} {a[2]:10.2f} {a[3]:25.2f}")
    print()
