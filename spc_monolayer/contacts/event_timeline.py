#!/usr/bin/env python3
"""Timeline of a protein-displacement event: protein P and its partner Q, every saved frame of the chosen stages.
  pair_dist_nm : closest distance between P and Q (shared beads), minimum image
  lipids_*     : lipid-headgroup molecules (DPPC NC3/PO4, POPG GL0/PO4) within 0.6 nm
  water_*      : water beads (W/WF) within 0.6 nm
  height_*     : helix (BB 9-34) centre minus its OWN monolayer's mean PO4 z, in nm, signed so that
                 positive = toward the water (beyond the phosphates), negative = toward the tails/vacuum.
                 Own monolayer = nearest PO4 layer at the first frame; kept fixed for the whole timeline.
Uses whole stages (0-100 ns) - a timeline for looking at events, not part of the averaged results.
Usage: python3 event_timeline.py SYSTEM REPLICA P Q s3,s4,s5,s6
"""
import csv, os, sys
import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance, distance_array

SYS, REP, P, Q = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
STAGES = sys.argv[5].split(",") if len(sys.argv) > 5 else ["s3", "s4", "s5", "s6"]
ROOT = os.path.expanduser("~/gromacs_projects/monolayer_benchmark")
OUT = os.path.join(ROOT, "analysis", "contacts")
CUT = 6.0                 # Angstrom = 0.6 nm
SMOOTH = 10               # running mean over 10 frames = 1 ns, for the plot only (CSV keeps raw values)
NONPROT = "DPPC POPG CHOL W WF NA CL ION"
PALM = ["C1", "C2", "C3", "C4"]

def mi(d, L):             # minimum image along one axis
    return d - L * np.round(d / L)

rows, own = [], {}
for k, stg in enumerate(STAGES):
    d = os.path.join(ROOT, SYS, REP)
    u = mda.Universe(os.path.join(d, stg + ".gro"), os.path.join(d, stg + ".xtc"))
    prot = u.select_atoms(f"not resname {NONPROT}")
    n = prot.n_atoms // 4
    copies = [prot[i * n:(i + 1) * n] for i in range(4)]
    shared = [c[~np.isin(c.names, PALM)] for c in copies]
    helix = [c.select_atoms("name BB and resid 9:34") for c in copies]
    heads = u.select_atoms("(resname DPPC and name NC3 PO4) or (resname POPG and name GL0 PO4)")
    wat = u.select_atoms("resname W WF")
    po4 = u.select_atoms("resname DPPC POPG and name PO4")
    tails = u.select_atoms("resname DPPC POPG and name C4A C4B")
    u.trajectory[0]
    bz0 = u.trajectory.ts.dimensions[2]
    low = (po4.positions[:, 2] % bz0) < bz0 / 2
    lowres = po4[low].resindices
    layers = [(po4[low], tails[np.isin(tails.resindices, lowres)]),
              (po4[~low], tails[~np.isin(tails.resindices, lowres)])]

    def helix_z(i, bz):
        z = helix[i - 1].positions[:, 2]
        z = z - bz * np.round((z - z[0]) / bz)
        return z.mean() % bz

    if not own:
        for i in (P, Q):
            hz = helix_z(i, bz0)
            own[i] = int(np.argmin([abs(mi(hz - (L[0].positions[:, 2] % bz0).mean(), bz0)) for L in layers]))
        print(f"protein {P}: monolayer {'lower' if own[P] == 0 else 'upper'};  protein {Q}: monolayer {'lower' if own[Q] == 0 else 'upper'}")

    for ts in u.trajectory:
        box = ts.dimensions; bz = box[2]
        r = {"stage": stg, "time_ns": round(k * 100 + ts.time / 1000, 2), "stage_time_ns": round(ts.time / 1000, 2),
             "pair_dist_nm": round(distance_array(shared[P - 1].positions, shared[Q - 1].positions, box=box).min() / 10, 3)}
        for i in (P, Q):
            g = shared[i - 1].positions
            pr = capped_distance(g, heads.positions, CUT, box=box, return_distances=False)
            pw = capped_distance(g, wat.positions, CUT, box=box, return_distances=False)
            po, ta = layers[own[i]]
            pz = (po.positions[:, 2] % bz).mean()
            tz = (ta.positions[:, 2] % bz).mean()
            sign = np.sign(mi(pz - tz, bz))          # direction from tail ends to phosphates = toward the water
            r[f"lipids_p{i}"] = len(np.unique(heads.resindices[pr[:, 1]])) if len(pr) else 0
            r[f"water_p{i}"] = len(np.unique(pw[:, 1])) if len(pw) else 0
            r[f"height_p{i}_nm"] = round(mi(helix_z(i, bz) - pz, bz) * sign / 10, 3)
        rows.append(r)
    print(f"  {stg}: {len(u.trajectory)} frames")

tag = f"{SYS.replace('sim30_', '')}_{REP.replace('ladder_', '')}_p{P}"
csv_path = os.path.join(OUT, f"event_timeline_{tag}.csv")
with open(csv_path, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
t = np.array([r["time_ns"] for r in rows])
def sm(key):
    v = np.array([r[key] for r in rows], float)
    return np.convolve(v, np.ones(SMOOTH) / SMOOTH, mode="same")
col = {P: "#eb6834", Q: "#2a78d6"}
fig, ax = plt.subplots(4, 1, figsize=(9, 10), sharex=True)
ax[0].plot(t, sm("pair_dist_nm"), color="#3d3d3a", lw=2)
ax[0].axhline(0.6, color="#8a8a85", ls="--", lw=1.2); ax[0].text(t[-1], 0.6, " contact (0.6 nm)", va="bottom", ha="right", color="#5f5e58", fontsize=9)
ax[0].set_ylabel(f"closest distance\nP{P}–P{Q} (nm)")
for j, (key, lab) in enumerate([("lipids", "lipid headgroup\nneighbours"), ("water", "water beads\nwithin 0.6 nm"),
                                ("height", "height vs own PO4 (nm)\n+ = toward water")], start=1):
    for i in (P, Q):
        k = f"height_p{i}_nm" if key == "height" else f"{key}_p{i}"
        ax[j].plot(t, sm(k), color=col[i], lw=2, label=f"protein {i}" + (" (event)" if i == P else " (partner)"))
    ax[j].set_ylabel(lab)
ax[3].axhline(0, color="#8a8a85", lw=1)
ax[1].legend(frameon=False, loc="upper right")
for a in ax:
    a.grid(True, color="#e6e5e0", lw=0.8)
    for k in range(1, len(STAGES)):
        a.axvline(k * 100, color="#c3c2b7", lw=1)
for k, s in enumerate(STAGES):
    ax[0].text(k * 100 + 50, 1.02, s, transform=ax[0].get_xaxis_transform(), ha="center", color="#5f5e58")
ax[3].set_xlabel("time through the ladder (ns; each stage = 100 ns)")
fig.suptitle(f"{SYS} {REP}: protein {P} and partner {Q}  (1 ns running mean)", y=0.995)
fig.tight_layout()
png = os.path.join(OUT, f"event_timeline_{tag}.png")
fig.savefig(png, dpi=200); fig.savefig(png.replace(".png", ".svg"))
print(f"Saved {csv_path}\n      {png} (+ .svg)")
