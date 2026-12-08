#!/usr/bin/env python3
"""
Monolayer buckling by PO4 roughness (student's choice, Nov 21 2026).
Per frame, per leaflet: roughness = SD of PO4 heights about the leaflet's mean height
(a periodic film's average plane is flat, so the reference plane is horizontal).
Averaged over every saved frame in 50-100 ns. Box value = larger of its two leaflets.
Baseline = s1 values (BASELINE_SYSTEMS x 3 replicas x 2 leaflets);
threshold = baseline mean + N_SD x SD (N_SD = 3). Buckled if box value > threshold.
Exclusions (protein systems) read from analysis/depth/depth_tilt_per_replica.csv.

Usage:  python3 roughness.py --check     (counts only)
        python3 roughness.py
"""
import os, sys
import numpy as np
import pandas as pd
import MDAnalysis as mda
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle

BASE = os.path.expanduser("~/gromacs_projects/monolayer_benchmark")
OUT = os.path.join(BASE, "analysis", "buckling")
SYSTEMS = {"sim30_none": "No protein (control)",
           "sim30_cys": "Non-palmitoylated SP-C",
           "sim30_cyspnd": "Palmitoylated SP-C"}
REPLICAS = ["ladder_r1", "ladder_r2", "ladder_r3"]
STAGES = [f"s{i}" for i in range(1, 9)]
TARGET = {"s1": 30, "s2": 20, "s3": 10, "s4": 0, "s5": 10, "s6": 20, "s7": 30, "s8": 40}
START_PS, END_PS = 50000.0, 100000.0

BASELINE_STAGE = "s1"
BASELINE_SYSTEMS = list(SYSTEMS)   # all three; use ["sim30_none"] for protein-free only
N_SD = 3.0
BUCKLED_C, FLAT_C = "#c8553d", "#e6e6e6"


def mi(d, L):
    return d - L * np.round(d / L)


def leaflet_index(u, po4):
    u.trajectory[0]
    Lz = u.dimensions[2]
    return ((po4.positions[:, 2] % Lz) >= Lz / 2).astype(int)   # 0 lower, 1 upper


def roughness(u):
    po4 = u.select_atoms("resname DPPC POPG and name PO4")
    lp = leaflet_index(u, po4)
    vals = {0: [], 1: []}
    for ts in u.trajectory:
        if ts.time < START_PS - 1e-6 or ts.time > END_PS + 1e-6:
            continue
        Lz = ts.dimensions[2]
        z = po4.positions[:, 2].astype(float)
        for k in (0, 1):
            zk = z[lp == k]
            d = mi(zk - zk[0], Lz)
            d -= d.mean()
            vals[k].append(d.std() / 10.0)                     # A -> nm
    return {k: (np.mean(v), np.std(v)) for k, v in vals.items()}, len(vals[0]), \
           [int((lp == k).sum()) for k in (0, 1)]


def check():
    for sysn in SYSTEMS:
        d = os.path.join(BASE, sysn, "ladder_r1")
        u = mda.Universe(os.path.join(d, "s1.gro"), os.path.join(d, "s1.xtc"))
        po4 = u.select_atoms("resname DPPC POPG and name PO4")
        lp = leaflet_index(u, po4)
        n = sum(1 for ts in u.trajectory if START_PS - 1e-6 <= ts.time <= END_PS + 1e-6)
        print(f"{sysn} r1 s1: PO4 per leaflet {[int((lp == k).sum()) for k in (0, 1)]}; frames in window {n}")
    print(f"Baseline: stage {BASELINE_STAGE}, systems {BASELINE_SYSTEMS}, threshold = mean + {N_SD:g} SD")
    print("Check done - no roughness computed.")


def load_exclusions():
    f = os.path.join(BASE, "analysis", "depth", "depth_tilt_per_replica.csv")
    if not os.path.exists(f):
        print("WARNING: depth_tilt_per_replica.csv not found - no exclusions marked")
        return {}
    d = pd.read_csv(f)
    return {(r.system, r.replica, r.stage): str(r.excluded).strip().lower() in ("true", "1", "yes")
            for r in d.itertuples()}


def main():
    os.makedirs(OUT, exist_ok=True)
    ex = load_exclusions()
    L = []
    for sysn in SYSTEMS:
        for rep in REPLICAS:
            for st in STAGES:
                d = os.path.join(BASE, sysn, rep)
                u = mda.Universe(os.path.join(d, f"{st}.gro"), os.path.join(d, f"{st}.xtc"))
                r, nfr, npo4 = roughness(u)
                for k in (0, 1):
                    L.append(dict(system=sysn, replica=rep, stage=st, leaflet=k, n_po4=npo4[k],
                                  frames=nfr, roughness_nm=r[k][0], roughness_frame_sd=r[k][1]))
                print(f"{sysn:13s} {rep} {st}: lower {r[0][0]:.3f}  upper {r[1][0]:.3f} nm")
    L = pd.DataFrame(L)
    L.to_csv(os.path.join(OUT, "roughness_per_leaflet.csv"), index=False)

    base = L[(L.stage == BASELINE_STAGE) & (L.system.isin(BASELINE_SYSTEMS))].roughness_nm
    thr = base.mean() + N_SD * base.std(ddof=1)
    B = L.groupby(["system", "replica", "stage"]).roughness_nm.max().reset_index()
    B["buckled"] = B.roughness_nm > thr
    B["excluded"] = [ex.get((r.system, r.replica, r.stage), False) for r in B.itertuples()]
    B["threshold_nm"] = thr
    B.to_csv(os.path.join(OUT, "roughness_per_box.csv"), index=False)

    print(f"\nBaseline ({BASELINE_STAGE}, {len(base)} leaflet values from {BASELINE_SYSTEMS}): "
          f"mean {base.mean():.3f} nm, SD {base.std(ddof=1):.3f} nm, range {base.min():.3f}-{base.max():.3f}")
    print(f"Threshold = mean + {N_SD:g} SD = {thr:.3f} nm")
    pd.set_option("display.width", 200)
    for sysn in SYSTEMS:
        t = B[B.system == sysn].pivot(index="replica", columns="stage", values="roughness_nm")[STAGES]
        flag = B[B.system == sysn].pivot(index="replica", columns="stage", values="buckled")[STAGES]
        show = t.round(3).astype(str) + np.where(flag, "*", " ")
        print(f"\n{SYSTEMS[sysn]}  (* = buckled)\n{show.to_string()}")

    fig, axes = plt.subplots(3, 1, figsize=(9.5, 6.6))
    for ax, (sysn, label) in zip(axes, SYSTEMS.items()):
        d = B[B.system == sysn]
        for i, rep in enumerate(REPLICAS):
            for j, st in enumerate(STAGES):
                r = d[(d.replica == rep) & (d.stage == st)]
                if not len(r):
                    continue
                r = r.iloc[0]
                ax.add_patch(Rectangle((j, i), 0.96, 0.92, facecolor=BUCKLED_C if r.buckled else FLAT_C,
                                       edgecolor="#555555" if r.excluded else "white",
                                       hatch="///" if r.excluded else None, lw=0.8))
                ax.text(j + 0.48, i + 0.46, f"{r.roughness_nm:.2f}", ha="center", va="center",
                        fontsize=8.5, color="white" if r.buckled else "#222222")
        ax.set_xlim(0, 8); ax.set_ylim(3, 0)
        ax.set_xticks(np.arange(8) + 0.48)
        ax.set_xticklabels([f"{s}\n{TARGET[s]}" for s in STAGES], fontsize=8)
        ax.set_yticks(np.arange(3) + 0.46); ax.set_yticklabels(["r1", "r2", "r3"], fontsize=9)
        ax.set_title(label, fontsize=10, loc="left")
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
    axes[-1].set_xlabel("Stage (target tension, mN/m)")
    handles = [Patch(facecolor=BUCKLED_C, label=f"Buckled (roughness > {thr:.2f} nm)"),
               Patch(facecolor=FLAT_C, label="Not buckled"),
               Patch(facecolor="white", edgecolor="#555555", hatch="///", label="Excluded box")]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=True, bbox_to_anchor=(0.5, 0.0))
    fig.text(0.01, 0.995, f"PO4 roughness (nm), larger leaflet; threshold = {BASELINE_STAGE} mean + {N_SD:g} SD",
             fontsize=9, va="top", color="#333333")
    fig.tight_layout(rect=(0, 0.06, 1, 0.97))
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"buckling_grid.{ext}"), dpi=300)
    print(f"\nSaved roughness_per_leaflet.csv, roughness_per_box.csv, buckling_grid.png/.svg in {OUT}")


if __name__ == "__main__":
    check() if "--check" in sys.argv else main()
