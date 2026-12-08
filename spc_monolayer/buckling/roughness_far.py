#!/usr/bin/env python3
"""
Far-field PO4 roughness and buckling (student's choices, Nov 21 2026).
As roughness.py, but in each leaflet only PO4 beads farther than FAR_NM (x-y, minimum
image) from the helix centre of every protein that STARTED in that leaflet are used.
The protein-free control has no proteins, so all its PO4 beads count.
Per frame, per leaflet: SD of the kept PO4 heights about their mean; averaged over
50-100 ns; box value = larger leaflet. Baseline = s1 far-field values of all three
systems (3 replicas x 2 leaflets each); threshold = mean + 3 SD; buckled if above.

Usage:  python3 roughness_far.py --check
        python3 roughness_far.py
"""
import os, sys
import numpy as np
import pandas as pd
import MDAnalysis as mda
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "depth"))
from depth_tilt import setup as dt_setup, start_leaflets, helix_geom   # same helix as depth

BASE = os.path.expanduser("~/gromacs_projects/monolayer_benchmark")
OUT = os.path.join(BASE, "analysis", "buckling")
SYSTEMS = {"sim30_none": "No protein (control)",
           "sim30_cys": "Non-palmitoylated SP-C",
           "sim30_cyspnd": "Palmitoylated SP-C"}
REPLICAS = ["ladder_r1", "ladder_r2", "ladder_r3"]
STAGES = [f"s{i}" for i in range(1, 9)]
TARGET = {"s1": 30, "s2": 20, "s3": 10, "s4": 0, "s5": 10, "s6": 20, "s7": 30, "s8": 40}
START_PS, END_PS = 50000.0, 100000.0

FAR_NM = 2.5                       # student choice (main); --far X for sensitivity
for _i, _a in enumerate(sys.argv):
    if _a == "--far":
        FAR_NM = float(sys.argv[_i + 1])
TAG = "" if FAR_NM == 2.5 else f"_{FAR_NM:g}nm"
BASELINE_STAGE = "s1"
BASELINE_SYSTEMS = list(SYSTEMS)
N_SD = 3.0
BUCKLED_C, FLAT_C = "#c8553d", "#e6e6e6"


def mi(d, L):
    return d - L * np.round(d / L)


def starts(sysn, rep):
    if sysn == "sim30_none":
        return None
    d = os.path.join(BASE, sysn, rep)
    u1 = mda.Universe(os.path.join(d, "s1.gro"), os.path.join(d, "s1.xtc"))
    return start_leaflets(u1, dt_setup(u1))


def kept_heights(P, lp, k, centres, start, box):
    Pk = P[lp == k]
    keep = np.ones(len(Pk), bool)
    for i, c in enumerate(centres):
        if start[i] != k:
            continue
        dxy = mi(Pk[:, :2] - c[:2], box[:2])
        keep &= (dxy ** 2).sum(1) >= (FAR_NM * 10.0) ** 2
    return Pk[keep, 2], int(keep.sum())


def far_roughness(u, start):
    po4 = u.select_atoms("resname DPPC POPG and name PO4")
    u.trajectory[0]
    lp = ((po4.positions[:, 2] % u.dimensions[2]) >= u.dimensions[2] / 2).astype(int)
    helix = dt_setup(u)["helix"] if start is not None else []
    vals, kept = {0: [], 1: []}, {0: [], 1: []}
    for ts in u.trajectory:
        if ts.time < START_PS - 1e-6 or ts.time > END_PS + 1e-6:
            continue
        box = ts.dimensions[:3].astype(float)
        P = po4.positions.astype(float)
        centres = [helix_geom(h, box)[0] for h in helix]
        for k in (0, 1):
            zk, n = kept_heights(P, lp, k, centres, start, box)
            dz = mi(zk - zk[0], box[2])
            dz -= dz.mean()
            vals[k].append(dz.std() / 10.0)
            kept[k].append(n)
    res = {k: (float(np.mean(vals[k])), float(np.mean(kept[k])), int(np.min(kept[k]))) for k in (0, 1)}
    return res, len(vals[0])


def check():
    for sysn in SYSTEMS:
        start = starts(sysn, "ladder_r1")
        d = os.path.join(BASE, sysn, "ladder_r1")
        u = mda.Universe(os.path.join(d, "s4.gro"), os.path.join(d, "s4.xtc"))
        po4 = u.select_atoms("resname DPPC POPG and name PO4")
        u.trajectory[0]
        lp = ((po4.positions[:, 2] % u.dimensions[2]) >= u.dimensions[2] / 2).astype(int)
        helix = dt_setup(u)["helix"] if start is not None else []
        for ts in u.trajectory:
            if ts.time >= START_PS - 1e-6:
                break
        box = ts.dimensions[:3].astype(float)
        P = po4.positions.astype(float)
        centres = [helix_geom(h, box)[0] for h in helix]
        n = [kept_heights(P, lp, k, centres, start, box)[1] for k in (0, 1)]
        print(f"{sysn} r1 s4 @ 50 ns: PO4 per leaflet {[int((lp == k).sum()) for k in (0, 1)]}; "
              f"far-field PO4 kept {n}; starting monolayers {start}")
    print(f"\nFar-field cutoff {FAR_NM} nm. Check done - no roughness computed.")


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
            start = starts(sysn, rep)
            for st in STAGES:
                d = os.path.join(BASE, sysn, rep)
                u = mda.Universe(os.path.join(d, f"{st}.gro"), os.path.join(d, f"{st}.xtc"))
                r, nfr = far_roughness(u, start)
                for k in (0, 1):
                    L.append(dict(system=sysn, replica=rep, stage=st, leaflet=k, frames=nfr,
                                  roughness_nm=r[k][0], po4_kept_mean=r[k][1], po4_kept_min=r[k][2]))
                print(f"{sysn:13s} {rep} {st}: lower {r[0][0]:.3f}  upper {r[1][0]:.3f} nm  "
                      f"(PO4 kept {r[0][1]:.0f}/{r[1][1]:.0f})")
    L = pd.DataFrame(L)
    L.to_csv(os.path.join(OUT, f"roughness_far{TAG}_per_leaflet.csv"), index=False)

    base = L[(L.stage == BASELINE_STAGE) & (L.system.isin(BASELINE_SYSTEMS))].roughness_nm
    thr = base.mean() + N_SD * base.std(ddof=1)
    B = L.groupby(["system", "replica", "stage"]).roughness_nm.max().reset_index()
    B["buckled"] = B.roughness_nm > thr
    B["excluded"] = [ex.get((r.system, r.replica, r.stage), False) for r in B.itertuples()]
    B["threshold_nm"] = thr
    B.to_csv(os.path.join(OUT, f"roughness_far{TAG}_per_box.csv"), index=False)

    print(f"\nFar-field baseline ({BASELINE_STAGE}, {len(base)} leaflet values): mean {base.mean():.3f} nm, "
          f"SD {base.std(ddof=1):.3f} nm, range {base.min():.3f}-{base.max():.3f}")
    print(f"Threshold = mean + {N_SD:g} SD = {thr:.3f} nm")
    print(f"Fewest far-field PO4 kept in any leaflet-frame: {int(L.po4_kept_min.min())}")
    pd.set_option("display.width", 200)
    for sysn in SYSTEMS:
        t = B[B.system == sysn].pivot(index="replica", columns="stage", values="roughness_nm")[STAGES]
        flag = B[B.system == sysn].pivot(index="replica", columns="stage", values="buckled")[STAGES]
        print(f"\n{SYSTEMS[sysn]}  (* = buckled)\n{(t.round(3).astype(str) + np.where(flag, '*', ' ')).to_string()}")

    old = os.path.join(OUT, "roughness_per_box.csv")
    if os.path.exists(old):
        o = pd.read_csv(old)[["system", "replica", "stage", "buckled"]].rename(columns={"buckled": "buckled_whole_film"})
        m = B.merge(o, on=["system", "replica", "stage"])
        ch = m[m.buckled != m.buckled_whole_film]
        print(f"\nLabels that changed vs whole-film roughness: {len(ch)} of {len(m)}")
        if len(ch):
            print(ch[["system", "replica", "stage", "buckled_whole_film", "buckled"]].to_string(index=False))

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
                ax.text(j + 0.48, i + 0.46, f"{r.roughness_nm:.3f}", ha="center", va="center",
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
    handles = [Patch(facecolor=BUCKLED_C, label=f"Buckled (far-field roughness > {thr:.3f} nm)"),
               Patch(facecolor=FLAT_C, label="Not buckled"),
               Patch(facecolor="white", edgecolor="#555555", hatch="///", label="Excluded box")]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=True, bbox_to_anchor=(0.5, 0.0))
    fig.text(0.01, 0.995, f"Far-field PO4 roughness (nm; beads > {FAR_NM} nm from proteins), larger leaflet; "
             f"threshold = {BASELINE_STAGE} mean + {N_SD:g} SD", fontsize=9, va="top", color="#333333")
    fig.tight_layout(rect=(0, 0.06, 1, 0.97))
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"buckling_grid_far{TAG}.{ext}"), dpi=300)
    print(f"\nSaved roughness_far_per_leaflet.csv, roughness_far_per_box.csv, buckling_grid_far.png/.svg in {OUT}")


if __name__ == "__main__":
    check() if "--check" in sys.argv else main()
