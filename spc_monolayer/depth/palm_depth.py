#!/usr/bin/env python3
"""
Palmitoyl chain-end depth (palmitoylated SP-C only). Same calculation as helix depth
(depth_tilt.py v2), with the point = the C4 bead of each palmitoyl chain (Cys5, Cys6).
Patch is centred on each C4 bead: own starting monolayer, R = R_MAIN (2.5 nm),
>= MIN_BEADS PO4 and tail-end beads. 0 = local tail-end plane, + toward headgroups,
measured along the local PO4-plane normal. Every saved frame, 50-100 ns.
Exclusions are read from depth_tilt_per_replica.csv.

Usage:  python3 palm_depth.py --check     (bead identities and counts only)
        python3 palm_depth.py
"""
import os, sys
import numpy as np
import pandas as pd
import MDAnalysis as mda
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from depth_tilt import (setup, leaflets, start_leaflets, local_fit, mi, BASE, OUT, REPLICAS,
                        STAGES, START_PS, END_PS, R_MAIN, MIN_BEADS, NONPROT, NCOPY, PLOT_STAGES)

SYS = "sim30_cyspnd"
ZAXIS = np.array([0.0, 0.0, 1.0])      # placeholder axis; tilt output is not used here
HELIX_C, PALM_C = "#eb6834", "#9c3d12"


def palm_beads(u):
    prot = u.select_atoms(f"not resname {NONPROT}")
    n = len(prot) // NCOPY
    out = []
    for i in range(NCOPY):
        copy = prot[i * n:(i + 1) * n]
        c4 = copy.select_atoms("name C4")
        first = copy.residues[0].resid
        out.append((c4, [int(a.resid - first + 1) for a in c4], [a.resname for a in c4]))
    return out


def check():
    for rep in REPLICAS:
        d = os.path.join(BASE, SYS, rep)
        u = mda.Universe(os.path.join(d, "s1.gro"), os.path.join(d, "s1.xtc"))
        pb = palm_beads(u)
        print(f"{rep} s1: C4 beads per protein {[len(p[0]) for p in pb]} (expect 2); "
              f"residue no. within copy {[p[1] for p in pb]} (expect [5, 6]); "
              f"residue names {[p[2] for p in pb]}")
    d = os.path.join(BASE, SYS, "ladder_r1")
    u1 = mda.Universe(os.path.join(d, "s1.gro"), os.path.join(d, "s1.xtc"))
    start = start_leaflets(u1, setup(u1))
    u = mda.Universe(os.path.join(d, "s4.gro"), os.path.join(d, "s4.xtc"))
    sel, pb = setup(u), palm_beads(u)
    u.trajectory[0]
    lp, lt = leaflets(sel, u.dimensions[2])
    for ts in u.trajectory:
        if ts.time >= START_PS - 1e-6:
            break
    box = ts.dimensions[:3].astype(float)
    P, T = sel["po4"].positions, sel["tails"].positions
    for i in range(NCOPY):
        k = start[i]
        msg = []
        for a, rn in zip(pb[i][0], pb[i][1]):
            dP = mi(P[lp == k] - a.position, box)
            dT = mi(T[lt == k] - a.position, box)
            R2 = (R_MAIN * 10) ** 2
            msg.append(f"res {rn}: PO4 {int((dP[:, 0]**2 + dP[:, 1]**2 < R2).sum())}, "
                       f"tail ends {int((dT[:, 0]**2 + dT[:, 1]**2 < R2).sum())}")
        print(f"   r1 s4 @ 50 ns, protein {i + 1}: " + "; ".join(msg))
    print(f"\nPatch R = {R_MAIN} nm, minimum {MIN_BEADS} beads. Check done - no depths computed.")


def main():
    rows = []
    for rep in REPLICAS:
        d = os.path.join(BASE, SYS, rep)
        u1 = mda.Universe(os.path.join(d, "s1.gro"), os.path.join(d, "s1.xtc"))
        start = start_leaflets(u1, setup(u1))
        for st in STAGES:
            u = mda.Universe(os.path.join(d, f"{st}.gro"), os.path.join(d, f"{st}.xtc"))
            sel, pb = setup(u), palm_beads(u)
            u.trajectory[0]
            lp, lt = leaflets(sel, u.dimensions[2])
            rec = {(i, j): [] for i in range(NCOPY) for j in range(len(pb[i][0]))}
            for ts in u.trajectory:
                if ts.time < START_PS - 1e-6 or ts.time > END_PS + 1e-6:
                    continue
                box = ts.dimensions[:3].astype(float)
                P = sel["po4"].positions.astype(float)
                T = sel["tails"].positions.astype(float)
                for i in range(NCOPY):
                    k = start[i]
                    for j, a in enumerate(pb[i][0]):
                        res = local_fit(a.position.astype(float), ZAXIS, P[lp == k], T[lt == k],
                                        box, R_MAIN * 10.0)
                        rec[(i, j)].append((np.nan, np.nan) if res is None else (res[0], res[1]))
            for (i, j), v in rec.items():
                v = np.array(v)
                rows.append(dict(system=SYS, replica=rep, stage=st, protein=i + 1,
                                 residue=pb[i][1][j], frames=len(v),
                                 frames_fit_failed=int(np.isnan(v[:, 0]).sum()),
                                 palm_depth_nm=np.nanmean(v[:, 0]), palm_depth_sd=np.nanstd(v[:, 0]),
                                 po4_depth_nm=np.nanmean(v[:, 1])))
            print(f"{rep} {st} done")
    P = pd.DataFrame(rows)
    P.to_csv(os.path.join(OUT, "palm_depth_per_chain.csv"), index=False)

    R = P.groupby(["system", "replica", "stage"]).agg(
        palm_depth_nm=("palm_depth_nm", "mean"), po4_depth_at_palm_nm=("po4_depth_nm", "mean"),
        fit_failed=("frames_fit_failed", "sum")).reset_index()
    dt = pd.read_csv(os.path.join(OUT, "depth_tilt_per_replica.csv"))
    dt = dt[dt.system == SYS][["system", "replica", "stage", "APL_nm2", "depth_local_nm",
                               "po4_depth_local_nm", "excluded", "reason"]]
    R = R.merge(dt, on=["system", "replica", "stage"], how="left")
    R = R.rename(columns={"depth_local_nm": "helix_depth_nm"})
    R["excluded"] = R.excluded.astype(str).str.lower().isin(["true", "1", "yes"])
    R.to_csv(os.path.join(OUT, "palm_depth_per_replica.csv"), index=False)

    pd.set_option("display.width", 200)
    print("\n" + R[["replica", "stage", "APL_nm2", "helix_depth_nm", "palm_depth_nm",
                    "po4_depth_at_palm_nm", "excluded"]].round(3).to_string(index=False))
    print(f"\nFrames where the palmitoyl patch fit failed: {int(P.frames_fit_failed.sum())} "
          f"of {int(P.frames.sum())}")

    d = R[R.stage.isin(PLOT_STAGES)]
    fig, ax = plt.subplots(figsize=(7.8, 4.6))
    for col, c, mk, lab in [("helix_depth_nm", HELIX_C, "^", "Helix centre"),
                            ("palm_depth_nm", PALM_C, "D", "Palmitoyl chain ends (C4)")]:
        inc, exc = d[~d.excluded], d[d.excluded]
        ax.scatter(inc.APL_nm2, inc[col], marker=mk, s=60, color=c, label=lab, zorder=3)
        if len(exc):
            ax.scatter(exc.APL_nm2, exc[col], marker=mk, s=60, facecolor="none",
                       edgecolor=c, lw=1.5, zorder=3)
    y = d[~d.excluded].po4_depth_local_nm.mean()
    ax.axhline(y, ls="--", color="#555555", lw=1.2, label=f"Mean local PO4 depth ({y:.2f} nm)")
    ax.axhline(0, ls=":", color="#888888", lw=1, label="Tail ends (0)")
    for st in PLOT_STAGES:
        ax.annotate(st, (d[d.stage == st].APL_nm2.mean(), 1.0), xycoords=("data", "axes fraction"),
                    textcoords="offset points", xytext=(0, 3), ha="center", fontsize=8, color="#333333")
    h, _ = ax.get_legend_handles_labels()
    if d.excluded.any():
        h.append(Line2D([], [], marker="o", ls="", markerfacecolor="none",
                        markeredgecolor="#333333", label="Excluded box (hollow)"))
    ax.legend(handles=h, loc="upper left", bbox_to_anchor=(1.02, 1), frameon=True)
    ax.set_xlabel("Area per lipid (nm²)")
    ax.set_ylabel("Depth from local tail ends (nm)")
    ax.set_title("Palmitoylated SP-C", fontsize=11)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"palm_depth_compression.{ext}"), dpi=300)
    print(f"\nSaved palm_depth_per_chain.csv, palm_depth_per_replica.csv, "
          f"palm_depth_compression.png/.svg in {OUT}")


if __name__ == "__main__":
    check() if "--check" in sys.argv else main()
