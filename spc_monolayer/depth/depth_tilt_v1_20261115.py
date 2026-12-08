#!/usr/bin/env python3
"""Helix depth and tilt of SP-C, sim30_cys vs sim30_cyspnd, with the student's exclusion rule (Nov 15, 2026).
  Depth  = z(helix centre: BB beads, residues 9-34) - mean z(C4A/C4B tail-end beads of DPPC + POPG in the protein's
           OWN STARTING monolayer), signed positive toward the headgroups. 0 = mean tail end. (nm)
  PO4 depth = same for that monolayer's PO4 beads (reference for where the headgroups sit).
  Tilt   = angle between the helix principal axis (BB 9-34) and z, 0-90 deg (0 = upright, 90 = flat).
  Every saved frame in 50-100 ns of each stage (501 frames).
Exclusion rule (whole box, that stage), identical for both groups:
  (a) any protein's helix centre is > OUT_NM beyond its monolayer's PO4 layer for >= MIN_RUN consecutive frames, or
  (b) any protein is not in the monolayer it started in (at s1, first frame).
  OUT_NM = 0.52 (90th-pct headgroup reach beyond PO4) + 0.71 (helix outer radius) = 1.23 -> 1.2 nm  (geometry_reference.py)
Excluded data are still computed, saved and marked; they are left out of the averages.
Usage:  python3 depth_tilt.py --check   (bead counts / starting monolayers only, no results)
        python3 depth_tilt.py           (full analysis + CSVs + figures)"""
import argparse, csv, os, sys
import numpy as np
import MDAnalysis as mda

ROOT = os.path.expanduser("~/gromacs_projects/monolayer_benchmark")
OUT = os.path.join(ROOT, "analysis", "depth")
# ---- settings (your decisions) ----
SYSTEMS = {"sim30_cys": "Non-palmitoylated SP-C", "sim30_cyspnd": "Palmitoylated SP-C"}
REPLICAS = ["ladder_r1", "ladder_r2", "ladder_r3"]
STAGES = [f"s{i}" for i in range(1, 9)]
START_PS, END_PS = 50000, 100000
OUT_NM = 1.2            # out-of-film threshold beyond PO4 (nm)
MIN_RUN = 50            # consecutive frames (50 x 100 ps = 5 ns)
PLOT_STAGES = ["s1", "s2", "s3", "s4"]   # compression stages on the figures
NONPROT = "DPPC POPG CHOL W WF NA CL ION"
COLORS = {"sim30_cys": "#2a78d6", "sim30_cyspnd": "#eb6834"}
MARKERS = {"sim30_cys": "o", "sim30_cyspnd": "^"}
# -----------------------------------

def mi(d, L):
    return d - L * np.round(d / L)

def setup(u):
    prot = u.select_atoms(f"not resname {NONPROT}")
    n = prot.n_atoms // 4
    helix = [prot[i * n:(i + 1) * n].select_atoms("name BB and resid 9:34") for i in range(4)]
    po4 = u.select_atoms("resname DPPC POPG and name PO4")
    tails = u.select_atoms("resname DPPC POPG and name C4A C4B")
    u.trajectory[0]; bz0 = u.trajectory.ts.dimensions[2]
    lowres = po4[(po4.positions[:, 2] % bz0) < bz0 / 2].resindices
    layers = [(po4[np.isin(po4.resindices, lowres)], tails[np.isin(tails.resindices, lowres)]),
              (po4[~np.isin(po4.resindices, lowres)], tails[~np.isin(tails.resindices, lowres)])]
    nlip = sum(len(u.select_atoms(f"resname {r}").residues) for r in ("DPPC", "POPG", "CHOL"))
    return helix, layers, nlip

def helix_geom(h, box):
    L = box[:3]
    x = h.positions.copy()
    x = x - L * np.round((x - x[0]) / L)
    c = x.mean(axis=0)
    a = np.linalg.svd(x - c)[2][0]
    tilt = np.degrees(np.arccos(min(1.0, abs(a[2]))))
    return c[2] % box[2], tilt

def longest_run(mask):
    best = cur = 0
    for m in mask:
        cur = cur + 1 if m else 0; best = max(best, cur)
    return best

def main(check=False):
    prot_rows, rep_rows = [], []
    for sysname in SYSTEMS:
        for rep in REPLICAS:
            start_layer = None
            for stg in STAGES:
                d = os.path.join(ROOT, sysname, rep)
                if not os.path.exists(os.path.join(d, stg + ".xtc")):
                    print(f"  (missing {sysname}/{rep}/{stg})"); continue
                u = mda.Universe(os.path.join(d, stg + ".gro"), os.path.join(d, stg + ".xtc"))
                helix, layers, nlip = setup(u)
                if start_layer is None:                     # starting monolayer: s1, first frame
                    ts = u.trajectory[0]; bz = ts.dimensions[2]
                    lz = [(L[0].positions[:, 2] % bz).mean() for L in layers]
                    start_layer = [int(np.argmin([abs(mi(helix_geom(h, ts.dimensions)[0] - z, bz)) for z in lz])) for h in helix]
                if check:
                    print(f"{sysname} {rep} {stg}: BB beads per helix {[h.n_atoms for h in helix]}; "
                          f"PO4 per monolayer {[L[0].n_atoms for L in layers]}; tail-end beads {[L[1].n_atoms for L in layers]}; "
                          f"starting monolayer (0 = lower, 1 = upper) {start_layer}")
                    break
                i0 = int(round((START_PS - u.trajectory[0].time) / u.trajectory.dt))
                dep = [[] for _ in range(4)]; pod = [[] for _ in range(4)]; til = [[] for _ in range(4)]
                near = [[] for _ in range(4)]; apl = []
                for ts in u.trajectory[i0:]:
                    if ts.time > END_PS + 1e-6:
                        break
                    box = ts.dimensions; bz = box[2]
                    lay = []
                    for po, ta in layers:
                        pz = (po.positions[:, 2] % bz).mean(); tz = (ta.positions[:, 2] % bz).mean()
                        lay.append((pz, tz, np.sign(mi(pz - tz, bz))))
                    for i, h in enumerate(helix):
                        hz, tilt = helix_geom(h, box)
                        pz, tz, sg = lay[start_layer[i]]
                        dep[i].append(mi(hz - tz, bz) * sg / 10)
                        pod[i].append(mi(pz - tz, bz) * sg / 10)
                        til[i].append(tilt)
                        near[i].append(int(np.argmin([abs(mi(hz - L[0], bz)) for L in lay])))
                    apl.append(box[0] * box[1] / 100 / (nlip / 2))
                reasons = []
                for i in range(4):
                    D, P = np.array(dep[i]), np.array(pod[i])
                    run = longest_run((D - P) > OUT_NM)
                    now = int(round(np.mean(near[i])))
                    flagged, moved = run >= MIN_RUN, now != start_layer[i]
                    if flagged: reasons.append(f"p{i+1} beyond {OUT_NM} nm for {run/10:.1f} ns")
                    if moved: reasons.append(f"p{i+1} not in starting monolayer")
                    prot_rows.append({"system": sysname, "replica": rep, "stage": stg, "protein": i + 1,
                        "monolayer_start": "lower" if start_layer[i] == 0 else "upper",
                        "monolayer_now": "lower" if now == 0 else "upper",
                        "depth_nm": round(D.mean(), 3), "depth_SD_nm": round(D.std(), 3),
                        "PO4_depth_nm": round(P.mean(), 3), "helix_minus_PO4_nm": round((D - P).mean(), 3),
                        "tilt_deg": round(float(np.mean(til[i])), 1), "tilt_SD_deg": round(float(np.std(til[i])), 1),
                        "longest_run_beyond_ns": round(run / 10, 1), "flagged": flagged, "moved": moved})
                excl = bool(reasons)
                rep_rows.append({"system": sysname, "replica": rep, "stage": stg, "frames": len(apl),
                    "APL_all_nm2": round(float(np.mean(apl)), 4),
                    "depth_nm": round(float(np.mean([np.mean(x) for x in dep])), 3),
                    "PO4_depth_nm": round(float(np.mean([np.mean(x) for x in pod])), 3),
                    "tilt_deg": round(float(np.mean([np.mean(x) for x in til])), 1),
                    "excluded": excl, "reason": "; ".join(reasons)})
                r = rep_rows[-1]
                print(f"  {sysname:13} {rep} {stg}: APL {r['APL_all_nm2']:.4f}  depth {r['depth_nm']:6.2f}  "
                      f"PO4 {r['PO4_depth_nm']:5.2f}  tilt {r['tilt_deg']:5.1f}{'   EXCLUDED: ' + r['reason'] if excl else ''}")
    if check:
        print("\nCheck done - no depth/tilt results computed."); return
    for name, rows in (("depth_tilt_per_protein.csv", prot_rows), ("depth_tilt_per_replica.csv", rep_rows)):
        with open(os.path.join(OUT, name), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("\nExcluded boxes (rule a: > %.1f nm beyond PO4 for >= %.0f ns; rule b: left starting monolayer):" % (OUT_NM, MIN_RUN / 10))
    ex = [r for r in rep_rows if r["excluded"]]
    for r in ex or [{"system": "none", "replica": "", "stage": "", "reason": ""}]:
        print(f"  {r['system']} {r['replica']} {r['stage']}  {r['reason']}")
    plot(rep_rows)
    print(f"\nSaved in {OUT}: depth_tilt_per_protein.csv, depth_tilt_per_replica.csv, depth_compression.png/.svg, tilt_compression.png/.svg")

def plot(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    plt.rcParams.update({"font.size": 12, "axes.spines.top": False, "axes.spines.right": False})
    pts = [r for r in rows if r["stage"] in PLOT_STAGES]
    for key, ylab, name in (("depth_nm", "Helix depth (nm)\n0 = mean lipid tail end, + = toward headgroups", "depth"),
                            ("tilt_deg", "Helix tilt from monolayer normal (°)", "tilt")):
        fig, ax = plt.subplots(figsize=(8.5, 5))
        handles = []
        for s, label in SYSTEMS.items():
            for excl in (False, True):
                g = [r for r in pts if r["system"] == s and r["excluded"] == excl]
                if g:
                    ax.scatter([r["APL_all_nm2"] for r in g], [r[key] for r in g], s=70, marker=MARKERS[s],
                               facecolor="none" if excl else COLORS[s], edgecolor=COLORS[s],
                               linewidth=1.8 if excl else 1.2, zorder=3)
            handles.append(Line2D([], [], color=COLORS[s], marker=MARKERS[s], ls="none", markersize=9, label=label))
        if any(r["excluded"] for r in pts):
            handles.append(Line2D([], [], color="#5f5e58", marker="o", markerfacecolor="none", ls="none",
                                  markersize=9, label="excluded by rule (shown, not averaged)"))
        if key == "depth_nm":
            po = np.mean([r["PO4_depth_nm"] for r in pts if not r["excluded"]])
            ax.axhline(po, color="#8a8a85", ls="--", lw=1.4, zorder=1)
            handles.append(Line2D([], [], color="#8a8a85", ls="--", label=f"mean PO4 depth ({po:.2f} nm)"))
        for stg in PLOT_STAGES:
            g = [r for r in pts if r["stage"] == stg]
            if g:
                ax.annotate(stg, (np.mean([r["APL_all_nm2"] for r in g]), max(r[key] for r in g)),
                            textcoords="offset points", xytext=(0, 10), ha="center", color="#5f5e58", fontsize=11)
        ax.set_xlabel("Area per lipid (nm²)"); ax.set_ylabel(ylab)
        ax.grid(True, color="#e6e5e0", lw=0.8, zorder=0)
        ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1), frameon=True, edgecolor="#c3c2b7", fancybox=False)
        fig.tight_layout()
        for ext in ("png", "svg"):
            fig.savefig(os.path.join(OUT, f"{name}_compression.{ext}"), dpi=300, bbox_inches="tight")
        plt.close(fig)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--check", action="store_true")
    main(check=ap.parse_args().check)
