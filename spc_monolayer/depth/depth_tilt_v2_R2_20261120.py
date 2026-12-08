#!/usr/bin/env python3
"""
SP-C helix depth and tilt with a LOCAL reference (v2, Nov 20 2026).

Student's definitions:
  Helix        = BB beads of residues 9-34 (9th-34th BB bead of each SP-C copy).
  Local patch  = beads of the protein's OWN starting monolayer within R (x-y distance)
                 of the helix centre. R = 2.5 nm (main). Fit needs >= 10 PO4 and >= 10 tail-end beads.
  Local normal = normal of a plane fitted to the patch's PO4 beads.
  Depth        = helix centre's distance above a plane fitted to the patch's C4A/C4B
                 tail ends (DPPC + POPG, no cholesterol), along the local normal;
                 0 = tail ends, positive toward the headgroups. Helix centre only.
  Tilt         = angle between helix axis (principal axis) and the local normal, 0-90 deg
                 (0 = upright along the normal, 90 = flat along the film).
  Exclusion    = whole box excluded for a stage if any protein's helix centre is
                 > 1.2 nm beyond the LOCAL PO4 plane for >= 50 consecutive frames (5 ns)
                 in 50-100 ns, or any protein is not in its starting monolayer.
Secondary (not used for decisions): R = 2 and 3 nm; old z-axis / whole-monolayer
("global") depth and tilt; how far the local normal leans from z (buckling).

Usage:  python3 depth_tilt.py --check     (counts only, no results)
        python3 depth_tilt.py
"""
import os, sys
import numpy as np
import pandas as pd
import MDAnalysis as mda
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BASE = os.path.expanduser("~/gromacs_projects/monolayer_benchmark")
OUT = os.path.join(BASE, "analysis", "depth")
SYSTEMS = {"sim30_cys": "Non-palmitoylated SP-C", "sim30_cyspnd": "Palmitoylated SP-C"}
COLORS = {"sim30_cys": "#2a78d6", "sim30_cyspnd": "#eb6834"}
MARKERS = {"sim30_cys": "o", "sim30_cyspnd": "^"}
REPLICAS = ["ladder_r1", "ladder_r2", "ladder_r3"]
STAGES = [f"s{i}" for i in range(1, 9)]
START_PS, END_PS = 50000.0, 100000.0

OUT_NM = 1.2          # nm beyond local PO4 plane (student's rule)
MIN_RUN = 50          # consecutive frames = 5 ns
R_MAIN = 2.5          # nm, local patch radius (student choice, Nov 20)
R_SENS = [2.0, 3.0]   # nm, sensitivity only (student choice, Nov 20)
MIN_BEADS = 10        # minimum PO4 and tail-end beads in the patch
PLOT_STAGES = ["s1", "s2", "s3", "s4"]
NONPROT = "DPPC POPG CHOL W WF NA CL ION"
NCOPY = 4


def mi(d, L):
    return d - L * np.round(d / L)


def leaf_mean(z, Lz):
    return z[0] + np.mean(mi(z - z[0], Lz))


def setup(u):
    prot = u.select_atoms(f"not resname {NONPROT}")
    n = len(prot) // NCOPY
    helix, bb_counts = [], []
    for i in range(NCOPY):
        bb = prot[i * n:(i + 1) * n].select_atoms("name BB")
        bb_counts.append(len(bb))
        helix.append(bb[8:34])                      # BB beads 9-34
    po4 = u.select_atoms("resname DPPC POPG and name PO4")
    tails = u.select_atoms("resname DPPC POPG and name C4A C4B")
    nlip = len(u.select_atoms("resname DPPC POPG CHOL").residues)
    return dict(helix=helix, bb_counts=bb_counts, po4=po4, tails=tails, nlip=nlip)


def leaflets(sel, Lz):
    zp = sel["po4"].positions[:, 2] % Lz
    lp = (zp >= Lz / 2).astype(int)                 # 0 = lower, 1 = upper
    rid = dict(zip(sel["po4"].resindices, lp))
    lt = np.array([rid[r] for r in sel["tails"].resindices])
    return lp, lt


def helix_geom(h, box):
    x = h.positions.astype(float)
    x = x[0] + mi(x - x[0], box)                    # make whole
    c = x.mean(0)
    v = np.linalg.svd(x - c)[2][0]                  # principal axis
    return c, v


def start_leaflets(u, sel):
    u.trajectory[0]
    box = u.dimensions[:3].astype(float)
    lp, _ = leaflets(sel, box[2])
    P = sel["po4"].positions
    pz = [leaf_mean(P[lp == k, 2], box[2]) for k in (0, 1)]
    out = []
    for h in sel["helix"]:
        c, _ = helix_geom(h, box)
        out.append(int(np.argmin([abs(mi(c[2] - pz[k], box[2])) for k in (0, 1)])))
    return out


def local_fit(c, v, P, T, box, R_A):
    dP = mi(P - c, box)
    dT = mi(T - c, box)
    mP = dP[:, 0] ** 2 + dP[:, 1] ** 2 < R_A ** 2
    mT = dT[:, 0] ** 2 + dT[:, 1] ** 2 < R_A ** 2
    if mP.sum() < MIN_BEADS or mT.sum() < MIN_BEADS:
        return None
    A = np.c_[dP[mP, 0], dP[mP, 1], np.ones(mP.sum())]
    a, b, c1 = np.linalg.lstsq(A, dP[mP, 2], rcond=None)[0]   # PO4 plane
    AT = np.c_[dT[mT, 0], dT[mT, 1], np.ones(mT.sum())]
    c2 = np.linalg.lstsq(AT, dT[mT, 2], rcond=None)[0][2]     # tail plane height at helix
    n = np.array([-a, -b, 1.0])
    n /= np.linalg.norm(n)
    d_helix = (0.0 - c2) * n[2]
    d_po4 = (c1 - c2) * n[2]
    s = 1.0 if d_po4 >= 0 else -1.0                           # + toward headgroups
    depth = s * d_helix / 10.0
    po4 = abs(d_po4) / 10.0
    tilt = np.degrees(np.arccos(min(1.0, abs(np.dot(v, n)))))
    lean = np.degrees(np.arccos(min(1.0, n[2])))
    return depth, po4, tilt, lean


def longest_run(mask):
    best = cur = 0
    for m in mask:
        cur = cur + 1 if m else 0
        best = max(best, cur)
    return best


def tag(R):
    return f"R{R:g}"


def analyse_stage(u, sel, start):
    u.trajectory[0]
    lp, lt = leaflets(sel, u.dimensions[2])
    frames, apl = [], []
    for ts in u.trajectory:
        if ts.time < START_PS - 1e-6 or ts.time > END_PS + 1e-6:
            continue
        box = ts.dimensions[:3].astype(float)
        Lz = box[2]
        P = sel["po4"].positions.astype(float)
        T = sel["tails"].positions.astype(float)
        pz = [leaf_mean(P[lp == k, 2], Lz) for k in (0, 1)]
        tz = [leaf_mean(T[lt == k, 2], Lz) for k in (0, 1)]
        apl.append(box[0] * box[1] / 100.0 / (sel["nlip"] / 2.0))
        for i, h in enumerate(sel["helix"]):
            k = start[i]
            c, v = helix_geom(h, box)
            dt = mi(c[2] - tz[k], Lz)
            dp = mi(pz[k] - tz[k], Lz)
            s = 1.0 if dp >= 0 else -1.0
            row = dict(protein=i + 1, time_ps=ts.time,
                       depth_global=s * dt / 10.0, po4_global=abs(dp) / 10.0,
                       tilt_global=np.degrees(np.arccos(min(1.0, abs(v[2])))),
                       now=int(np.argmin([abs(mi(c[2] - pz[j], Lz)) for j in (0, 1)])))
            for R in [R_MAIN] + R_SENS:
                res = local_fit(c, v, P[lp == k], T[lt == k], box, R * 10.0)
                if res is None:
                    res = (np.nan,) * 4
                t = tag(R)
                row[f"depth_{t}"], row[f"po4_{t}"], row[f"tilt_{t}"], row[f"lean_{t}"] = res
            frames.append(row)
    return pd.DataFrame(frames), float(np.mean(apl))


def check():
    radii = [R_MAIN] + R_SENS
    for sysn in SYSTEMS:
        for rep in REPLICAS:
            d = os.path.join(BASE, sysn, rep)
            u = mda.Universe(os.path.join(d, "s1.gro"), os.path.join(d, "s1.xtc"))
            sel = setup(u)
            lp, lt = leaflets(sel, u.dimensions[2])
            start = start_leaflets(u, sel)
            print(f"{sysn} {rep} s1: BB beads per copy {sel['bb_counts']} (expect 35); "
                  f"helix BB {[len(h) for h in sel['helix']]} (expect 26); "
                  f"PO4 per monolayer {[int((lp == k).sum()) for k in (0, 1)]}; "
                  f"tail ends {[int((lt == k).sum()) for k in (0, 1)]}; "
                  f"starting monolayer (0 lower, 1 upper) {start}")
            if rep == "ladder_r1":
                u4 = mda.Universe(os.path.join(d, "s4.gro"), os.path.join(d, "s4.xtc"))
                sel4 = setup(u4)
                u4.trajectory[0]
                lp4, lt4 = leaflets(sel4, u4.dimensions[2])
                for ts in u4.trajectory:
                    if ts.time >= START_PS - 1e-6:
                        break
                box = ts.dimensions[:3].astype(float)
                P, T = sel4["po4"].positions, sel4["tails"].positions
                for i, h in enumerate(sel4["helix"]):
                    c, _ = helix_geom(h, box)
                    k = start[i]
                    msg = []
                    for R in radii:
                        dP = mi(P[lp4 == k] - c, box)
                        dT = mi(T[lt4 == k] - c, box)
                        nP = int((dP[:, 0] ** 2 + dP[:, 1] ** 2 < (R * 10) ** 2).sum())
                        nT = int((dT[:, 0] ** 2 + dT[:, 1] ** 2 < (R * 10) ** 2).sum())
                        msg.append(f"R={R:g} nm: PO4 {nP}, tail ends {nT}")
                    print(f"   s4 @ 50 ns, protein {i + 1}: " + "; ".join(msg))
    print(f"\nMinimum beads for a fit: {MIN_BEADS}. Check done - no depth/tilt results computed.")


def plot(rep, col, ylabel, fname, po4col=None):
    d = rep[rep.stage.isin(PLOT_STAGES)]
    fig, ax = plt.subplots(figsize=(7.8, 4.6))
    for sysn, label in SYSTEMS.items():
        s = d[d.system == sysn]
        inc, exc = s[~s.excluded], s[s.excluded]
        ax.scatter(inc.APL_nm2, inc[col], marker=MARKERS[sysn], s=60, color=COLORS[sysn],
                   label=label, zorder=3)
        if len(exc):
            ax.scatter(exc.APL_nm2, exc[col], marker=MARKERS[sysn], s=60, facecolor="none",
                       edgecolor=COLORS[sysn], lw=1.5, zorder=3)
    if po4col:
        y = d[~d.excluded][po4col].mean()
        ax.axhline(y, ls="--", color="#555555", lw=1.2, label=f"Mean local PO4 depth ({y:.2f} nm)")
    for st in PLOT_STAGES:
        x = d[d.stage == st].APL_nm2.mean()
        ax.annotate(st, (x, 1.0), xycoords=("data", "axes fraction"), textcoords="offset points",
                    xytext=(0, 3), ha="center", fontsize=8, color="#333333")
    handles, _ = ax.get_legend_handles_labels()
    if d.excluded.any():
        handles.append(Line2D([], [], marker="o", ls="", markerfacecolor="none",
                              markeredgecolor="#333333", label="Excluded box (hollow)"))
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1), frameon=True)
    ax.set_xlabel("Area per lipid (nm²)")
    ax.set_ylabel(ylabel)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"{fname}.{ext}"), dpi=300)
    plt.close(fig)


def main():
    os.makedirs(OUT, exist_ok=True)
    T0 = tag(R_MAIN)
    prot_rows, rep_rows, all_frames = [], [], []
    for sysn in SYSTEMS:
        for rep in REPLICAS:
            d = os.path.join(BASE, sysn, rep)
            u1 = mda.Universe(os.path.join(d, "s1.gro"), os.path.join(d, "s1.xtc"))
            start = start_leaflets(u1, setup(u1))
            for st in STAGES:
                gro, xtc = os.path.join(d, f"{st}.gro"), os.path.join(d, f"{st}.xtc")
                if not (os.path.exists(gro) and os.path.exists(xtc)):
                    print(f"missing: {sysn} {rep} {st}"); continue
                u = mda.Universe(gro, xtc)
                sel = setup(u)
                df, apl = analyse_stage(u, sel, start)
                df.insert(0, "stage", st); df.insert(0, "replica", rep); df.insert(0, "system", sysn)
                all_frames.append(df)
                reasons, pr = [], []
                for p in range(1, NCOPY + 1):
                    g = df[df.protein == p]
                    D, Pd = g[f"depth_{T0}"].values, g[f"po4_{T0}"].values
                    x = D - Pd
                    beyond = np.where(np.isnan(x), False, x > OUT_NM)
                    run = longest_run(beyond)
                    run_g = longest_run((g.depth_global - g.po4_global).values > OUT_NM)
                    now = int(round(g.now.mean()))
                    flagged, moved = run >= MIN_RUN, now != start[p - 1]
                    if flagged:
                        reasons.append(f"p{p} >{OUT_NM} nm beyond local PO4 for {run / 10:.1f} ns")
                    if moved:
                        reasons.append(f"p{p} moved monolayer {start[p - 1]}->{now}")
                    row = dict(system=sysn, replica=rep, stage=st, protein=p,
                               mono_start=start[p - 1], mono_now=now, frames=len(g),
                               frames_fit_failed=int(np.isnan(D).sum()),
                               depth_local_nm=np.nanmean(D), depth_local_sd=np.nanstd(D),
                               po4_depth_local_nm=np.nanmean(Pd),
                               helix_minus_po4_local_nm=np.nanmean(x),
                               tilt_local_deg=np.nanmean(g[f"tilt_{T0}"]),
                               tilt_local_sd=np.nanstd(g[f"tilt_{T0}"]),
                               normal_lean_deg=np.nanmean(g[f"lean_{T0}"]),
                               normal_lean_p95_deg=np.nanpercentile(g[f"lean_{T0}"], 95)
                               if np.isfinite(g[f"lean_{T0}"]).any() else np.nan)
                    for R in R_SENS:
                        t = tag(R)
                        row[f"depth_local_{t}_nm"] = np.nanmean(g[f"depth_{t}"])
                        row[f"tilt_local_{t}_deg"] = np.nanmean(g[f"tilt_{t}"])
                        row[f"fit_failed_{t}"] = int(g[f"depth_{t}"].isna().sum())
                    row.update(depth_global_nm=g.depth_global.mean(),
                               po4_depth_global_nm=g.po4_global.mean(),
                               tilt_global_deg=g.tilt_global.mean(),
                               longest_run_beyond=run, flagged=flagged, moved=moved,
                               flagged_global=run_g >= MIN_RUN)
                    pr.append(row)
                prot_rows += pr
                pdf = pd.DataFrame(pr)
                excl = bool((pdf.flagged | pdf.moved).any())
                rep_rows.append(dict(system=sysn, replica=rep, stage=st, APL_nm2=apl,
                                     depth_local_nm=pdf.depth_local_nm.mean(),
                                     po4_depth_local_nm=pdf.po4_depth_local_nm.mean(),
                                     tilt_local_deg=pdf.tilt_local_deg.mean(),
                                     normal_lean_deg=pdf.normal_lean_deg.mean(),
                                     depth_global_nm=pdf.depth_global_nm.mean(),
                                     tilt_global_deg=pdf.tilt_global_deg.mean(),
                                     excluded=excl, reason="; ".join(reasons),
                                     excluded_if_global_rule=bool((pdf.flagged_global | pdf.moved).any())))
                print(f"{sysn:13s} {rep} {st}: APL {apl:.4f}  depth {pdf.depth_local_nm.mean():.3f}  "
                      f"tilt {pdf.tilt_local_deg.mean():5.1f}  lean {pdf.normal_lean_deg.mean():4.1f}"
                      f"{'  EXCLUDED' if excl else ''}")
    P = pd.DataFrame(prot_rows)
    R = pd.DataFrame(rep_rows)
    P.to_csv(os.path.join(OUT, "depth_tilt_per_protein.csv"), index=False)
    R.to_csv(os.path.join(OUT, "depth_tilt_per_replica.csv"), index=False)
    pd.concat(all_frames).to_csv(os.path.join(OUT, "depth_tilt_frames.csv.gz"), index=False)

    pd.set_option("display.width", 220)
    print("\n=== Excluded boxes (local rule) ===")
    ex = R[R.excluded]
    print(ex[["system", "replica", "stage", "reason"]].to_string(index=False) if len(ex) else "none")
    diff = R[R.excluded != R.excluded_if_global_rule]
    print(f"\nBoxes where the old global rule would decide differently: {len(diff)}")
    if len(diff):
        print(diff[["system", "replica", "stage", "excluded", "excluded_if_global_rule"]].to_string(index=False))
    print("\n=== Buckling: local normal lean from z (deg), mean over proteins / 95th percentile max ===")
    lean = P.groupby(["system", "stage"]).agg(lean_mean=("normal_lean_deg", "mean"),
                                              lean_p95_max=("normal_lean_p95_deg", "max")).round(1)
    print(lean.to_string())
    print(f"\nFrames where the R = {R_MAIN:g} nm fit failed (< {MIN_BEADS} beads): "
          f"{int(P.frames_fit_failed.sum())} of {int(P.frames.sum())}")
    for Rs in R_SENS:
        print(f"Frames where the R = {Rs:g} nm fit failed: {int(P[f'fit_failed_{tag(Rs)}'].sum())}")

    plot(R, "depth_local_nm", "Helix depth from local tail ends (nm)", "depth_compression", "po4_depth_local_nm")
    plot(R, "tilt_local_deg", "Helix tilt from local normal (deg)", "tilt_compression")
    print(f"\nSaved CSVs and figures in {OUT}")


if __name__ == "__main__":
    check() if "--check" in sys.argv else main()
