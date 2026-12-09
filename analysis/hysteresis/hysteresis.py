#!/usr/bin/env python3
"""
Hysteresis test: compression vs expansion at the same target tension.

Pairs (same target tension):  s1 vs s7 (30 mN/m), s2 vs s6 (20), s3 vs s5 (10).
For every box (system x replica x stage), every saved frame in 50-100 ns:
  - APL = box area / (lipids per monolayer)        [nm^2]
  - S_DPPC = mean of 1/2(3cos^2 - 1) over all DPPC tail bonds vs z
  - 5 blocks of 10 ns -> block SE and drift (block 5 - block 1)
Differences: d = expansion - compression (dAPL < 0 means denser on the way back).
sim30_none is the control. Exclusion rule (from depth_tilt_per_replica.csv)
is applied to the protein systems if that file exists.

Usage:  python3 hysteresis.py --check     (counts only, no results)
        python3 hysteresis.py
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
OUT = os.path.join(BASE, "analysis", "hysteresis")

SYSTEMS = {"sim30_none": "No protein (control)",
           "sim30_cys": "Non-palmitoylated SP-C",
           "sim30_cyspnd": "Palmitoylated SP-C"}
COLORS = {"sim30_none": "#6b6b6b", "sim30_cys": "#2a78d6", "sim30_cyspnd": "#eb6834"}
REPLICAS = ["ladder_r1", "ladder_r2", "ladder_r3"]
STAGES = [f"s{i}" for i in range(1, 9)]
TARGET = {"s1": 30, "s2": 20, "s3": 10, "s4": 0, "s5": 10, "s6": 20, "s7": 30, "s8": 40}
PAIRS = [("s1", "s7", 30), ("s2", "s6", 20), ("s3", "s5", 10)]

START_PS, END_PS = 50000.0, 100000.0
NBLOCK = 5            # 5 blocks of 10 ns (same as the isotherm)
DRIFT_FLAG = 2.0      # flag if |block5 - block1| > DRIFT_FLAG x its expected noise (sqrt(2*NBLOCK) x block SE)
BONDS = [("C1A", "C2A"), ("C2A", "C3A"), ("C3A", "C4A"),
         ("C1B", "C2B"), ("C2B", "C3B"), ("C3B", "C4B")]


def setup(u):
    dppc = u.select_atoms("resname DPPC")
    pairs = []
    for a, b in BONDS:
        A = dppc.select_atoms(f"name {a}")
        B = dppc.select_atoms(f"name {b}")
        assert len(A) == len(B), f"bond {a}-{b}: {len(A)} vs {len(B)}"
        pairs.append((A, B))
    nlip = len(u.select_atoms("resname DPPC POPG CHOL").residues)
    return pairs, nlip / 2.0


def read_frames(u, pairs, nmono):
    t, apl, S = [], [], []
    for ts in u.trajectory:
        if ts.time < START_PS - 1e-6 or ts.time > END_PS + 1e-6:
            continue
        box = ts.dimensions[:3]
        d = np.concatenate([B.positions - A.positions for A, B in pairs])
        d -= box * np.round(d / box)                      # minimum image
        cos2 = d[:, 2] ** 2 / np.sum(d ** 2, axis=1)
        t.append(ts.time)
        apl.append(box[0] * box[1] / 100.0 / nmono)       # A^2 -> nm^2
        S.append(np.mean(0.5 * (3 * cos2 - 1)))
    return np.array(t), np.array(apl), np.array(S)


def block_stats(t, x):
    k = np.minimum(((t - START_PS) // 10000).astype(int), NBLOCK - 1)
    bm = np.array([x[k == i].mean() for i in range(NBLOCK)])
    se = bm.std(ddof=1) / np.sqrt(NBLOCK)
    return bm, se


def load_exclusions():
    f = os.path.join(BASE, "analysis", "depth", "depth_tilt_per_replica.csv")
    if not os.path.exists(f):
        return None
    d = pd.read_csv(f)
    cols = {c.lower(): c for c in d.columns}
    if not all(n in cols for n in ["system", "replica", "stage", "excluded"]):
        print(f"WARNING: {f} columns not recognised: {list(d.columns)}")
        return None
    label_to_key = {v: k for k, v in SYSTEMS.items()}
    ex = {}
    for _, r in d.iterrows():
        s = r[cols["system"]]
        s = label_to_key.get(s, s)
        v = str(r[cols["excluded"]]).strip().lower() in ("true", "1", "yes")
        ex[(s, r[cols["replica"]], r[cols["stage"]])] = "yes" if v else "no"
    return ex


def excl_status(ex, sysn, rep, st):
    if sysn == "sim30_none":
        return "no"
    if ex is None:
        return "unchecked"
    return ex.get((sysn, rep, st), "unchecked")


def check():
    ex = load_exclusions()
    for sysn in SYSTEMS:
        gro = os.path.join(BASE, sysn, "ladder_r1", "s1.gro")
        xtc = os.path.join(BASE, sysn, "ladder_r1", "s1.xtc")
        u = mda.Universe(gro, xtc)
        pairs, nmono = setup(u)
        n_in = sum(1 for ts in u.trajectory if START_PS - 1e-6 <= ts.time <= END_PS + 1e-6)
        print(f"{sysn} r1 s1: DPPC bonds per position {[len(A) for A, B in pairs]}; "
              f"lipids per monolayer {nmono}; frames in 50-100 ns {n_in}")
    print("Exclusion file:", "found" if ex is not None else
          "NOT FOUND - run depth_tilt.py first, or protein boxes will be 'unchecked'")
    f = os.path.join(BASE, "analysis", "order", "tail_order.csv")
    if os.path.exists(f):
        print("tail_order.csv columns:", list(pd.read_csv(f, nrows=1).columns))
    print("\nCheck done - no hysteresis results computed.")


def cross_check(ps):
    f = os.path.join(BASE, "analysis", "order", "tail_order.csv")
    if not os.path.exists(f):
        print("Cross-check skipped: tail_order.csv not found"); return
    t = pd.read_csv(f)
    cols = {c.lower(): c for c in t.columns}
    need = ["system", "replica", "stage", "apl_all_nm2", "s_dppc"]
    if not all(n in cols for n in need):
        print("Cross-check skipped: tail_order.csv columns", list(t.columns)); return
    t = t[[cols[n] for n in need]]
    t.columns = ["system", "replica", "stage", "APL_old", "S_old"]
    m = ps.merge(t, on=["system", "replica", "stage"])
    print(f"\nCross-check vs tail_order.csv ({len(m)} matching rows): "
          f"max |APL diff| = {np.max(np.abs(m.APL_nm2 - m.APL_old)):.5f} nm^2, "
          f"max |S diff| = {np.max(np.abs(m.S_DPPC - m.S_old)):.5f}  (expect ~0)")


def plot(ps, measure, xlabel, fname):
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.3), sharey=True)
    for ax, (sysn, label) in zip(axes, SYSTEMS.items()):
        d = ps[(ps.system == sysn) & (ps.excluded != "yes")]
        m = d.groupby("stage")[measure].agg(["mean", "std", "count"])
        c = COLORS[sysn]
        for stg, ls, mk in [(["s1", "s2", "s3", "s4"], "-", "o"),
                            (["s4", "s5", "s6", "s7", "s8"], "--", "^")]:
            stg = [s for s in stg if s in m.index]
            ax.errorbar(m.loc[stg, "mean"], [TARGET[s] for s in stg],
                        xerr=m.loc[stg, "std"], color=c, ls=ls, marker=mk,
                        ms=8, lw=2, capsize=3)
        ax.plot(d[measure], [TARGET[s] for s in d.stage], ".", color=c, alpha=0.35, ms=5)
        for s in m.index:
            ax.annotate(f"{s} (n={int(m.loc[s, 'count'])})", (m.loc[s, "mean"], TARGET[s]),
                        textcoords="offset points", xytext=((7, 4) if s in ("s1", "s2", "s3", "s4") else (7, -11)), fontsize=7, color="#333333")
        ax.set_title(label, fontsize=11)
        ax.set_xlabel(xlabel)
        ax.grid(alpha=0.25)
    axes[0].set_ylabel("Target surface tension (mN/m)\n(lower = more compressed)")
    handles = [Line2D([], [], color="#333333", ls="-", marker="o", label="Compression (s1 → s4)"),
               Line2D([], [], color="#333333", ls="--", marker="^", label="Expansion (s4 → s8)"),
               Line2D([], [], color="#333333", ls="", marker=".", alpha=0.5, label="Single replica")]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=True, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"{fname}.{ext}"), dpi=300)
    plt.close(fig)


def main():
    os.makedirs(OUT, exist_ok=True)
    ex = load_exclusions()
    if ex is None:
        print("WARNING: exclusion file not found - protein boxes marked 'unchecked' "
              "and included in the summary.\n")
    rows, brows = [], []
    for sysn in SYSTEMS:
        for rep in REPLICAS:
            for st in STAGES:
                gro = os.path.join(BASE, sysn, rep, f"{st}.gro")
                xtc = os.path.join(BASE, sysn, rep, f"{st}.xtc")
                if not (os.path.exists(gro) and os.path.exists(xtc)):
                    print(f"missing: {sysn} {rep} {st}"); continue
                u = mda.Universe(gro, xtc)
                pairs, nmono = setup(u)
                t, apl, S = read_frames(u, pairs, nmono)
                bA, seA = block_stats(t, apl)
                bS, seS = block_stats(t, S)
                for i in range(NBLOCK):
                    brows.append(dict(system=sysn, replica=rep, stage=st, block=i + 1,
                                      APL_nm2=bA[i], S_DPPC=bS[i]))
                driftA, driftS = bA[-1] - bA[0], bS[-1] - bS[0]
                rows.append(dict(system=sysn, replica=rep, stage=st, target_mN_m=TARGET[st],
                                 frames=len(t), APL_nm2=apl.mean(), APL_SE=seA,
                                 APL_drift=driftA, APL_drift_over_SE=driftA / seA if seA > 0 else np.nan,
                                 S_DPPC=S.mean(), S_SE=seS,
                                 S_drift=driftS, S_drift_over_SE=driftS / seS if seS > 0 else np.nan,
                                 excluded=excl_status(ex, sysn, rep, st)))
                print(f"{sysn:13s} {rep} {st}: frames {len(t)}  APL {apl.mean():.4f}  S {S.mean():.3f}")
    ps = pd.DataFrame(rows)
    ps["drift_flag"] = ((ps.APL_drift_over_SE.abs() > DRIFT_FLAG * np.sqrt(2 * NBLOCK)) |
                        (ps.S_drift_over_SE.abs() > DRIFT_FLAG * np.sqrt(2 * NBLOCK)))
    pd.DataFrame(brows).to_csv(os.path.join(OUT, "hysteresis_blocks.csv"), index=False)
    ps.to_csv(os.path.join(OUT, "hysteresis_per_stage.csv"), index=False)

    # paired differences: expansion - compression
    idx = ps.set_index(["system", "replica", "stage"])
    prs = []
    for sysn in SYSTEMS:
        for rep in REPLICAS:
            for c, e, ten in PAIRS:
                if (sysn, rep, c) not in idx.index or (sysn, rep, e) not in idx.index:
                    continue
                C, E = idx.loc[(sysn, rep, c)], idx.loc[(sysn, rep, e)]
                exc = "yes" if "yes" in (C.excluded, E.excluded) else (
                      "unchecked" if "unchecked" in (C.excluded, E.excluded) else "no")
                prs.append(dict(system=sysn, replica=rep, target_mN_m=ten,
                                compression_stage=c, expansion_stage=e,
                                dAPL_nm2=E.APL_nm2 - C.APL_nm2,
                                dAPL_SE=np.hypot(E.APL_SE, C.APL_SE),
                                dS=E.S_DPPC - C.S_DPPC,
                                dS_SE=np.hypot(E.S_SE, C.S_SE),
                                excluded=exc))
    pr = pd.DataFrame(prs)
    pr.to_csv(os.path.join(OUT, "hysteresis_pairs.csv"), index=False)

    use = pr[pr.excluded != "yes"]
    summ = use.groupby(["system", "target_mN_m"]).agg(
        n=("dAPL_nm2", "size"),
        dAPL_mean=("dAPL_nm2", "mean"), dAPL_SD=("dAPL_nm2", "std"),
        dAPL_blockSE_mean=("dAPL_SE", "mean"),
        dS_mean=("dS", "mean"), dS_SD=("dS", "std"),
        dS_blockSE_mean=("dS_SE", "mean")).reset_index()
    summ.to_csv(os.path.join(OUT, "hysteresis_summary.csv"), index=False)

    pd.set_option("display.width", 200)
    print("\n=== Paired differences (expansion - compression) per replica ===")
    print(pr.round(4).to_string(index=False))
    print("\n=== Summary over replicas (excluded pairs left out) ===")
    print(summ.round(4).to_string(index=False))
    fl = ps[ps.drift_flag]
    print(f"\n=== Drift flags (|block5 - block1| > {DRIFT_FLAG} x expected noise = {DRIFT_FLAG * np.sqrt(2 * NBLOCK):.2f} x block SE): {len(fl)} of {len(ps)} stages ===")
    if len(fl):
        print(fl[["system", "replica", "stage", "APL_drift_over_SE", "S_drift_over_SE"]].round(2).to_string(index=False))
    excl = ps[ps.excluded == "yes"][["system", "replica", "stage"]]
    print(f"\nExcluded boxes (exclusion rule): {len(excl)}")
    if len(excl):
        print(excl.to_string(index=False))
    cross_check(ps)

    plot(ps, "APL_nm2", "Area per lipid (nm²)", "hysteresis_apl")
    plot(ps, "S_DPPC", "DPPC tail order S", "hysteresis_order")
    print(f"\nSaved CSVs and figures in {OUT}")


def replot():
    ps = pd.read_csv(os.path.join(OUT, "hysteresis_per_stage.csv"))
    plot(ps, "APL_nm2", "Area per lipid (nm²)", "hysteresis_apl")
    plot(ps, "S_DPPC", "DPPC tail order S", "hysteresis_order")
    print("Replotted hysteresis_apl and hysteresis_order from hysteresis_per_stage.csv")


if __name__ == "__main__":
    if "--check" in sys.argv:
        check()
    elif "--replot" in sys.argv:
        replot()
    else:
        main()
