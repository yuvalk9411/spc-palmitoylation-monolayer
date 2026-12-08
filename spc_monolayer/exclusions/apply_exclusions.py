#!/usr/bin/env python3
"""
Apply the student's exclusion rule (from depth_tilt_per_replica.csv) to the POPG-contact
and tail-order results. No re-analysis: reads the saved CSVs, marks excluded boxes, writes
*_excl.csv copies, a summary over INCLUDED replicas (mean, SD, n) and two figures with
excluded boxes drawn hollow.

Usage:  python3 apply_exclusions.py --check     (which columns are used; which rows are excluded)
        python3 apply_exclusions.py
"""
import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BASE = os.path.expanduser("~/gromacs_projects/monolayer_benchmark")
A = os.path.join(BASE, "analysis")
EXCL = os.path.join(A, "depth", "depth_tilt_per_replica.csv")
CON = os.path.join(A, "contacts", "popg_contacts_per_replica.csv")
ORD = os.path.join(A, "order", "tail_order.csv")
OUT = os.path.join(A, "exclusions")
LABEL = {"sim30_none": "No protein (control)", "sim30_cys": "Non-palmitoylated SP-C",
         "sim30_cyspnd": "Palmitoylated SP-C"}
COLOR = {"sim30_none": "#6b6b6b", "sim30_cys": "#2a78d6", "sim30_cyspnd": "#eb6834"}
MARK = {"sim30_none": "s", "sim30_cys": "o", "sim30_cyspnd": "^"}
PLOT_STAGES = ["s1", "s2", "s3", "s4"]
X_OFFSET = {"ladder_r1": -0.0015, "ladder_r2": 0.0, "ladder_r3": 0.0015}   # display only; state in caption


def truthy(v):
    return str(v).strip().lower() in ("true", "1", "yes")


def pick(cols, must, any_of=(), avoid=()):
    for c in cols:
        l = c.lower()
        if all(m in l for m in must) and (not any_of or any(a in l for a in any_of)) \
                and not any(a in l for a in avoid):
            return c
    return None


def load():
    to_key = {v: k for k, v in LABEL.items()}
    ex = pd.read_csv(EXCL)
    ex["system"] = ex["system"].map(lambda s: to_key.get(s, s))
    exm = {(r.system, r.replica, r.stage): (truthy(r.excluded), str(r.reason) if truthy(r.excluded) else "")
           for r in ex.itertuples()}
    con, ordr = pd.read_csv(CON), pd.read_csv(ORD)
    for d in (con, ordr):
        d["system"] = d["system"].map(lambda s: to_key.get(s, s))
        d["excluded"] = [exm.get((r.system, r.replica, r.stage), (False, ""))[0] for r in d.itertuples()]
        d["exclusion_reason"] = [exm.get((r.system, r.replica, r.stage), (False, ""))[1] for r in d.itertuples()]
    cols = dict(
        popg=pick(con.columns, ["popg"], ("pct", "percent", "%"), ("share", "palm", "random", "enrich")),
        share=pick(con.columns, [], ("share", "random")),
        apl_con=pick(con.columns, ["apl"]),
    )
    return con, ordr, cols


def summary(df, sys_col_vals, value_cols):
    use = df[~df.excluded]
    rows = []
    for (s, st), g in use.groupby(["system", "stage"]):
        row = dict(system=s, stage=st, n_included=len(g))
        for c in value_cols:
            v = g[c].dropna()
            row[f"{c}_mean"] = v.mean() if len(v) else np.nan
            row[f"{c}_SD"] = v.std(ddof=1) if len(v) > 1 else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def figure(df, xcol, ycol, ylabel, systems, fname, ref=None, reflabel=None):
    d = df[df.stage.isin(PLOT_STAGES)]
    fig, ax = plt.subplots(figsize=(7.8, 4.6))
    for s in systems:
        for _, r in d[d.system == s].iterrows():
            x = r[xcol] + X_OFFSET.get(r.replica, 0.0)
            if r.excluded:
                ax.scatter(x, r[ycol], marker=MARK[s], s=60, facecolor="none", edgecolor=COLOR[s], lw=1.5, zorder=3)
            else:
                ax.scatter(x, r[ycol], marker=MARK[s], s=60, color=COLOR[s], zorder=3)
    handles = [Line2D([], [], marker=MARK[s], ls="", color=COLOR[s], markersize=8, label=LABEL[s]) for s in systems]
    if ref is not None:
        ax.axhline(ref, ls="--", color="#555555", lw=1.2)
        handles.append(Line2D([], [], ls="--", color="#555555", label=reflabel))
    if d.excluded.any():
        handles.append(Line2D([], [], marker="o", ls="", markerfacecolor="none", markeredgecolor="#333333",
                              markersize=8, label="Excluded box (hollow)"))
    for st in PLOT_STAGES:
        ax.annotate(st, (d[d.stage == st][xcol].mean(), 1.0), xycoords=("data", "axes fraction"),
                    textcoords="offset points", xytext=(0, 3), ha="center", fontsize=8, color="#333333")
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1), frameon=True)
    ax.set_xlabel("Area per lipid (nm²)  [replicas offset ±0.0015 for visibility]")
    ax.set_ylabel(ylabel)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"{fname}.{ext}"), dpi=300)
    plt.close(fig)


def main(check):
    os.makedirs(OUT, exist_ok=True)
    con, ordr, cols = load()
    print("Contacts CSV columns used:", cols)
    print("Tail-order columns used: APL_all_nm2, S_DPPC, S_palm")
    if None in cols.values():
        print("\nA column was not found. Contacts CSV columns are:\n", list(con.columns))
        return
    for name, d in (("contacts", con), ("tail order", ordr)):
        e = d[d.excluded][["system", "replica", "stage"]]
        print(f"\n{name}: {len(d)} rows, systems {sorted(d.system.unique())}; excluded rows: {len(e)}")
        print(e.to_string(index=False) if len(e) else "  none")
    if check:
        print("\nCheck done - nothing written. Expected excluded rows: contacts 9 (cys r2 s4-s8, cysp r3 s3-s6); "
              "tail order 9 (same boxes; the control has none).")
        return

    con.to_csv(os.path.join(OUT, "popg_contacts_per_replica_excl.csv"), index=False)
    ordr.to_csv(os.path.join(OUT, "tail_order_excl.csv"), index=False)
    sc = summary(con, None, [cols["popg"]])
    so = summary(ordr, None, ["S_DPPC", "S_palm"])
    sc.to_csv(os.path.join(OUT, "popg_contacts_summary_excl.csv"), index=False)
    so.to_csv(os.path.join(OUT, "tail_order_summary_excl.csv"), index=False)
    pd.set_option("display.width", 200)
    print("\n=== POPG % (included replicas only) ===\n" + sc.round(3).to_string(index=False))
    print("\n=== Tail order (included replicas only) ===\n" + so.round(4).to_string(index=False))

    share = con[~con.excluded][cols["share"]].mean()
    figure(con, cols["apl_con"], cols["popg"], "POPG share of phospholipid contacts (%)",
           ["sim30_cys", "sim30_cyspnd"], "popg_contacts_compression_excl",
           ref=share, reflabel=f"Random mixing ({share:.1f}%)")
    figure(ordr, "APL_all_nm2", "S_DPPC", "DPPC tail order S",
           ["sim30_none", "sim30_cys", "sim30_cyspnd"], "tail_order_compression_excl")
    print(f"\nSaved CSVs and figures in {OUT}")


if __name__ == "__main__":
    main("--check" in sys.argv)
