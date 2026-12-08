#!/usr/bin/env python3
"""
Anchoring-hypothesis test for helix depth (student's rules, Nov 21 2026).
dD(X, r) = D(X, r, s4) - D(X, r, s1); D = depth_local_nm (mean of 4 proteins, 50-100 ns).
Replicas whose s1 or s4 box is excluded are left out.
Every included cys replica is paired with every included cysp replica.
Buckling at s4 from far-field roughness (roughness_far_per_box.csv).
  Both boxes not buckled:  ddD = dD(cys) - dD(cysp)
      ddD < -THRESH -> supported; ddD > +THRESH -> not supported; otherwise inconclusive.
  Both boxes buckled:  A(X) = A_FACTOR x A_STAT(far-field roughness of group X's included s4 boxes)
      dD(cysp) > A(cysp) and dD(cys) < A(cys) -> supported
      dD(cysp) < A(cysp) and dD(cys) > A(cys) -> not supported
      anything else -> inconclusive
  One buckled, one not:  MIXED_RULE.
Overall: supported only if every pair is supported; not supported only if every pair is
not supported; otherwise mixed (N of M pairs supported).
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle

BASE = os.path.expanduser("~/gromacs_projects/monolayer_benchmark")
OUT = os.path.join(BASE, "analysis", "hypothesis")
DT = os.path.join(BASE, "analysis", "depth", "depth_tilt_per_replica.csv")
RF = os.path.join(BASE, "analysis", "buckling", "roughness_far_per_box.csv")
CYS, CYSP = "sim30_cys", "sim30_cyspnd"
REPLICAS = ["ladder_r1", "ladder_r2", "ladder_r3"]
K0, K1 = "s1", "s4"

THRESH = 0.25                 # nm (student: from the radius)
A_FACTOR = 1.0                # student: 1 x far-field roughness (Nov 21)
A_STAT = "mean"               # student: mean over the group included s4 boxes (Nov 21)
USE_BUCKLED_RULE = False      # student (Nov 21): no film-wide buckling; all pairs use the not-buckled rule
MIXED_RULE = "inconclusive"   # OPEN - Claude default
COL = {"supported": "#3a7d44", "not supported": "#b23a3a", "inconclusive": "#8c8c8c"}


def truthy(v):
    return str(v).strip().lower() in ("true", "1", "yes")


def get(df, s, r, k, col):
    x = df[(df.system == s) & (df.replica == r) & (df.stage == k)]
    return None if x.empty else x.iloc[0][col]


def main():
    os.makedirs(OUT, exist_ok=True)
    dt, rf = pd.read_csv(DT), pd.read_csv(RF)
    dD, dropped = {CYS: {}, CYSP: {}}, []
    for s in (CYS, CYSP):
        for r in REPLICAS:
            e = [k for k in (K0, K1) if truthy(get(dt, s, r, k, "excluded"))]
            if e:
                dropped.append(f"{s} {r} ({', '.join(e)} excluded)")
                continue
            dD[s][r] = get(dt, s, r, K1, "depth_local_nm") - get(dt, s, r, K0, "depth_local_nm")
    A = {}
    for s in (CYS, CYSP):
        v = [get(rf, s, r, K1, "roughness_nm") for r in dD[s]]
        A[s] = A_FACTOR * (np.max(v) if A_STAT == "max" else np.mean(v)) if v else np.nan

    rows = []
    for rc, dc in dD[CYS].items():
        for rp, dp in dD[CYSP].items():
            bc, bp = truthy(get(rf, CYS, rc, K1, "buckled")), truthy(get(rf, CYSP, rp, K1, "buckled"))
            if not USE_BUCKLED_RULE:
                bc, bp = False, False
            ddd = dc - dp
            if bc and bp:
                mode = "buckled"
                if dp > A[CYSP] and dc < A[CYS]:
                    v = "supported"
                elif dp < A[CYSP] and dc > A[CYS]:
                    v = "not supported"
                else:
                    v = "inconclusive"
            elif not bc and not bp:
                mode = "not buckled"
                v = "supported" if ddd < -THRESH else ("not supported" if ddd > THRESH else "inconclusive")
            else:
                mode, v = "mixed buckling", MIXED_RULE
            rows.append(dict(cys_replica=rc, cysp_replica=rp, dD_cys_nm=dc, dD_cysp_nm=dp, ddD_nm=ddd,
                             cys_buckled_s4=bc, cysp_buckled_s4=bp, mode=mode,
                             A_cys_nm=A[CYS], A_cysp_nm=A[CYSP], verdict=v))
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(OUT, "hypothesis_pairs.csv"), index=False)
    n = len(T)
    ns, nn = int((T.verdict == "supported").sum()), int((T.verdict == "not supported").sum())
    overall = ("supported" if n and ns == n else "not supported" if n and nn == n
               else f"inconclusive (all {n} pairs inconclusive)" if n and ns == 0 and nn == 0 else f"mixed ({ns} of {n} pairs supported, {nn} not supported)")

    pd.set_option("display.width", 200)
    print(f"Buckled rule used: {USE_BUCKLED_RULE}. Settings: THRESH {THRESH} nm; A = {A_FACTOR} x {A_STAT} far-field roughness at {K1}; "
          f"mixed buckling -> {MIXED_RULE}")
    print("Dropped replicas:", "; ".join(dropped) if dropped else "none")
    for s in (CYS, CYSP):
        print(f"{s}: dD = " + ", ".join(f"{r} {v:+.3f} nm" for r, v in dD[s].items()) + f";  A = {A[s]:.3f} nm")
    print("\n" + T.round(3).to_string(index=False))
    print(f"\nOVERALL: {overall}")

    cr, pr = list(dD[CYS]), list(dD[CYSP])
    fig, ax = plt.subplots(figsize=(2.2 * max(len(pr), 1) + 2.0, 1.4 * max(len(cr), 1) + 2.0))
    for i, rc in enumerate(cr):
        for j, rp in enumerate(pr):
            r = T[(T.cys_replica == rc) & (T.cysp_replica == rp)].iloc[0]
            ax.add_patch(Rectangle((j, i), 0.96, 0.92, facecolor=COL[r["verdict"]], edgecolor="white"))
            if r["mode"] == "not buckled":
                txt = f"{r['verdict']}\nΔΔD {r['ddD_nm']:+.2f} nm"
            else:
                txt = f"{r['verdict']}\nΔD cys {r['dD_cys_nm']:+.2f}\nΔD cysp {r['dD_cysp_nm']:+.2f}\n({r['mode']})"
            ax.text(j + 0.48, i + 0.46, txt, ha="center", va="center", color="white", fontsize=8.5)
    ax.set_xlim(0, max(len(pr), 1)); ax.set_ylim(max(len(cr), 1), 0)
    ax.set_xticks(np.arange(len(pr)) + 0.48); ax.set_xticklabels([f"cysp {p.split('_')[-1]}" for p in pr])
    ax.set_yticks(np.arange(len(cr)) + 0.46); ax.set_yticklabels([f"cys {c.split('_')[-1]}" for c in cr])
    ax.xaxis.tick_top(); ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(f"Overall: {overall}", fontsize=10, loc="left", pad=24)
    handles = [Patch(facecolor=c, label=k) for k, c in COL.items()]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=True, bbox_to_anchor=(0.5, 0.0))
    note = f"ΔD = D(s4) − D(s1); ΔΔD = ΔD(cys) − ΔD(cysp); threshold ±{THRESH} nm." + (f" A(cys) = {A[CYS]:.3f} nm, A(cysp) = {A[CYSP]:.3f} nm." if USE_BUCKLED_RULE else " Every pair judged with the not-buckled rule (no film-wide buckling).")
    if dropped:
        note += " Left out: " + "; ".join(d.replace('sim30_cyspnd', 'cysp').replace('sim30_cys', 'cys')
                                         .replace('ladder_', '') for d in dropped) + "."
    fig.text(0.01, 0.10, note, fontsize=7.5, color="#333333", wrap=True)
    fig.tight_layout(rect=(0, 0.16, 1, 1))
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"hypothesis_grid.{ext}"), dpi=300)
    print(f"Saved hypothesis_pairs.csv and hypothesis_grid.png/.svg in {OUT}")


if __name__ == "__main__":
    main()
