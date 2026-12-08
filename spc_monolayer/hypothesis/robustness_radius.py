#!/usr/bin/env python3
"""
Robustness of the hypothesis verdict to the local patch radius (pre-planned sensitivity, Nov 20).
Same rule as hypothesis_test.py: dD = D(s4) - D(s1); ddD = dD(cys) - dD(cysp) for every cys x cysp
pair; < -0.25 nm supported, > +0.25 nm not supported, otherwise inconclusive.
D at each radius = mean over the 4 proteins (from depth_tilt_per_protein.csv).
Same excluded boxes as the main test (exclusion rule is defined at 2.5 nm).
Check: the 2.5 nm values must match hypothesis_pairs.csv.
"""
import os
import numpy as np
import pandas as pd

BASE = os.path.expanduser("~/gromacs_projects/monolayer_benchmark")
PP = os.path.join(BASE, "analysis", "depth", "depth_tilt_per_protein.csv")
PR = os.path.join(BASE, "analysis", "depth", "depth_tilt_per_replica.csv")
OUT = os.path.join(BASE, "analysis", "hypothesis")
CYS, CYSP = "sim30_cys", "sim30_cyspnd"
REPLICAS = ["ladder_r1", "ladder_r2", "ladder_r3"]
K0, K1 = "s1", "s4"
THRESH = 0.25
COLS = {"2.0 nm": "depth_local_R2_nm", "2.5 nm (main)": "depth_local_nm", "3.0 nm": "depth_local_R3_nm"}


def truthy(v):
    return str(v).strip().lower() in ("true", "1", "yes")


def verdict(x):
    return "supported" if x < -THRESH else ("not supported" if x > THRESH else "inconclusive")


def overall(v):
    n, ns, nn = len(v), sum(x == "supported" for x in v), sum(x == "not supported" for x in v)
    if n and ns == n:
        return "supported"
    if n and nn == n:
        return "not supported"
    if n and ns == 0 and nn == 0:
        return f"inconclusive (all {n} pairs)"
    return f"mixed ({ns} of {n} supported, {nn} not supported)"


def main():
    p, r = pd.read_csv(PP), pd.read_csv(PR)
    missing = [c for c in COLS.values() if c not in p.columns]
    if missing:
        print("Columns not found:", missing, "\nAvailable:", list(p.columns))
        return
    D = p.groupby(["system", "replica", "stage"])[list(COLS.values())].mean().reset_index()
    ex = {(x.system, x.replica, x.stage): truthy(x.excluded) for x in r.itertuples()}
    fails = {c: int(p[c.replace("depth_local_", "fit_failed_").replace("_nm", "")].sum())
             for c in COLS.values() if c != "depth_local_nm"
             and c.replace("depth_local_", "fit_failed_").replace("_nm", "") in p.columns}

    rows = []
    for lab, col in COLS.items():
        dD = {CYS: {}, CYSP: {}}
        for s in (CYS, CYSP):
            for rep in REPLICAS:
                if ex.get((s, rep, K0)) or ex.get((s, rep, K1)):
                    continue
                g = D[(D.system == s) & (D.replica == rep)].set_index("stage")[col]
                dD[s][rep] = g[K1] - g[K0]
        for rc, dc in dD[CYS].items():
            for rp, dp in dD[CYSP].items():
                rows.append(dict(radius=lab, cys_replica=rc, cysp_replica=rp, dD_cys_nm=dc,
                                 dD_cysp_nm=dp, ddD_nm=dc - dp, verdict=verdict(dc - dp)))
    T = pd.DataFrame(rows)
    T.to_csv(os.path.join(OUT, "robustness_radius.csv"), index=False)

    pd.set_option("display.width", 200)
    key = ["cys_replica", "cysp_replica"]
    print("ΔΔD (nm) by patch radius:")
    print(T.pivot_table(index=key, columns="radius", values="ddD_nm").round(3).to_string())
    print("\nVerdict by patch radius:")
    print(T.pivot(index=key, columns="radius", values="verdict").to_string())
    print("\nOverall:")
    for lab in COLS:
        print(f"  {lab:14s} {overall(list(T[T.radius == lab].verdict))}")
    if fails:
        print("\nFrames skipped (too few beads), all stages:", fails)

    hp = os.path.join(OUT, "hypothesis_pairs.csv")
    if os.path.exists(hp):
        h = pd.read_csv(hp)[key + ["ddD_nm"]].rename(columns={"ddD_nm": "main"})
        m = T[T.radius == "2.5 nm (main)"].merge(h, on=key)
        print(f"\nCheck vs hypothesis_pairs.csv: {len(m)} pairs, max |ΔΔD diff| = "
              f"{np.abs(m.ddD_nm - m.main).max():.6f} nm (expect ~0)")
    print(f"\nSaved {os.path.join(OUT, 'robustness_radius.csv')}")


if __name__ == "__main__":
    main()
