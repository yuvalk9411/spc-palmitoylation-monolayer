#!/usr/bin/env python3
"""
Surface pressure vs. area per lipid for the protein-free ("none") systems, sim30 only.
sim12 excluded (Nov 8 2026): box too small, monolayers fused; runs failed.
    gamma_m = #Surf*SurfTen / 2 / 10     (2 monolayers; bar*nm -> mN/m)
    Pi      = gamma0 - gamma_m           (gamma0 = clean water slab, water_ref)
Only uses the part of each stage after DISCARD_PS (equilibration removed).
Writes analysis/isotherm/isotherm_none_sim30.csv
"""
import csv, os, subprocess, sys

ROOT = os.path.expanduser("~/gromacs_projects/monolayer_benchmark")
OUT = os.path.join(ROOT, "analysis", "isotherm")

# ---- settings (your decisions; change here and re-run) ----
DISCARD_PS = 50000          # discard first 50 ns of every ladder stage
WATER_DISCARD_PS = 5000     # discard first 5 ns of the 20 ns water_ref run
SYSTEMS = ["sim30_none"]    # sim12 excluded: monolayers fused (failed runs)
REPLICAS = ["ladder_r1", "ladder_r2", "ladder_r3"]
STAGES = [f"s{i}" for i in range(1, 9)]
LIPIDS_PER_LEAFLET_ALL = 163 + 40 + 20   # DPPC + POPG + CHOL (from system.top)
LIPIDS_PER_LEAFLET_PL = 163 + 40         # phospholipids only
WATER_BEADS = 7806                       # water_ref/system.top
CSV_NAME = "isotherm_none_sim30.csv"
# ------------------------------------------------------------
BAR_NM_TO_MN_M = 0.1

def read_xvg(path):
    legends, cols = [], None
    with open(path) as f:
        for line in f:
            if line.startswith("@"):
                p = line.split()
                if len(p) > 2 and p[1].startswith("s") and p[2] == "legend":
                    legends.append(line.split('"')[1])
                continue
            if line.startswith("#") or not line.strip():
                continue
            vals = [float(x) for x in line.split()]
            if cols is None:
                cols = [[] for _ in vals]
            for c, v in zip(cols, vals):
                c.append(v)
    return {} if cols is None else dict(zip(legends, cols[1:]))

def energy_means(edr, terms, begin_ps, tag):
    xvg = os.path.join(OUT, "tmp", tag + ".xvg")
    os.makedirs(os.path.dirname(xvg), exist_ok=True)
    p = subprocess.run(["gmx", "energy", "-f", edr, "-b", str(begin_ps), "-o", xvg],
                       input="\n".join(terms) + "\n\n", capture_output=True, text=True)
    if p.returncode != 0 or not os.path.exists(xvg):
        print(f"  !! gmx energy failed on {edr}")
        print("\n".join(p.stderr.strip().splitlines()[-8:]))
        return None
    data = read_xvg(xvg)
    missing = [t for t in terms if t not in data]
    if missing:
        print(f"  !! {edr}: terms not found: {missing}  (found: {list(data)})")
        return None
    return {t: sum(data[t]) / len(data[t]) for t in terms}, len(data[terms[0]])

def main():
    os.makedirs(OUT, exist_ok=True)
    res = energy_means(os.path.join(ROOT, "water_ref", "nvt2.edr"),
                       ["#Surf*SurfTen"], WATER_DISCARD_PS, "water_ref")
    if res is None:
        sys.exit("Could not get gamma0 from water_ref; stopping.")
    gamma0 = res[0]["#Surf*SurfTen"] / 2 * BAR_NM_TO_MN_M
    print(f"\nWATER REFERENCE  gamma0 = {gamma0:.2f} mN/m   ({res[1]} frames)")
    gro = os.path.join(ROOT, "water_ref", "nvt2.gro")
    try:
        bx, by, bz = [float(x) for x in open(gro).read().splitlines()[-1].split()[:3]]
        thick = WATER_BEADS / 8.4 / (bx * by)   # rough: Martini W ~8.4 beads/nm^3
        verdict = "looks like a slab with vacuum" if bz > 1.5 * thick else "NO obvious vacuum - check!"
        print(f"  water_ref box {bx:.2f} x {by:.2f} x {bz:.2f} nm; water layer ~{thick:.1f} nm -> {verdict}")
    except Exception as e:
        print(f"  (could not read box from {gro}: {e})")

    rows, terms = [], ["Box-X", "Box-Y", "Box-Z", "#Surf*SurfTen"]
    for sysname in SYSTEMS:
        for rep in REPLICAS:
            for st in STAGES:
                edr = os.path.join(ROOT, sysname, rep, st + ".edr")
                if not os.path.exists(edr):
                    print(f"  (missing {edr})"); continue
                res = energy_means(edr, terms, DISCARD_PS, f"{sysname}_{rep}_{st}")
                if res is None:
                    continue
                m, n = res
                area = m["Box-X"] * m["Box-Y"]
                gamma_m = m["#Surf*SurfTen"] / 2 * BAR_NM_TO_MN_M
                rows.append({"system": sysname, "replica": rep, "stage": st, "frames": n,
                    "box_x_nm": round(m["Box-X"], 4), "box_y_nm": round(m["Box-Y"], 4),
                    "box_z_nm": round(m["Box-Z"], 4),
                    "APL_all_nm2": round(area / LIPIDS_PER_LEAFLET_ALL, 4),
                    "APL_phospholipid_nm2": round(area / LIPIDS_PER_LEAFLET_PL, 4),
                    "gamma_m_mN_m": round(gamma_m, 2), "Pi_mN_m": round(gamma0 - gamma_m, 2)})
    if not rows:
        sys.exit("No stages analysed.")
    csv_path = os.path.join(OUT, CSV_NAME)
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"\n{'system':11} {'rep':9} {'stg':3} {'APL_all':>8} {'APL_PL':>8} {'box_z':>6} {'gamma_m':>8} {'Pi':>7}")
    for r in rows:
        flag = "  <-- negative tension (over-compressed?)" if r["gamma_m_mN_m"] < 0 else ""
        print(f"{r['system']:11} {r['replica']:9} {r['stage']:3} {r['APL_all_nm2']:8.3f} "
              f"{r['APL_phospholipid_nm2']:8.3f} {r['box_z_nm']:6.1f} {r['gamma_m_mN_m']:8.2f} {r['Pi_mN_m']:7.2f}{flag}")
    print(f"\ngamma0 = {gamma0:.2f} mN/m.  Saved: {csv_path}")

if __name__ == "__main__":
    main()
