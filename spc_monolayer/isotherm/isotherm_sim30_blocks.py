#!/usr/bin/env python3
"""
Isotherm with block-averaged uncertainties, sim30 systems.
  Each replica x stage: last 50 ns (50-100 ns) split into N_BLOCKS blocks of 10 ns.
      value = mean over all frames; SE = stdev(block means) / sqrt(N_BLOCKS)
  Water reference: last 15 ns of water_ref/nvt2 (5-20 ns) split into N_BLOCKS blocks of 3 ns.
  gamma_m = #Surf*SurfTen / 2 * 0.1         (two interfaces; bar*nm -> mN/m)
  Pi      = gamma0 - gamma_m ;  SE_Pi = sqrt(SE_gamma_m^2 + SE_gamma0^2)
  APL     = box area / (total lipids / 2)   (includes protein area in protein systems)
Writes:
  isotherm_sim30_blocks.csv            one row per system x replica x stage
  isotherm_sim30_replica_summary.csv   one row per system x stage (mean and SD across replicas)
"""
import csv, math, os, statistics as stats, subprocess, sys

ROOT = os.path.expanduser("~/gromacs_projects/monolayer_benchmark")
OUT = os.path.join(ROOT, "analysis", "isotherm")

# ---- settings (your decisions; change here and re-run) ----
DISCARD_PS = 50000        # stage analysis window starts at 50 ns
STAGE_END_PS = 100000     # stages are 100 ns
WATER_DISCARD_PS = 5000   # water_ref window starts at 5 ns
WATER_END_PS = 20000      # water_ref is 20 ns
N_BLOCKS = 5
SYSTEMS = {               # total lipids in the box (both monolayers): all, phospholipids only
    "sim30_none":   {"all": 2 * (163 + 40 + 20),             "pl": 2 * (163 + 40)},
    # protein systems - remove the "#" when you are ready to look at them
    # "sim30_cys":    {"all": 137 + 35 + 17 + 138 + 36 + 18, "pl": 137 + 35 + 138 + 36},
    # "sim30_cyspnd": {"all": 133 + 34 + 17 + 135 + 33 + 18, "pl": 133 + 34 + 135 + 33},
}
REPLICAS = ["ladder_r1", "ladder_r2", "ladder_r3"]
STAGES = [f"s{i}" for i in range(1, 9)]
# ------------------------------------------------------------
SURF_TO_GAMMA = 0.1 / 2   # #Surf*SurfTen (bar*nm, both surfaces) -> mN/m per monolayer

def read_xvg(path):
    """Returns (times, {legend: values})."""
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
    if cols is None:
        return [], {}
    return cols[0], dict(zip(legends, cols[1:]))

def get_terms(edr, terms, begin_ps, tag):
    xvg = os.path.join(OUT, "tmp", tag + ".xvg")
    os.makedirs(os.path.dirname(xvg), exist_ok=True)
    p = subprocess.run(["gmx", "energy", "-f", edr, "-b", str(begin_ps), "-o", xvg],
                       input="\n".join(terms) + "\n\n", capture_output=True, text=True)
    if p.returncode != 0 or not os.path.exists(xvg):
        print(f"  !! gmx energy failed on {edr}")
        print("\n".join(p.stderr.strip().splitlines()[-8:]))
        return None
    t, data = read_xvg(xvg)
    missing = [k for k in terms if k not in data]
    if missing:
        print(f"  !! {edr}: terms not found: {missing}  (found: {list(data)})")
        return None
    return t, data

def block_stats(times, values, t0, t1, n):
    """Mean over all frames in [t0, t1], and SE from n equal-time blocks."""
    L = (t1 - t0) / n
    sums, counts, allv = [0.0] * n, [0] * n, []
    for t, v in zip(times, values):
        if t < t0 - 1e-6 or t > t1 + 1e-6:
            continue
        i = min(int((t - t0) / L), n - 1)
        sums[i] += v; counts[i] += 1; allv.append(v)
    if 0 in counts:
        return None
    means = [s / c for s, c in zip(sums, counts)]
    return sum(allv) / len(allv), stats.stdev(means) / math.sqrt(n), len(allv)

def main():
    # ---- water reference ----
    r = get_terms(os.path.join(ROOT, "water_ref", "nvt2.edr"), ["#Surf*SurfTen"], WATER_DISCARD_PS, "water_ref_blocks")
    if r is None:
        sys.exit("Could not read water_ref; stopping.")
    t, d = r
    g0 = block_stats(t, [v * SURF_TO_GAMMA for v in d["#Surf*SurfTen"]], WATER_DISCARD_PS, WATER_END_PS, N_BLOCKS)
    if g0 is None:
        sys.exit("water_ref: a block has no frames (run shorter than expected?).")
    gamma0, gamma0_se, nw = g0
    print(f"\nWATER REFERENCE  gamma0 = {gamma0:.2f} +/- {gamma0_se:.2f} mN/m  "
          f"({nw} frames, {N_BLOCKS} blocks of {(WATER_END_PS - WATER_DISCARD_PS) / N_BLOCKS / 1000:.0f} ns)")

    # ---- monolayer systems ----
    rows = []
    terms = ["Box-X", "Box-Y", "#Surf*SurfTen"]
    for sysname, nlip in SYSTEMS.items():
        for rep in REPLICAS:
            for stg in STAGES:
                edr = os.path.join(ROOT, sysname, rep, stg + ".edr")
                if not os.path.exists(edr):
                    print(f"  (missing {edr})"); continue
                r = get_terms(edr, terms, DISCARD_PS, f"{sysname}_{rep}_{stg}_blocks")
                if r is None:
                    continue
                t, d = r
                if t[-1] < STAGE_END_PS - 1:
                    print(f"  !! {edr} ends at {t[-1]:.0f} ps (expected {STAGE_END_PS}); skipped"); continue
                area = [x * y for x, y in zip(d["Box-X"], d["Box-Y"])]
                apl_all = block_stats(t, [a / (nlip["all"] / 2) for a in area], DISCARD_PS, STAGE_END_PS, N_BLOCKS)
                apl_pl = block_stats(t, [a / (nlip["pl"] / 2) for a in area], DISCARD_PS, STAGE_END_PS, N_BLOCKS)
                gam = block_stats(t, [v * SURF_TO_GAMMA for v in d["#Surf*SurfTen"]], DISCARD_PS, STAGE_END_PS, N_BLOCKS)
                if None in (apl_all, apl_pl, gam):
                    print(f"  !! {edr}: a block has no frames; skipped"); continue
                pi_se = math.sqrt(gam[1] ** 2 + gamma0_se ** 2)
                rows.append({"system": sysname, "replica": rep, "stage": stg, "frames": gam[2],
                             "APL_all_nm2": round(apl_all[0], 4), "APL_all_SE": round(apl_all[1], 4),
                             "APL_PL_nm2": round(apl_pl[0], 4), "APL_PL_SE": round(apl_pl[1], 4),
                             "gamma_m_mN_m": round(gam[0], 2), "gamma_m_SE": round(gam[1], 2),
                             "Pi_mN_m": round(gamma0 - gam[0], 2), "Pi_SE": round(pi_se, 2)})
    if not rows:
        sys.exit("No stages analysed.")

    with open(os.path.join(OUT, "isotherm_sim30_blocks.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    print(f"\nPer replica (mean +/- block SE, {N_BLOCKS} blocks of {(STAGE_END_PS - DISCARD_PS) / N_BLOCKS / 1000:.0f} ns)")
    print(f"{'system':13} {'rep':9} {'stg':3} {'APL_all (nm2)':>17} {'gamma_m (mN/m)':>16} {'Pi (mN/m)':>15}")
    for r in rows:
        print(f"{r['system']:13} {r['replica']:9} {r['stage']:3} "
              f"{r['APL_all_nm2']:8.4f} +/- {r['APL_all_SE']:.4f} "
              f"{r['gamma_m_mN_m']:7.2f} +/- {r['gamma_m_SE']:4.2f} "
              f"{r['Pi_mN_m']:7.2f} +/- {r['Pi_SE']:4.2f}")

    # ---- across replicas ----
    summ = []
    for sysname in SYSTEMS:
        for stg in STAGES:
            g = [r for r in rows if r["system"] == sysname and r["stage"] == stg]
            if not g:
                continue
            def ms(key):
                v = [r[key] for r in g]
                return sum(v) / len(v), (stats.stdev(v) if len(v) > 1 else float("nan"))
            a, pl, gm, pi = ms("APL_all_nm2"), ms("APL_PL_nm2"), ms("gamma_m_mN_m"), ms("Pi_mN_m")
            summ.append({"system": sysname, "stage": stg, "n_replicas": len(g),
                         "APL_all_mean": round(a[0], 4), "APL_all_SD_rep": round(a[1], 4),
                         "APL_PL_mean": round(pl[0], 4), "APL_PL_SD_rep": round(pl[1], 4),
                         "gamma_m_mean": round(gm[0], 2), "gamma_m_SD_rep": round(gm[1], 2),
                         "Pi_mean": round(pi[0], 2), "Pi_SD_rep": round(pi[1], 2)})
    with open(os.path.join(OUT, "isotherm_sim30_replica_summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summ[0])); w.writeheader(); w.writerows(summ)

    print(f"\nAcross replicas (mean and SD of replica means)")
    print(f"{'system':13} {'stg':3} {'n':>2} {'APL_all (nm2)':>17} {'gamma_m (mN/m)':>16} {'Pi (mN/m)':>15}")
    for s in summ:
        print(f"{s['system']:13} {s['stage']:3} {s['n_replicas']:2d} "
              f"{s['APL_all_mean']:8.4f} SD {s['APL_all_SD_rep']:.4f} "
              f"{s['gamma_m_mean']:7.2f} SD {s['gamma_m_SD_rep']:4.2f} "
              f"{s['Pi_mean']:7.2f} SD {s['Pi_SD_rep']:4.2f}")
    print(f"\nSaved: {OUT}/isotherm_sim30_blocks.csv and isotherm_sim30_replica_summary.csv")

if __name__ == "__main__":
    main()
