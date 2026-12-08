#!/usr/bin/env python3
"""
SP-C - POPG headgroup contacts, sim30_cys vs sim30_cyspnd.
  Contact: a lipid molecule counts once if ANY of its headgroup beads (HEAD) is
           within CUTOFF_NM of ANY shared protein bead (all protein beads except
           the palmitoyl chain beads in PALM_BEADS).
  Per frame, per protein: number of POPG / DPPC / CHOL molecules in contact.
  Per protein: counts averaged over every STRIDE-th frame in START_PS..END_PS;
               POPG % = mean POPG contacts / mean (POPG + DPPC) contacts * 100
               (phospholipids only; cholesterol is NOT in the percentage).
  Per replica: mean over the N_PROTEINS proteins -> one value per replica per stage.
  Also saved: absolute POPG, phospholipid and cholesterol contact counts (cholesterol
  reported separately), APL (box area / (total lipids / 2)), POPG share of
  phospholipids in the box (random-mixing level), enrichment = POPG % / share,
  and the same counts from the palmitoyl beads only (cyspnd).
Usage:
  python3 popg_contacts.py --check   # print bead names / counts only, no results
  python3 popg_contacts.py           # full analysis + CSVs + graph
"""
import argparse, csv, os, sys
import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance

ROOT = os.path.expanduser("~/gromacs_projects/monolayer_benchmark")
OUT = os.path.join(ROOT, "analysis", "contacts")

# ---- settings (your decisions; change here and re-run) ----
CUTOFF_NM = 0.6
START_PS, END_PS = 50000, 100000      # analysis window: last 50 ns of each stage
STRIDE = 1                            # 1 = every saved frame
SYSTEMS = {"sim30_cys":    "Non-palmitoylated SP-C",
           "sim30_cyspnd": "Palmitoylated SP-C"}
REPLICAS = ["ladder_r1", "ladder_r2", "ladder_r3"]
STAGES = [f"s{i}" for i in range(1, 9)]       # all stages go into the CSVs
PLOT_STAGES = ["s1", "s2", "s3", "s4"]        # compression stages on the graph
N_PROTEINS = 4
LIPIDS = ["POPG", "DPPC", "CHOL"]             # index 0, 1, 2 below
HEAD = {"POPG": ["GL0", "PO4"],               # headgroup beads used for contacts
        "DPPC": ["NC3", "PO4"],
        "CHOL": ["ROH"]}                      # counted separately, not in POPG %
PALM_BEADS = ["C1", "C2", "C3", "C4"]         # palmitoyl chain beads (cysp only)
EXPECTED_SHARED = 71                          # shared beads per protein copy
NONPROTEIN = ["DPPC", "POPG", "CHOL", "W", "WF", "NA", "CL", "ION"]
COLORS = {"sim30_cys": "#2a78d6", "sim30_cyspnd": "#eb6834"}
MARKERS = {"sim30_cys": "o", "sim30_cyspnd": "^"}
# ------------------------------------------------------------

def universe(sysname, rep, stg):
    d = os.path.join(ROOT, sysname, rep)
    return mda.Universe(os.path.join(d, stg + ".gro"), os.path.join(d, stg + ".xtc"))

def setup(u):
    prot = u.select_atoms("not resname " + " ".join(NONPROTEIN))
    if prot.n_atoms == 0 or prot.n_atoms % N_PROTEINS:
        sys.exit(f"!! protein bead count {prot.n_atoms} is not divisible by {N_PROTEINS}")
    per = prot.n_atoms // N_PROTEINS
    copies = [prot[i * per:(i + 1) * per] for i in range(N_PROTEINS)]
    shared = [c[~np.isin(c.names, PALM_BEADS)] for c in copies]
    palm = [c[np.isin(c.names, PALM_BEADS)] for c in copies]
    for i, s in enumerate(shared):
        if s.n_atoms != EXPECTED_SHARED:
            sys.exit(f"!! protein {i + 1}: {s.n_atoms} shared beads, expected {EXPECTED_SHARED}. "
                     f"Bead names: {sorted(set(copies[i].names))}")
    groups = []
    for lip in LIPIDS:
        g = u.select_atoms(f"resname {lip} and name {' '.join(HEAD[lip])}")
        if g.n_atoms == 0:
            first = u.select_atoms(f"resname {lip}").residues[0].atoms.names
            sys.exit(f"!! no {lip} beads named {HEAD[lip]}. {lip} bead names are: {list(first)}")
        groups.append(g)
    head = groups[0] + groups[1] + groups[2]
    htype = np.array([LIPIDS.index(r) for r in head.resnames])
    nmol = {lip: len(u.select_atoms(f"resname {lip}").residues) for lip in LIPIDS}
    return copies, shared, palm, head, htype, head.resindices, nmol

def count(groups, head, htype, hres, box):
    out = np.zeros((len(groups), 3))           # columns: POPG, DPPC, CHOL molecules
    hpos = head.positions
    for i, g in enumerate(groups):
        if g.n_atoms == 0:
            continue
        pairs = capped_distance(g.positions, hpos, CUTOFF_NM * 10, box=box, return_distances=False)
        if len(pairs) == 0:
            continue
        hidx = np.unique(pairs[:, 1])
        _, first = np.unique(hres[hidx], return_index=True)     # one count per lipid molecule
        out[i] = np.bincount(htype[hidx][first], minlength=3)
    return out

def popg_pct(m):
    """m = [POPG, DPPC, CHOL] counts -> POPG % of phospholipid (POPG + DPPC) contacts."""
    pl = m[0] + m[1]
    return 100 * m[0] / pl if pl > 0 else np.nan

def check():
    for sysname in SYSTEMS:
        u = universe(sysname, REPLICAS[0], STAGES[0])
        copies, shared, palm, head, htype, hres, nmol = setup(u)
        print(f"\n== {sysname} ({REPLICAS[0]}/{STAGES[0]})")
        print(f"  protein beads per copy: {copies[0].n_atoms}  (shared {shared[0].n_atoms}, palmitoyl {palm[0].n_atoms})")
        print(f"  protein bead names: {sorted(set(copies[0].names))}")
        for lip in LIPIDS:
            names = list(u.select_atoms(f"resname {lip}").residues[0].atoms.names)
            print(f"  {lip}: {nmol[lip]} molecules; bead names {names}; headgroup beads used {HEAD[lip]}")
        print(f"  trajectory: {len(u.trajectory)} frames, {u.trajectory[0].time:.0f}-{u.trajectory[-1].time:.0f} ps, dt {u.trajectory.dt:.0f} ps")
    print("\nCheck done - no contact results computed.")

def main():
    os.makedirs(OUT, exist_ok=True)
    prot_rows, rep_rows = [], []
    for sysname in SYSTEMS:
        for rep in REPLICAS:
            for stg in STAGES:
                d = os.path.join(ROOT, sysname, rep)
                if not os.path.exists(os.path.join(d, stg + ".xtc")):
                    print(f"  (missing {sysname}/{rep}/{stg}.xtc)"); continue
                u = universe(sysname, rep, stg)
                copies, shared, palm, head, htype, hres, nmol = setup(u)
                n_all = sum(nmol.values())
                share = 100 * nmol["POPG"] / (nmol["POPG"] + nmol["DPPC"])
                t0, dt = u.trajectory[0].time, u.trajectory.dt
                i0 = int(round((START_PS - t0) / dt))
                s_sum, p_sum, apl, nf = np.zeros((N_PROTEINS, 3)), np.zeros((N_PROTEINS, 3)), [], 0
                for ts in u.trajectory[i0::STRIDE]:
                    if ts.time > END_PS + 1e-6:
                        break
                    s_sum += count(shared, head, htype, hres, ts.dimensions)
                    p_sum += count(palm, head, htype, hres, ts.dimensions)
                    apl.append(ts.dimensions[0] * ts.dimensions[1] / 100 / (n_all / 2))
                    nf += 1
                if nf == 0:
                    print(f"  !! {sysname}/{rep}/{stg}: no frames in window"); continue
                s_mean, p_mean = s_sum / nf, p_sum / nf
                pct = [popg_pct(m) for m in s_mean]
                palm_pct = [popg_pct(m) for m in p_mean]
                for i in range(N_PROTEINS):
                    prot_rows.append({"system": sysname, "replica": rep, "stage": stg, "protein": i + 1,
                        "frames": nf, "POPG": round(s_mean[i][0], 3), "DPPC": round(s_mean[i][1], 3),
                        "CHOL": round(s_mean[i][2], 3), "POPG_pct_of_PL": round(pct[i], 2),
                        "palm_POPG": round(p_mean[i][0], 3), "palm_DPPC": round(p_mean[i][1], 3),
                        "palm_CHOL": round(p_mean[i][2], 3)})
                rep_rows.append({"system": sysname, "replica": rep, "stage": stg, "frames": nf,
                    "APL_all_nm2": round(float(np.mean(apl)), 4),
                    "POPG_pct": round(float(np.nanmean(pct)), 2),
                    "POPG_share_of_PL_pct": round(share, 2),
                    "enrichment": round(float(np.nanmean(pct)) / share, 3),
                    "POPG_contacts": round(float(s_mean[:, 0].mean()), 3),
                    "PL_contacts": round(float((s_mean[:, 0] + s_mean[:, 1]).mean()), 3),
                    "CHOL_contacts": round(float(s_mean[:, 2].mean()), 3),
                    "palm_POPG_contacts": round(float(p_mean[:, 0].mean()), 3),
                    "palm_POPG_pct": round(float(np.nanmean(palm_pct)), 2) if palm[0].n_atoms else ""})
                r = rep_rows[-1]
                print(f"  {sysname:13} {rep} {stg}: {nf} frames  APL {r['APL_all_nm2']:.4f}  "
                      f"POPG {r['POPG_pct']:5.1f}% of PL (share {r['POPG_share_of_PL_pct']:.1f}%)  "
                      f"contacts POPG {r['POPG_contacts']:.2f} / PL {r['PL_contacts']:.2f}  CHOL {r['CHOL_contacts']:.2f}")
    if not rep_rows:
        sys.exit("Nothing analysed.")
    for name, rows in [("popg_contacts_per_protein.csv", prot_rows), ("popg_contacts_per_replica.csv", rep_rows)]:
        with open(os.path.join(OUT, name), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    plot(rep_rows)
    print(f"\nSaved in {OUT}: popg_contacts_per_protein.csv, popg_contacts_per_replica.csv, "
          f"popg_contacts_compression.png/.svg")

def plot(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 12, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(figsize=(7, 5))
    pts = [r for r in rows if r["stage"] in PLOT_STAGES]
    for sysname, label in SYSTEMS.items():
        s = [r for r in pts if r["system"] == sysname]
        ax.scatter([r["APL_all_nm2"] for r in s], [r["POPG_pct"] for r in s], s=60,
                   color=COLORS[sysname], marker=MARKERS[sysname], edgecolor="white",
                   linewidth=1.5, label=label, zorder=3)
    share = np.mean([r["POPG_share_of_PL_pct"] for r in pts])
    ax.axhline(share, color="#8a8a85", linestyle="--", linewidth=1.5, zorder=1)
    ax.text(ax.get_xlim()[1], share, "  random mixing", va="bottom", ha="right", color="#5f5e58", fontsize=10)
    for stg in PLOT_STAGES:
        s = [r for r in pts if r["stage"] == stg]
        if s:
            ax.annotate(stg, (np.mean([r["APL_all_nm2"] for r in s]), max(r["POPG_pct"] for r in s)),
                        textcoords="offset points", xytext=(0, 8), ha="center", color="#5f5e58", fontsize=10)
    ax.set_xlabel("Area per lipid (nm²)")
    ax.set_ylabel("POPG share of SP-C phospholipid contacts (%)")
    ax.grid(True, color="#e6e5e0", linewidth=0.8, zorder=0)
    ax.legend(frameon=False)
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"popg_contacts_compression.{ext}"), dpi=300)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="print bead names and counts only")
    a = ap.parse_args()
    check() if a.check else main()
