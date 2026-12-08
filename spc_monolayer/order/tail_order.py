#!/usr/bin/env python3
"""
Lipid tail order parameter for comparison with 2H-NMR trends (Gonzalez-Horta et al.).
  S = 0.5 * (3 cos^2(theta) - 1), theta = angle between a tail bond and the z axis
  (monolayer normal).  S = 1 fully aligned with the normal, 0 random, -0.5 lying flat.
  DPPC bonds: C1A-C2A, C2A-C3A, C3A-C4A and the same for chain B, all DPPC molecules.
  Palmitoyl bonds (protein, cysp only): C1-C2, C2-C3, C3-C4.
  Bond position 1 = nearest the headgroup, 3 = tail end (A and B chains averaged per position).
  Averaged over all bonds, molecules and frames in START_PS..END_PS -> one value per replica per stage.
Usage:
  python3 tail_order.py --check   # bond counts only, no results
  python3 tail_order.py           # full analysis -> tail_order.csv
"""
import argparse, csv, os, sys
import numpy as np
import MDAnalysis as mda

ROOT = os.path.expanduser("~/gromacs_projects/monolayer_benchmark")
OUT = os.path.join(ROOT, "analysis", "order")

# ---- settings (your decisions; change here and re-run) ----
START_PS, END_PS = 50000, 100000       # last 50 ns of each stage
STRIDE = 1                             # 1 = every saved frame (every 100 ps)
SYSTEMS = ["sim30_none", "sim30_cys", "sim30_cyspnd"]
REPLICAS = ["ladder_r1", "ladder_r2", "ladder_r3"]
STAGES = [f"s{i}" for i in range(1, 9)]
DPPC_BONDS = [[("C1A", "C2A"), ("C1B", "C2B")],    # position 1 (near headgroup)
              [("C2A", "C3A"), ("C2B", "C3B")],    # position 2
              [("C3A", "C4A"), ("C3B", "C4B")]]    # position 3 (tail end)
PALM_BONDS = [[("C1", "C2")], [("C2", "C3")], [("C3", "C4")]]
NONPROTEIN = ["DPPC", "POPG", "CHOL", "W", "WF", "NA", "CL", "ION"]
# ------------------------------------------------------------
PROT = "(not resname " + " ".join(NONPROTEIN) + ")"

def universe(sysname, rep, stg):
    d = os.path.join(ROOT, sysname, rep)
    return mda.Universe(os.path.join(d, stg + ".gro"), os.path.join(d, stg + ".xtc"))

def pairs(u, prefix, bond_sets):
    """For each bond position: (indices of first beads, indices of second beads), or None if absent."""
    out = []
    for pos in bond_sets:
        ia, ib = [], []
        for a, b in pos:
            A = u.select_atoms(f"{prefix} and name {a}")
            B = u.select_atoms(f"{prefix} and name {b}")
            if A.n_atoms == 0:
                continue
            if A.n_atoms != B.n_atoms or not np.array_equal(A.resindices, B.resindices):
                sys.exit(f"!! {prefix}: beads {a}/{b} do not pair up one-to-one")
            ia.append(A.indices); ib.append(B.indices)
        out.append((np.concatenate(ia), np.concatenate(ib)) if ia else None)
    return out

def order(pos, ia, ib, box):
    d = pos[ib] - pos[ia]
    d -= box[:3] * np.round(d / box[:3])           # minimum image (bonds split across the box edge)
    return 1.5 * d[:, 2] ** 2 / np.sum(d * d, axis=1) - 0.5

def check():
    for s in SYSTEMS:
        u = universe(s, REPLICAS[0], STAGES[0])
        dp, pp = pairs(u, "resname DPPC", DPPC_BONDS), pairs(u, PROT, PALM_BONDS)
        print(f"{s}: DPPC bonds per position {[0 if p is None else len(p[0]) for p in dp]}; "
              f"palmitoyl bonds per position {[0 if p is None else len(p[0]) for p in pp]}")
    print("Expected: DPPC = 2 x number of DPPC; palmitoyl = 8 (cyspnd: 4 proteins x 2 chains), 0 otherwise.")
    print("Check done - no order results computed.")

def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for s in SYSTEMS:
        for rep in REPLICAS:
            for stg in STAGES:
                if not os.path.exists(os.path.join(ROOT, s, rep, stg + ".xtc")):
                    print(f"  (missing {s}/{rep}/{stg}.xtc)"); continue
                u = universe(s, rep, stg)
                dp, pp = pairs(u, "resname DPPC", DPPC_BONDS), pairs(u, PROT, PALM_BONDS)
                n_lip = sum(len(u.select_atoms(f"resname {r}").residues) for r in ("DPPC", "POPG", "CHOL"))
                t0, dt = u.trajectory[0].time, u.trajectory.dt
                i0 = int(round((START_PS - t0) / dt))
                dsum, psum, apl, nf = np.zeros(3), np.zeros(3), [], 0
                for ts in u.trajectory[i0::STRIDE]:
                    if ts.time > END_PS + 1e-6:
                        break
                    pos, box = ts.positions, ts.dimensions
                    for k in range(3):
                        dsum[k] += order(pos, *dp[k], box).mean()
                        if pp[k] is not None:
                            psum[k] += order(pos, *pp[k], box).mean()
                    apl.append(box[0] * box[1] / 100 / (n_lip / 2))
                    nf += 1
                if nf == 0:
                    print(f"  !! {s}/{rep}/{stg}: no frames in window"); continue
                dS, pS = dsum / nf, psum / nf
                has_palm = pp[0] is not None
                r = {"system": s, "replica": rep, "stage": stg, "frames": nf,
                     "APL_all_nm2": round(float(np.mean(apl)), 4),
                     "S_DPPC": round(float(dS.mean()), 4),
                     "S_DPPC_pos1": round(dS[0], 4), "S_DPPC_pos2": round(dS[1], 4), "S_DPPC_pos3": round(dS[2], 4),
                     "S_palm": round(float(pS.mean()), 4) if has_palm else "",
                     "S_palm_pos1": round(pS[0], 4) if has_palm else "",
                     "S_palm_pos2": round(pS[1], 4) if has_palm else "",
                     "S_palm_pos3": round(pS[2], 4) if has_palm else ""}
                rows.append(r)
                palm = f"  S_palm {r['S_palm']:.3f}" if has_palm else ""
                print(f"  {s:13} {rep} {stg}: APL {r['APL_all_nm2']:.4f}  S_DPPC {r['S_DPPC']:.3f} "
                      f"(pos1 {dS[0]:.3f} pos2 {dS[1]:.3f} pos3 {dS[2]:.3f}){palm}")
    if not rows:
        sys.exit("Nothing analysed.")
    with open(os.path.join(OUT, "tail_order.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"\nSaved {OUT}/tail_order.csv")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    check() if ap.parse_args().check else main()
