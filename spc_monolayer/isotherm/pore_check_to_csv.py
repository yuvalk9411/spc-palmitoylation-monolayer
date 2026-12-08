#!/usr/bin/env python3
"""Turn the pore-check results into one CSV (analysis/isotherm/pore_check.csv).
  1 nm grid: read from holes_<rep>/holes_summary.txt (already computed by hole_check.sh)
  0.5 nm grid: re-run holes_ladder_r1/holes_05.py on the already-extracted frames (r1 only)
Frame k = snapshot at 50 + 10*k ns (6 snapshots per stage, 50-100 ns)."""
import csv, os, subprocess, sys
D = os.path.expanduser("~/gromacs_projects/monolayer_benchmark/analysis/isotherm")
REPLICAS = ["ladder_r1", "ladder_r2", "ladder_r3"]

def parse(lines, rep, cell):
    rows = []
    for l in lines:
        p = l.split()
        if len(p) == 5 and p[0].startswith("s") and p[1].isdigit():
            rows.append({"replica": rep, "grid_cell_nm": cell, "stage": p[0], "frame": int(p[1]),
                         "time_ns": 50 + 10 * int(p[1]), "upper_empty": int(p[2]),
                         "lower_empty": int(p[3]), "squares": int(p[4])})
    return rows

rows = []
for rep in REPLICAS:
    f = os.path.join(D, f"holes_{rep}", "holes_summary.txt")
    if os.path.exists(f):
        r = parse(open(f).read().splitlines(), rep, 1.0)
        rows += r; print(f"  1.0 nm  {rep}: {len(r)} rows from {f}")
    else:
        print(f"  (missing {f})")

s05 = os.path.join(D, "holes_ladder_r1", "holes_05.py")
if os.path.exists(s05):
    p = subprocess.run([sys.executable, s05, os.path.join(D, "holes_ladder_r1")], capture_output=True, text=True)
    r = parse(p.stdout.splitlines(), "ladder_r1", 0.5)
    rows += r; print(f"  0.5 nm  ladder_r1: {len(r)} rows (re-run of holes_05.py)")
    with open(os.path.join(D, "holes_ladder_r1", "holes_05_summary.txt"), "w") as fo:
        fo.write(p.stdout)
else:
    print(f"  (missing {s05})")

if not rows:
    sys.exit("No pore-check results found.")
out = os.path.join(D, "pore_check.csv")
with open(out, "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
nonzero = [r for r in rows if r["upper_empty"] or r["lower_empty"]]
print(f"\nSaved {out}: {len(rows)} rows; rows with any empty square: {len(nonzero)}")
for r in nonzero:
    print(f"  {r['replica']} {r['grid_cell_nm']} nm {r['stage']} {r['time_ns']} ns: upper {r['upper_empty']}, lower {r['lower_empty']}")
