#!/usr/bin/env python3
"""Check the 4 proteins in each box separately: phospholipid contacts and POPG % per protein.
Flags any protein with fewer than LOW_PL phospholipid neighbours (may have left the monolayer)."""
import csv, os
F = os.path.expanduser("~/gromacs_projects/monolayer_benchmark/analysis/contacts/popg_contacts_per_protein.csv")
LOW_PL = 3.0
rows = list(csv.DictReader(open(F)))
print(f"{'system':13} {'rep':9} {'stg':3}  PL contacts (p1 p2 p3 p4)        POPG % (p1 p2 p3 p4)")
flags = []
for r0 in rows[::4]:
    g = [r for r in rows if r["system"] == r0["system"] and r["replica"] == r0["replica"] and r["stage"] == r0["stage"]]
    pl = [float(r["POPG"]) + float(r["DPPC"]) for r in g]
    pct = [float(r["POPG_pct_of_PL"]) for r in g]
    print(f"{r0['system']:13} {r0['replica']:9} {r0['stage']:3}  " + " ".join(f"{v:6.2f}" for v in pl) +
          "    " + " ".join(f"{v:5.1f}" for v in pct))
    flags += [f"{r0['system']} {r0['replica']} {r0['stage']} protein {i+1}: {v:.2f}" for i, v in enumerate(pl) if v < LOW_PL]
print("\nProteins with fewer than", LOW_PL, "phospholipid contacts:", "none" if not flags else "")
for f in flags: print("  " + f)
