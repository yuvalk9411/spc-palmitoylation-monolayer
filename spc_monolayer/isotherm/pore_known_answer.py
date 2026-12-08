#!/usr/bin/env python3
"""Known-answer test for the pore check.
Takes one real snapshot (ladder_r1 s1, 50 ns), removes every lipid that has any bead inside a chosen
patch of the UPPER monolayer, and runs the unchanged pore-check code (holes_ladder_r1/holes.py) on:
  control (no change), a 1-square hole, a 2x2-square hole.
Expected (1 nm grid): upper 0 / 1 / 4, lower 0 / 0 / 0.  Writes pore_known_answer.csv."""
import csv, os, shutil, subprocess, sys
D = os.path.expanduser("~/gromacs_projects/monolayer_benchmark/analysis/isotherm")
SRC = os.path.join(D, "holes_ladder_r1", "s1_frame0.gro")
CODE = os.path.join(D, "holes_ladder_r1", "holes.py")
T = os.path.join(D, "pore_known_answer")
LIPIDS = {"DPPC", "POPG", "CHOL"}
CELL = 1.0
I0, J0 = 4, 4                       # grid square where the hole starts (near the middle of the box)
TESTS = [("control", 0, "s1", 0), ("hole_1x1", 1, "s2", 1), ("hole_2x2", 2, "s3", 4)]  # name, size, slot, expected

for f in (SRC, CODE):
    if not os.path.exists(f):
        sys.exit(f"!! missing {f} - run hole_check.sh for ladder_r1 first")
L = open(SRC).read().splitlines()
n = int(L[1]); atoms = L[2:2 + n]; boxline = L[2 + n]
bx, by, bz = [float(v) for v in boxline.split()[:3]]
nx, ny = int(bx // CELL), int(by // CELL)
cw, ch = bx / nx, by / ny            # actual square size used by holes.py

mol, m, prev = [], -1, None          # molecule id for each bead (new id when residue number/name changes)
for l in atoms:
    key = l[0:10]
    if key != prev:
        m += 1; prev = key
    mol.append(m)

if os.path.isdir(T):
    shutil.rmtree(T)
os.makedirs(T)
removed = {}
for name, size, slot, _ in TESTS:
    x0, x1, y0, y1 = I0 * cw, (I0 + size) * cw, J0 * ch, (J0 + size) * ch
    drop = set()
    for l, k in zip(atoms, mol):
        if l[5:10].strip() in LIPIDS:
            x, y, z = float(l[20:28]) % bx, float(l[28:36]) % by, float(l[36:44])
            if z > bz / 2 and x0 <= x < x1 and y0 <= y < y1:
                drop.add(k)
    keep = [l for l, k in zip(atoms, mol) if k not in drop]
    removed[name] = len(drop)
    with open(os.path.join(T, f"{slot}_frame0.gro"), "w") as fo:
        fo.write(f"known-answer test: {name}\n{len(keep)}\n" + "\n".join(keep) + "\n" + boxline + "\n")

p = subprocess.run([sys.executable, CODE, T], capture_output=True, text=True)
found = {}
for l in p.stdout.splitlines():
    q = l.split()
    if len(q) == 5 and q[0].startswith("s") and q[1].isdigit():
        found[q[0]] = (int(q[2]), int(q[3]), int(q[4]))
if not found:
    print(p.stdout, p.stderr); sys.exit("!! could not read the pore-check output")

rows, allpass = [], True
print(f"Grid {nx} x {ny} squares of {cw:.3f} x {ch:.3f} nm; hole starts at square ({I0},{J0})\n")
print(f"{'test':10} {'lipids removed':>14} {'upper exp/found':>16} {'lower exp/found':>16}  result")
for name, size, slot, exp in TESTS:
    up, lo, sq = found.get(slot, (None, None, None))
    ok = (up == exp and lo == 0)
    allpass &= ok
    note = "PASS" if ok else ("CHECK: more squares empty than the hole (a removed lipid's neighbour square emptied too)"
                              if up is not None and up > exp and lo == 0 else "FAIL")
    print(f"{name:10} {removed[name]:14d} {exp:>7d} / {up!s:<6} {0:>7d} / {lo!s:<6}  {note}")
    rows.append({"test": name, "hole_squares": size * size, "lipids_removed": removed[name], "grid_cell_nm": CELL,
                 "expected_upper": exp, "found_upper": up, "expected_lower": 0, "found_lower": lo,
                 "squares": sq, "result": note.split(":")[0]})
out = os.path.join(D, "pore_known_answer.csv")
with open(out, "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(f"\n{'ALL PASS' if allpass else 'NOT ALL PASS - look at the lines above'}.  Saved {out}")
print(f"Test structures (open in VMD to see the holes): {T}/s2_frame0.gro, s3_frame0.gro")
