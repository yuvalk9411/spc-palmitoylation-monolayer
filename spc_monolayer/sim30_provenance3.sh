#!/bin/bash
cd ~/gromacs_projects/monolayer_benchmark

echo "== velocity settings used for s1 (from the processed mdp) =="
for s in sim30_none sim30_cys sim30_cyspnd; do
  echo "--- $s"; grep -iE "^\s*(gen[-_]vel|gen[-_]temp|gen[-_]seed|dt)\s*=" $s/ladder_r1/s1_out.mdp
done

echo; echo "== do the start files carry velocities? (44 chars = no, 68 = yes) =="
for f in sim30_*/rep1_start.gro; do echo "$f : $(sed -n 3p "$f" | awk '{print length($0)}') chars"; done

echo; echo "== vacuum gap check: largest empty z-gap in each start file =="
python3 - << 'PY'
import glob
for f in sorted(glob.glob("sim30_*/rep*_start.gro")):
    L = open(f).read().splitlines()
    n = int(L[1]); bz = float(L[2 + n].split()[2])
    beads = [(l[5:10].strip(), float(l[36:44]) % bz) for l in L[2:2 + n]]
    z = sorted(b[1] for b in beads)
    gaps = [(z[i + 1] - z[i], z[i], z[i + 1]) for i in range(len(z) - 1)]
    gaps.append((z[0] + bz - z[-1], z[-1], z[0] + bz))   # gap across the periodic boundary
    g, lo, hi = max(gaps)
    print(f"{f:28} box_z {bz:5.1f}  largest empty gap {g:5.1f} nm  (z {lo:5.1f} -> {hi % bz:5.1f})")
PY

echo; echo "== where did cyspnd's starting frames come from? search for the equilibration that wrote them =="
grep -rn --include=*.sh --include=*.py --include=*.txt -E "rep[123]_raw|raw\.gro" . 2>/dev/null | grep -v analysis/ | head -20
ls -d */ | grep -iE "cysp|eq|equil|prod" 
