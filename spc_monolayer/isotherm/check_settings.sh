#!/bin/bash
# Prints the run settings stored in each .tpr (what GROMACS actually used).
cd ~/gromacs_projects/monolayer_benchmark

show() {
  tpr="$1"
  echo
  echo "================ $tpr"
  gmx dump -s "$tpr" 2>/dev/null > /tmp/dump.txt
  grep -E "^\s*(integrator|coulombtype|coulomb-modifier|rcoulomb|vdwtype|vdw-modifier|rvdw|epsilon-r|tcoupl|pcoupl|pcoupltype|tau-p)\s*=" /tmp/dump.txt
  grep -E "^\s*ref-t:" /tmp/dump.txt
  grep -E -A3 "^\s*ref-p \(3x3\)" /tmp/dump.txt
  grep -E -A3 "^\s*compress \(3x3\)" /tmp/dump.txt
}

echo "== .tpr files found =="
ls water_ref/*.tpr sim30_none/ladder_r1/*.tpr 2>&1

for f in water_ref/*.tpr; do show "$f"; done
for st in s1 s2 s3 s4 s5 s6 s7 s8; do
  f="sim30_none/ladder_r1/${st}.tpr"
  if [ -f "$f" ]; then show "$f"; else echo; echo "(no $f)"; fi
done
