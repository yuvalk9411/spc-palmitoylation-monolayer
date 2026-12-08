#!/bin/bash
# Which equilibration did sim30_cyspnd's starting frames come from? And were dihedrals on there?
cd ~/gromacs_projects/monolayer_benchmark
TARGET=sim30_cyspnd/rep1_raw.gro
TMP=/tmp/prov4; mkdir -p $TMP

for d in sim_cysp sim12_cyspnd sim12_cysp; do
  [ -d $d ] || continue
  echo; echo "================ $d"
  echo "-- dihedral switch in mdp/top files:"
  grep -rn -E "define|LIPID_PTM_DIHEDRAL" $d --include=*.mdp --include=*.top --include=*.itp 2>/dev/null | head -8
  for x in $(find $d -name "*.xtc" | sort); do
    tpr="${x%.xtc}.tpr"; [ -f "$tpr" ] || tpr=$(ls $(dirname $x)/*.tpr 2>/dev/null | head -1)
    echo "" | gmx trjconv -s "$tpr" -f "$x" -dump 30000 -o $TMP/f.gro > $TMP/log.txt 2>&1 || { echo "   $x : (no 30 ns frame)"; continue; }
    python3 - "$TARGET" $TMP/f.gro "$x" << 'PY'
import sys
def read(p):
    L = open(p).read().splitlines(); n = int(L[1])
    return L[0], [(float(l[20:28]), float(l[28:36]), float(l[36:44])) for l in L[2:2+n]]
t1, a = read(sys.argv[1]); t2, b = read(sys.argv[2])
if len(a) != len(b):
    print(f"   {sys.argv[3]} : different bead count ({len(b)} vs {len(a)})"); sys.exit()
same = sum(1 for p, q in zip(a, b) if max(abs(i - j) for i, j in zip(p, q)) < 0.002)
print(f"   {sys.argv[3]} : {100*same/len(a):5.1f}% of beads identical to {sys.argv[1]}")
PY
  done
done
