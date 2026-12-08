#!/bin/bash
# Fixed version of provenance4: which eqlong run did each sim30 system's start frames come from?
cd ~/gromacs_projects/monolayer_benchmark
TMP=/tmp/prov5; mkdir -p $TMP

check() {   # $1 = candidate xtc, $2 = sim30 raw file to compare against, $3 = time in ps
  x=$1; target=$2; t=$3
  tpr="${x%.xtc}.tpr"
  [ -f "$x" ] && [ -f "$tpr" ] || { echo "   $x : (xtc or tpr missing)"; return; }
  printf "System\n" | gmx trjconv -s "$tpr" -f "$x" -dump $t -o $TMP/f.gro > $TMP/log.txt 2>&1
  [ -f $TMP/f.gro ] || { echo "   $x : trjconv failed:"; tail -4 $TMP/log.txt; return; }
  python3 - "$target" $TMP/f.gro "$x" $t << 'PY'
import sys
def read(p):
    L = open(p).read().splitlines(); n = int(L[1])
    return L[0], [(float(l[20:28]), float(l[28:36]), float(l[36:44])) for l in L[2:2+n]]
t1, a = read(sys.argv[1]); t2, b = read(sys.argv[2])
if len(a) != len(b):
    print(f"   {sys.argv[3]} @ {sys.argv[4]} ps : different bead count ({len(b)} vs {len(a)})"); sys.exit()
same = sum(1 for p, q in zip(a, b) if max(abs(i - j) for i, j in zip(p, q)) < 0.002)
print(f"   {sys.argv[3]} @ {sys.argv[4]} ps vs {sys.argv[1]} : {100*same/len(a):5.1f}% identical  | frame title: {t2}")
PY
  rm -f $TMP/f.gro
}

echo "== sim30_cyspnd rep1 (t=30 ns): which cysp equilibration? =="
for d in sim12_cyspnd sim12_cysp sim_cysp; do check $d/eqlong.xtc sim30_cyspnd/rep1_raw.gro 30000; done

echo; echo "== same check for the other systems (should match their sim12 eqlong) =="
check sim12_none/eqlong.xtc sim30_none/rep1_raw.gro 30000
check sim12_cys/eqlong.xtc  sim30_cys/rep1_raw.gro  30000
