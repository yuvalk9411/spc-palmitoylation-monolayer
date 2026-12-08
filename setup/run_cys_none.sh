#!/bin/bash
cd ~/gromacs_projects/monolayer_benchmark
for t in cys none; do
  echo "=== $t: build ($(date +%H:%M)) ==="
  python3 build_system.py $t > sim12_${t}_build.log 2>&1 || { echo "FAILED in build for $t, see sim12_${t}_build.log"; exit 1; }
  echo "=== $t: continued minimization ($(date +%H:%M)) ==="
  python3 check_em.py $t > sim12_${t}_em.log 2>&1 || { echo "FAILED in minimization for $t, see sim12_${t}_em.log"; exit 1; }
  echo "=== $t: equilibration ($(date +%H:%M)) ==="
  python3 equil12.py $t > sim12_${t}_equil.log 2>&1 || { echo "FAILED in equilibration for $t, see sim12_${t}_equil.log"; exit 1; }
done
echo "=== ALL DONE ($(date +%H:%M)) ==="
for t in cys none; do
  echo
  echo "################ $t ################"
  sed '/== grompp ==/q' sim12_${t}_build.log
  grep -E "Maximum force|converge" sim12_${t}_em.log
  tail -n 22 sim12_${t}_equil.log
done
