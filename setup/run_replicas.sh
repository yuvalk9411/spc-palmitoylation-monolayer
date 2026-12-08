#!/bin/bash
cd ~/gromacs_projects/monolayer_benchmark
REP=$1
for t in cyspnd cys none; do
  echo "=== $t replica $REP ($(date '+%a %H:%M')) ==="
  python3 ladder.py $t $REP || { echo "FAILED at $t replica $REP"; exit 1; }
done
echo "=== ALL DONE replica $REP ($(date '+%a %H:%M')) ==="
