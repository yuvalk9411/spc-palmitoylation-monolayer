#!/bin/bash
cd ~/gromacs_projects/monolayer_benchmark
for t in cysp cys none; do
  echo "=== $t ($(date +%H:%M)) ==="
  python3 eqlong.py $t || { echo "FAILED at $t"; exit 1; }
done
echo "=== ALL DONE ($(date +%H:%M)) ==="
