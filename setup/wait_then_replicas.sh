#!/bin/bash
cd ~/gromacs_projects/monolayer_benchmark
while pgrep -f bilayer_test.py > /dev/null; do sleep 120; done
for REP in 2 3; do
  bash run_replicas.sh $REP || { echo "STOPPED at replica $REP"; exit 1; }
done
echo "=== ALL REPLICAS DONE ($(date '+%a %H:%M')) ==="
