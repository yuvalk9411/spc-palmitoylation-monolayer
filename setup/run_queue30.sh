#!/bin/bash
cd ~/gromacs_projects/monolayer_benchmark
while pgrep -f "run_rest30.sh|run_replicas30.sh|ladder30.py" > /dev/null; do sleep 120; done
for job in "cys 1" "cyspnd 2" "cys 2" "cyspnd 3" "cys 3" "none 1" "none 2" "none 3"; do
  set -- $job
  if [ -f sim30_$1/ladder_r$2/s8.gro ]; then echo "skip $1 replica $2 (finished)"; continue; fi
  echo "=== $1 replica $2 ($(date '+%a %H:%M')) ==="
  python3 ladder30.py $1 $2 || { echo "FAILED at $1 replica $2"; exit 1; }
done
echo "=== ALL DONE ($(date '+%a %H:%M')) ==="
