#!/bin/bash
cd ~/gromacs_projects/monolayer_benchmark
while pgrep -f "ladder30.py cyspnd 1" > /dev/null; do sleep 120; done
for job in "cys 1" "cyspnd 2" "cys 2" "cyspnd 3" "cys 3"; do
  set -- $job
  echo "=== $1 replica $2 ($(date '+%a %H:%M')) ==="
  python3 ladder30.py $1 $2 || { echo "FAILED at $1 replica $2"; exit 1; }
done
echo "=== ALL DONE ($(date '+%a %H:%M')) ==="
