#!/bin/bash
cd ~/gromacs_projects/monolayer_benchmark
until grep -q "ALL DONE: cyspnd" run_cyspnd.out 2>/dev/null || ! pgrep -f run_cyspnd.py > /dev/null; do sleep 120; done
while pgrep gmx > /dev/null; do sleep 60; done
echo "=== starting bilayer test ($(date '+%a %H:%M')) ==="
python3 bilayer_test.py
echo "=== bilayer test finished ($(date '+%a %H:%M')) ==="
