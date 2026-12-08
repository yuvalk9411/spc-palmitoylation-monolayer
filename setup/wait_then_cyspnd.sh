#!/bin/bash
cd ~/gromacs_projects/monolayer_benchmark
until grep -q -E "ALL DONE|FAILED" run_ladder_r1.out; do sleep 120; done
echo "=== ladder launcher finished ($(date '+%a %H:%M')); starting cysp without PTM dihedrals ==="
python3 run_cyspnd.py
