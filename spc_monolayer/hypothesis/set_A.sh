#!/bin/bash
# A = 1 x mean far-field roughness of the group's included s4 boxes (student, Nov 21).
cd ~/gromacs_projects/monolayer_benchmark/analysis/hypothesis || exit 1
sed -i 's/^A_FACTOR = 0.5 .*/A_FACTOR = 1.0                # student: 1 x far-field roughness (Nov 21)/' hypothesis_test.py
sed -i 's/^A_STAT = "max" .*/A_STAT = "mean"               # student: mean over the group included s4 boxes (Nov 21)/' hypothesis_test.py
echo "--- settings now:"
grep -n "^THRESH\|^A_FACTOR\|^A_STAT\|^MIXED_RULE" hypothesis_test.py
