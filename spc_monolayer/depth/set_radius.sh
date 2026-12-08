#!/bin/bash
# Main patch radius 2.5 nm; sensitivity 2 and 3 nm (student's choice, Nov 20).
cd ~/gromacs_projects/monolayer_benchmark/analysis/depth || exit 1
cp depth_tilt.py depth_tilt_v2_R2_20261120.py
sed -i 's/^R_MAIN = 2.0 .*/R_MAIN = 2.5          # nm, local patch radius (student choice, Nov 20)/' depth_tilt.py
sed -i 's/^R_SENS = \[1.5, 3.0\].*/R_SENS = [2.0, 3.0]   # nm, sensitivity only (student choice, Nov 20)/' depth_tilt.py
sed -i 's/R = 2 nm (main)/R = 2.5 nm (main)/' depth_tilt.py
sed -i 's/R = 1.5 and 3 nm/R = 2 and 3 nm/' depth_tilt.py
echo "--- radius lines now:"
grep -n "^R_MAIN\|^R_SENS\|R = 2.5 nm (main)\|R = 2 and 3 nm" depth_tilt.py
