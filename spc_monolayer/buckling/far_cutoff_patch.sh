#!/bin/bash
# Adds a --far cutoff option (sensitivity check) and 3-decimal grid labels to roughness_far.py.
cd ~/gromacs_projects/monolayer_benchmark/analysis/buckling || exit 1
cp roughness_far.py roughness_far_v1_20261121.py
sed -i 's/^FAR_NM = 2.5 .*/FAR_NM = 2.5                       # student choice (main); --far X for sensitivity\nfor _i, _a in enumerate(sys.argv):\n    if _a == "--far":\n        FAR_NM = float(sys.argv[_i + 1])\nTAG = "" if FAR_NM == 2.5 else f"_{FAR_NM:g}nm"/' roughness_far.py
sed -i 's/"roughness_far_per_leaflet.csv"/f"roughness_far{TAG}_per_leaflet.csv"/' roughness_far.py
sed -i 's/"roughness_far_per_box.csv"/f"roughness_far{TAG}_per_box.csv"/' roughness_far.py
sed -i 's/f"buckling_grid_far.{ext}"/f"buckling_grid_far{TAG}.{ext}"/' roughness_far.py
sed -i 's/{r.roughness_nm:.2f}/{r.roughness_nm:.3f}/' roughness_far.py
sed -i 's/roughness > {thr:.2f} nm/roughness > {thr:.3f} nm/' roughness_far.py
echo "--- patched lines:"
grep -n "FAR_NM\|TAG\|:.3f" roughness_far.py
