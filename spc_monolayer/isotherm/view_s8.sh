#!/bin/bash
# Makes a viewing copy of one s8 trajectory and opens it in VMD, top-down.
REP=${1:-ladder_r1}
D=~/gromacs_projects/monolayer_benchmark/sim30_none/$REP
OUT=~/gromacs_projects/monolayer_benchmark/analysis/isotherm/view_s8_$REP
mkdir -p "$OUT"
cd "$D" || { echo "No folder $D"; exit 1; }

echo "== s8 files in $D =="
ls -lh s8.*

if ! command -v vmd >/dev/null; then echo "!! VMD is not installed (command 'vmd' not found). Stop here and tell Claude."; exit 1; fi
if [ ! -f s8.xtc ]; then echo "!! No s8.xtc here - paste the file list above to Claude."; exit 1; fi

# Last 50 ns, every 10th frame, molecules kept whole, water slab centred in the box.
printf "W\nSystem\n" | gmx trjconv -s s8.tpr -f s8.xtc -o "$OUT/s8_view.xtc" \
    -b 50000 -skip 10 -pbc mol -center 2>&1 | tail -3
printf "W\nSystem\n" | gmx trjconv -s s8.tpr -f s8.xtc -o "$OUT/s8_view.gro" \
    -b 50000 -e 50000 -pbc mol -center 2>&1 | tail -3

cat > "$OUT/top_view.tcl" << 'TCL'
mol delrep 0 top
mol representation VDW 1.0 12
mol color ResName
mol selection {not resname W WF NA CL ION and z > 15}
mol addrep top
mol selupdate 0 top 1
display projection Orthographic
color Display Background white
display resetview
TCL

vmd "$OUT/s8_view.gro" "$OUT/s8_view.xtc" -e "$OUT/top_view.tcl"
