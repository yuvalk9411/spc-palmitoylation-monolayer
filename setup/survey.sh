#!/bin/bash
# Read-only survey of the project folder. Changes nothing.
cd ~/gromacs_projects/monolayer_benchmark || exit 1

echo "===== FOLDERS ====="
find . -maxdepth 2 -type d | sort

echo
echo "===== ENERGY FILES (.edr): date, size, path, last time in ps ====="
find . -name "*.edr" | sort | while read -r f; do
    last=$(gmx check -e "$f" 2>&1 | grep -i "last energy frame" | awk '{print $NF}')
    echo "$(date -r "$f" '+%Y-%m-%d %H:%M')  $(du -h "$f" | cut -f1)  $f  (last time: ${last:-?} ps)"
done

echo
echo "===== RUN INPUT (.tpr), TRAJECTORY (.xtc), STRUCTURE (.gro) FILES ====="
find . \( -name "*.tpr" -o -name "*.xtc" -o -name "*.gro" \) -not -path "./martini-forcefields/*" | sort

echo
echo "===== MOLECULE COUNTS from each .top file ====="
find . -name "*.top" -not -path "./martini-forcefields/*" | sort | while read -r f; do
    echo "--- $f"
    awk '/\[ *molecules *\]/{on=1; next} /^\[/{on=0} on && NF && $1 !~ /^;/' "$f"
done
