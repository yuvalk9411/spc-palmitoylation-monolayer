#!/bin/bash
# Gathers clues about how the sim30 systems were built (start files, log headers, dates).
cd ~/gromacs_projects/monolayer_benchmark

echo "== sim30 folders and start files =="
ls -l sim30_*/ 2>&1 | head -60

echo; echo "== box size of each rep*_start.gro (last line) =="
for f in sim30_*/rep*_start.gro sim30_*/*/rep*_start.gro; do
  [ -f "$f" ] && echo "$f : $(tail -1 "$f")"
done

echo; echo "== how s1 was started (command line + working dir + date) =="
for f in sim30_*/ladder_r1/s1.log; do
  echo "--- $f"
  grep -m1 -E "^Command line:" -A1 "$f"
  grep -m1 -E "^Working dir:" "$f"
  grep -m1 -E "^Started mdrun|^Process ID|started at" "$f"
done

echo; echo "== any other files/scripts mentioning sim30 or 30 nm =="
grep -rl --include=*.sh --include=*.py --include=*.mdp --include=*.txt -E "sim30|30\.0" . 2>/dev/null | grep -v analysis/ | head -30

echo; echo "== recently modified em/eq/nvt files anywhere (possible sim30 prep) =="
find . -name "*.tpr" \( -name "em*" -o -name "eq*" -o -name "nvt*" \) -newer sim12_none 2>/dev/null | head -30
