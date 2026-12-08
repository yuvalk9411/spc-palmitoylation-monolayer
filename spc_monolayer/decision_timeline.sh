#!/bin/bash
# Lists dates/times of notes, hypothesis files, scripts, results and runs.
# Times are when each file was created ("born") and last changed ("modified").
cd ~/gromacs_projects/monolayer_benchmark || exit 1
echo "Generated: $(date)   (clock time zone: $(date +%Z))"
echo

echo "=== 1. Notes and hypothesis files (born | last modified | file) ==="
find . -maxdepth 3 \( -name "METHODS_NOTES*.md" -o -name "METHODS_AUTO*.md" -o -name "HYPOTHESIS*" -o -iname "*notes*" \) -type f \
  -exec stat -c '%w | %y | %n' {} \; 2>/dev/null | sort -t'|' -k2
echo

echo "=== 2. Dated lines inside the notes / hypothesis files ==="
for f in $(find . -maxdepth 3 \( -name "METHODS_NOTES*.md" -o -name "HYPOTHESIS*" \) -type f); do
  echo "--- $f"
  grep -nE '20[0-9]{2}-[0-9]{2}-[0-9]{2}|(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)[a-z]* [0-9]{1,2}|[0-9]{1,2}/[0-9]{1,2}/[0-9]{2,4}' "$f"
done
echo

echo "=== 3. Analysis scripts (last modified, oldest first) ==="
find analysis -type f \( -name "*.py" -o -name "*.sh" \) -not -path "*/tmp/*" \
  -printf '%TY-%Tm-%Td %TH:%TM  %p\n' | sort
echo

echo "=== 4. Results and run logs (CSV, figures, txt) ==="
find analysis -type f \( -name "*.csv" -o -name "*.png" -o -name "*.txt" -o -name "*.xlsx" \) -not -path "*/tmp/*" -not -path "*/holes_*/*" \
  -printf '%TY-%Tm-%Td %TH:%TM  %p\n' | sort
echo

echo "=== 5. Simulation runs: stage set up (.tpr) and finished (.gro) ==="
for s in sim30_none sim30_cys sim30_cyspnd; do
  for r in ladder_r1 ladder_r2 ladder_r3; do
    for f in "$s/$r/s1.tpr" "$s/$r/s8.gro"; do
      [ -f "$f" ] && stat -c '%y  %n' "$f"
    done
  done
done
echo

echo "=== 6. Settings files (mdp, top) ==="
find mdp top -maxdepth 2 -type f -printf '%TY-%Tm-%Td %TH:%TM  %p\n' 2>/dev/null | sort
echo

echo "=== 7. Does your bash history store times? ==="
if grep -qE '^#[0-9]{10}$' ~/.bash_history 2>/dev/null; then
  echo "yes - timestamps present"
else
  echo "no - history has commands but no times"
fi
