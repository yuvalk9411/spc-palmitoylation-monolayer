#!/bin/bash
# Step 1 quick checks: per-protein spread, fixed contacts plot, pore known-answer test (+ Excel refresh),
# and an independent GROMACS check of the isotherm numbers for sim30_none r1 s1.
A=~/gromacs_projects/monolayer_benchmark/analysis
cd ~/gromacs_projects/monolayer_benchmark

echo "=== 1. Per-protein spread (any protein with < 3 phospholipid contacts?) ==="
python3 $A/contacts/per_protein_spread.py | tee $A/contacts/per_protein_spread.txt | tail -6

echo; echo "=== 2. Fixed POPG contacts graph ==="
(cd $A/contacts && python3 plot_popg_contacts.py)

echo; echo "=== 3. Pore check known-answer test ==="
(cd $A/isotherm && python3 pore_known_answer.py)

echo; echo "=== 4. Independent isotherm check (GROMACS itself, sim30_none r1 s1, 50-100 ns) ==="
printf "Box-X\nBox-Y\n#Surf*SurfTen\n\n" | gmx energy -f sim30_none/ladder_r1/s1.edr -b 50000 -o /tmp/qc.xvg 2>/dev/null > /tmp/qc.txt
X=$(awk '$1=="Box-X"{print $2}' /tmp/qc.txt); Y=$(awk '$1=="Box-Y"{print $2}' /tmp/qc.txt)
S=$(awk '$1=="#Surf*SurfTen"{print $2}' /tmp/qc.txt)
awk -v x="$X" -v y="$Y" -v s="$S" 'BEGIN{
  g = s/20; apl = x*y/223
  printf "  GROMACS averages: Box-X %s  Box-Y %s  #Surf*SurfTen %s\n", x, y, s
  printf "  by hand: gamma_m = %s / 20 = %.2f mN/m   (script: 30.03)\n", s, g
  printf "  by hand: APL = %s x %s / 223 = %.4f nm2  (script: 0.5259)\n", x, y, apl
  printf "  %s\n", (g > 29.98 && g < 30.08 && apl > 0.5254 && apl < 0.5264) ? "PASS - matches the script" : "CHECK - does not match, paste this to Claude"
}'

echo; echo "=== 5. Refresh Excel workbook ==="
(cd $A && python3 collect_to_excel.py | tail -3)
WINDOCS="$(wslpath "$(cmd.exe /c 'echo %USERPROFILE%' 2>/dev/null | tr -d '\r')")/Documents"
cp $A/all_results.xlsx "$WINDOCS/" && echo "  Copied to $WINDOCS/all_results.xlsx"
