#!/bin/bash
# diagnose.sh - collects info about your GROMACS setup and SP-C files
# Run from the folder containing your SP-C files:  bash diagnose.sh
OUT=diagnose_output.txt
{
echo "===== 1. GROMACS VERSION ====="
gmx --version 2>&1 | head -n 8

echo; echo "===== 2. FILES IN THIS FOLDER ====="
ls -lh

echo; echo "===== 3. MARTINI VERSION CLUES (searching all .itp/.top/.mdp/.gro/.pdb) ====="
grep -i -n -E "martini|v2\.[0-9]|v3\.[0-9]|martinize" *.itp *.top *.gro *.pdb 2>/dev/null | head -n 40

echo; echo "===== 4. #include LINES ====="
grep -n "#include" *.itp *.top 2>/dev/null

echo; echo "===== 5. PROTEIN .itp HEADERS (first 40 lines of each .itp) ====="
for f in *.itp; do
  [ -f "$f" ] && { echo "--- $f ---"; head -n 40 "$f"; }
done

echo; echo "===== 6. PALMITOYL / LIPIDATION CLUES ====="
grep -i -n -E "palm|PAL|CYSP|lipid|thioester" *.itp *.top *.gro *.pdb 2>/dev/null | head -n 40

echo; echo "===== 7. MOLECULE / ATOM COUNTS ====="
for f in *.gro; do
  [ -f "$f" ] && { echo "--- $f ---"; head -n 2 "$f"; tail -n 1 "$f"; }
done
} > "$OUT" 2>&1

echo "Done. Open $OUT and paste its contents to me."
