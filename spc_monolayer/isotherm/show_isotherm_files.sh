#!/bin/bash
# Read-only: lists the isotherm result files and prints their columns and first rows.
cd ~/gromacs_projects/monolayer_benchmark/analysis/isotherm || exit 1
ls -la *.csv 2>/dev/null
for f in *.csv; do
  echo "=== $f ($(($(wc -l < "$f") - 1)) rows)"
  head -n 4 "$f"
done
