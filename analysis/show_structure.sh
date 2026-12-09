#!/bin/bash
# Print the function names and key lines of tail_order.py and popg_contacts.py, and find collect_to_excel.py.
A=~/gromacs_projects/monolayer_benchmark/analysis
for f in $A/order/tail_order.py $A/contacts/popg_contacts.py; do
  echo "===== $f"
  grep -nE "^def |^[A-Z_]+ *=|cos|arccos|norm|select_atoms|distance|cutoff|argparse|add_argument" "$f" | head -60
done
echo "===== collect_to_excel.py location:"
find ~/gromacs_projects/monolayer_benchmark -name "collect_to_excel.py"
