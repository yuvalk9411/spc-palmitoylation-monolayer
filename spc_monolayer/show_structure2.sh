#!/bin/bash
# Print setup()/count() of popg_contacts.py and the input list of collect_to_excel.py (read-only).
A=~/gromacs_projects/monolayer_benchmark/analysis
echo "===== popg_contacts.py lines 49-95"
sed -n '49,95p' $A/contacts/popg_contacts.py
echo "===== collect_to_excel.py: files and sheets it uses"
grep -nE "csv|xlsx|sheet|glob|read_|to_excel|ExcelWriter" $A/collect_to_excel.py | head -40
