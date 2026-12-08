#!/bin/bash
# Overall label: "inconclusive" when every pair is inconclusive (wording fix, Claude's).
cd ~/gromacs_projects/monolayer_benchmark/analysis/hypothesis || exit 1
python3 - << 'PY'
p = "hypothesis_test.py"
s = open(p).read()
old = 'else f"mixed ({ns} of {n} pairs supported, {nn} not supported)")'
new = ('else f"inconclusive (all {n} pairs inconclusive)" if n and ns == 0 and nn == 0 '
       'else f"mixed ({ns} of {n} pairs supported, {nn} not supported)")')
assert old in s, "label line not found"
open(p, "w").write(s.replace(old, new, 1))
print("patched")
PY
python3 hypothesis_test.py 2>&1 | tee run_hypothesis_$(date +%Y%m%d)_relabel.txt
