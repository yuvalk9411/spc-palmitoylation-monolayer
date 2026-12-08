#!/bin/bash
# Student decision (Nov 21, 21:31): no film-wide buckling -> every pair uses the not-buckled rule.
cd ~/gromacs_projects/monolayer_benchmark/analysis/hypothesis || exit 1
cp hypothesis_test.py hypothesis_test_v1_20261121.py
python3 - << 'PY'
p = "hypothesis_test.py"
s = open(p).read()
s = s.replace('MIXED_RULE = "inconclusive"',
              'USE_BUCKLED_RULE = False      # student (Nov 21): no film-wide buckling; all pairs use the not-buckled rule\n'
              'MIXED_RULE = "inconclusive"', 1)
old = '            bc, bp = truthy(get(rf, CYS, rc, K1, "buckled")), truthy(get(rf, CYSP, rp, K1, "buckled"))\n'
assert old in s, "buckling line not found - script not patched"
s = s.replace(old, old + '            if not USE_BUCKLED_RULE:\n                bc, bp = False, False\n', 1)
s = s.replace('print(f"Settings: THRESH {THRESH} nm;',
              'print(f"Buckled rule used: {USE_BUCKLED_RULE}. Settings: THRESH {THRESH} nm;', 1)
s = s.replace('note = f"ΔD = D(s4) − D(s1). A(cys) = {A[CYS]:.3f} nm, A(cysp) = {A[CYSP]:.3f} nm."',
              'note = f"ΔD = D(s4) − D(s1); ΔΔD = ΔD(cys) − ΔD(cysp); threshold ±{THRESH} nm." + '
              '(f" A(cys) = {A[CYS]:.3f} nm, A(cysp) = {A[CYSP]:.3f} nm." if USE_BUCKLED_RULE '
              'else " Every pair judged with the not-buckled rule (no film-wide buckling).")', 1)
open(p, "w").write(s)
print("patched")
PY
grep -n "USE_BUCKLED_RULE\|^THRESH" hypothesis_test.py
