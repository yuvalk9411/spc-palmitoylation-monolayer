#!/bin/bash
# Fixes two bugs in hysteresis.py (Claude's) and re-checks from saved CSVs.
cd ~/gromacs_projects/monolayer_benchmark/analysis/hysteresis || exit 1
cp hysteresis.py hysteresis_v1_20261120.py
# 1) cross-check: tail_order.csv calls the APL column APL_all_nm2
sed -i 's/"apl", "s_dppc"\]/"apl_all_nm2", "s_dppc"]/' hysteresis.py
# 2) drift: compare to the drift's own expected noise, sqrt(2*NBLOCK) x block SE
sed -i 's/abs() > DRIFT_FLAG)/abs() > DRIFT_FLAG * np.sqrt(2 * NBLOCK))/' hysteresis.py
sed -i 's/> {DRIFT_FLAG} x block SE)/> {DRIFT_FLAG} x expected noise = {DRIFT_FLAG * np.sqrt(2 * NBLOCK):.2f} x block SE)/' hysteresis.py
sed -i 's/# flag a stage if |block5 - block1| > DRIFT_FLAG x block SE/# flag if |block5 - block1| > DRIFT_FLAG x its expected noise (sqrt(2*NBLOCK) x block SE)/' hysteresis.py
echo "--- patched lines:"
grep -n "DRIFT_FLAG\|apl_all_nm2" hysteresis.py
echo
python3 - << 'PY'
import pandas as pd, numpy as np
ps = pd.read_csv("hysteresis_per_stage.csv")
thr = 2.0 * np.sqrt(10)
fl = ps[(ps.APL_drift_over_SE.abs() > thr) | (ps.S_drift_over_SE.abs() > thr)]
print(f"Drift flags, corrected threshold ({thr:.2f} x block SE): {len(fl)} of {len(ps)} stages")
if len(fl):
    print(fl[["system","replica","stage","APL_drift_over_SE","S_drift_over_SE"]].round(2).to_string(index=False))
print("Largest |drift / SE|:  APL %.2f   S %.2f" % (ps.APL_drift_over_SE.abs().max(), ps.S_drift_over_SE.abs().max()))
t = pd.read_csv("../order/tail_order.csv")[["system","replica","stage","APL_all_nm2","S_DPPC"]]
m = ps.merge(t, on=["system","replica","stage"], suffixes=("", "_old"))
print(f"Cross-check vs tail_order.csv ({len(m)} rows): max |APL diff| = {np.abs(m.APL_nm2 - m.APL_all_nm2).max():.5f} nm^2,"
      f"  max |S diff| = {np.abs(m.S_DPPC - m.S_DPPC_old).max():.5f}   (expect ~0)")
PY
