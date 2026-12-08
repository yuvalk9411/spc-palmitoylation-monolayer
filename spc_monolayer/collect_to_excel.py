#!/usr/bin/env python3
"""Collect all analysis result CSVs into one Excel workbook (one sheet per CSV + a README sheet).
The CSVs stay the original data; re-run this after any analysis is re-run to refresh the workbook."""
import datetime, glob, os, sys
try:
    import pandas as pd
except ImportError:
    sys.exit("pandas is not installed here - try:  python3 -m pip install pandas openpyxl")

A = os.path.expanduser("~/gromacs_projects/monolayer_benchmark/analysis")
OUT = os.path.join(A, "all_results.xlsx")
# sheet name (max 31 characters) : CSV path relative to analysis/
SHEETS = {
    "isotherm_blocks":        "isotherm/isotherm_sim30_blocks.csv",
    "isotherm_replica_summ":  "isotherm/isotherm_sim30_replica_summary.csv",
    "isotherm_none_sim30":    "isotherm/isotherm_none_sim30.csv",
    "contacts_per_replica":   "contacts/popg_contacts_per_replica.csv",
    "contacts_per_protein":   "contacts/popg_contacts_per_protein.csv",
    "tail_order":             "order/tail_order.csv",
}
info, found = [], {}
for sheet, rel in SHEETS.items():
    p = os.path.join(A, rel)
    if os.path.exists(p):
        found[sheet] = pd.read_csv(p)
        mtime = datetime.datetime.fromtimestamp(os.path.getmtime(p)).strftime("%Y-%m-%d %H:%M")
        info.append({"sheet": sheet, "source CSV": "analysis/" + rel, "CSV last written": mtime, "rows": len(found[sheet])})
    else:
        info.append({"sheet": sheet, "source CSV": "analysis/" + rel, "CSV last written": "(missing)", "rows": 0})
# any other CSVs in analysis/ not listed above, so nothing is left out
known = {os.path.join(A, r) for r in SHEETS.values()}
for p in sorted(glob.glob(os.path.join(A, "**", "*.csv"), recursive=True)):
    if p not in known and "/tmp/" not in p:
        name = os.path.splitext(os.path.basename(p))[0][:31]
        found[name] = pd.read_csv(p)
        mtime = datetime.datetime.fromtimestamp(os.path.getmtime(p)).strftime("%Y-%m-%d %H:%M")
        info.append({"sheet": name, "source CSV": os.path.relpath(p, os.path.dirname(A)), "CSV last written": mtime, "rows": len(found[name])})

with pd.ExcelWriter(OUT, engine="openpyxl") as w:
    pd.DataFrame(info).to_excel(w, sheet_name="README", index=False)
    for sheet, df in found.items():
        df.to_excel(w, sheet_name=sheet, index=False)
print(f"Saved {OUT} with {len(found)} data sheets:")
for i in info:
    print(f"  {i['sheet']:24} <- {i['source CSV']}  ({i['CSV last written']}, {i['rows']} rows)")
