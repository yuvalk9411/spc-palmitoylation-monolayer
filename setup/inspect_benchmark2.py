import os, csv
from collections import Counter
import openpyxl

R = "m3_lipids"
B = os.path.join(R, "Martini_lipid_Benchmark")
wb = openpyxl.load_workbook(os.path.join(R, "autobuild-lipid-properties.xlsx"), read_only=True, data_only=True)
ws = wb.worksheets[0]
rows = list(ws.iter_rows(values_only=True))
hdr = [str(h) for h in rows[0]]
data = rows[1:]
print("== columns ==")
for i, h in enumerate(hdr):
    print(i, h)

ix = {h: i for i, h in enumerate(hdr)}
print("\n== force fields ==", dict(Counter(str(r[ix['FF']]).strip() for r in data)))
bases = Counter(str(r[ix['base']]).strip() for r in data)
print("== 'base' values (top 25) ==", bases.most_common(25))

ours = ("DPPC", "POPG", "CHOL")
def has(r):
    return any(any(o in str(r[ix[c]]).upper() for o in ours) for c in ("simName", "lipid", "base"))
match = [r for r in data if has(r)]
print(f"\n== rows mentioning DPPC / POPG / CHOL in simName, lipid or base: {len(match)} ==")
val_cols = [h for h in hdr if "avg" in h and ("Thickness" in h or "APL" in h)]
temp_cols = [h for h in hdr if "temp" in h.lower() or h.strip().upper() in ("T", "T/K")]
print("temperature-like columns:", temp_cols or "none found")
print("columns shown:", val_cols)
def show(r):
    vals = []
    for h in val_cols:
        v = r[ix[h]]
        vals.append(f"{v:.2f}" if isinstance(v, (int, float)) else str(v))
    print(f"{str(r[ix['simName']]):<34}{str(r[ix['FF']]).strip():<5}{str(r[ix['lipid']]).strip():<8}{str(r[ix['base']]).strip():<8}", *vals)
print(f"{'simName':<34}{'FF':<5}{'lipid':<8}{'base':<8}", *[h.replace(' avg', '') for h in val_cols])
exact = [r for r in match if str(r[ix['lipid']]).strip().upper() in ours or str(r[ix['base']]).strip().upper() in ours]
for r in (exact or match)[:30]:
    show(r)
print(f"(showing {min(30, len(exact or match))} of {len(exact or match)} rows)")

print("\n== CSV files in Martini_lipid_Benchmark ==")
for f in sorted(os.listdir(B)):
    if f.endswith(".csv"):
        L = open(os.path.join(B, f), errors="replace").read().splitlines()
        print(f"\n-- {f}: {len(L)} lines")
        print("\n".join(l[:150] for l in L[:4]))
