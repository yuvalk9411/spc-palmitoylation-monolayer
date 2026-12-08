import os

R = "m3_lipids"
B = os.path.join(R, "Martini_lipid_Benchmark")
print("== Martini_lipid_Benchmark (depth 2) ==")
for dp, dn, fn in os.walk(B):
    depth = dp[len(B):].count(os.sep)
    if depth > 1:
        dn[:] = []
        continue
    print(f"{dp}: {len(dn)} folders, {len(fn)} files; e.g. {sorted(dn)[:5]} {sorted(fn)[:5]}")

for f in sorted(os.listdir(B)):
    if f.lower().startswith("readme") or f.lower().endswith(".md"):
        print(f"\n--- {f} (first 40 lines) ---")
        print("\n".join(open(os.path.join(B, f), errors="replace").read().splitlines()[:40]))

print("\n== autobuild-lipid-properties.xlsx ==")
try:
    import openpyxl
except ImportError:
    raise SystemExit("openpyxl is not installed: run  python3 -m pip install openpyxl  and rerun this script")
wb = openpyxl.load_workbook(os.path.join(R, "autobuild-lipid-properties.xlsx"), read_only=True, data_only=True)
for ws in wb.worksheets:
    rows = list(ws.iter_rows(values_only=True))
    print(f"\n-- sheet '{ws.title}': {len(rows)} rows")
    for r in rows[:3]:
        print("   header:", [c for c in r if c is not None][:14])
    shown = 0
    for r in rows:
        cells = [str(c) for c in r if c is not None]
        if cells and any(c.strip().upper().startswith(("DPPC", "POPG", "CHOL")) for c in cells[:2]) and shown < 6:
            print("   row:", cells[:14])
            shown += 1
