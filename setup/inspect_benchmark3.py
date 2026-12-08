import csv, os

B = "m3_lipids/Martini_lipid_Benchmark"
def rows(f):
    with open(os.path.join(B, f), encoding="utf-8-sig") as fh:
        return list(csv.reader(fh))

for f in ("figure1_apl_data.csv", "figure1_dhh_data.csv", "figure1_2dc_data.csv", "figure1_db_data.csv"):
    R = rows(f)
    print(f"\n-- {f}: columns {R[0]}")
    print("lipids in file:", sorted({r[0] for r in R[1:] if r}))
    for r in R[1:]:
        if r and r[0] in ("DPPC", "POPG"):
            print("  ", r)

for f in ("martini_benchmark_apl.csv", "martini_benchmark_dhh.csv", "martini_benchmark_2dc.csv", "martini_benchmark_db.csv"):
    R = rows(f)
    print(f"\n-- {f}: columns {R[0][:7]}")
    for r in R[1:]:
        if r and r[0] in ("DPPC", "POPG"):
            print("  ", r[:7])
