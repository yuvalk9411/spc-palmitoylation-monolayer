import numpy as np

HEAD = {"DPPC": "PO4", "POPG": "PO4", "CHOL": "ROH"}
for label, path in (("built", "sim12_cysp/start.gro"), ("equilibrated 50 ns", "sim12_cysp/eqlong.gro")):
    L = open(path).read().splitlines()
    n = int(L[1])
    box = [float(x) for x in L[-1].split()[:3]]
    z = np.array([float(l[36:44]) for l in L[2:2 + n] if l[5:10].strip() in HEAD and l[10:15].strip() == HEAD[l[5:10].strip()]])
    mid = z.mean()
    print(f"\n{label}: box {box[0]:.2f} x {box[1]:.2f} x {box[2]:.2f} nm, {len(z)} headgroup beads")
    for name, sel in (("upper monolayer", z > mid), ("lower monolayer", z <= mid)):
        v = z[sel]
        print(f"  {name}: mean z {v.mean():.2f} nm, std {v.std():.2f} nm, 1st-99th percentile {np.percentile(v, 1):.2f} to {np.percentile(v, 99):.2f} nm ({sel.sum()} beads)")
