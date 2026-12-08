import re, math
import numpy as np
import MDAnalysis as mda

def unit(v):
    return v / np.linalg.norm(v)

stats = {"helix depth (nm)": [], "palmitoyl C4 depth (nm)": [], "helix tilt (deg)": []}
between, within = {k: [] for k in stats}, {k: [] for k in stats}
for tag in ("cysp", "cys"):
    res_of, name_of, sec = [], [], None
    for line in open(f"proteins/{tag}/molecule_0.itp", errors="replace"):
        s = line.split(";")[0].strip()
        if not s or s.startswith("#"):
            continue
        m = re.match(r"^\[\s*(\w+)\s*\]", s)
        if m:
            sec = m.group(1).lower(); continue
        t = s.split()
        if sec == "atoms" and len(t) >= 5:
            res_of.append(int(t[2])); name_of.append(t[4])
    N = len(res_of)
    loc = {(r, n): i for i, (r, n) in enumerate(zip(res_of, name_of))}
    nprot = 0
    for l in open(f"sim12_{tag}/system.top"):
        t = l.split()
        if len(t) == 2 and t[0] == "molecule_0":
            nprot = int(t[1])
    bb_h = [loc[(r, "BB")] for r in range(9, 35)]
    c4 = [loc[(5, "C4")], loc[(6, "C4")]] if (5, "C4") in loc else []
    u = mda.Universe(f"sim12_{tag}/eq4.gro", f"sim12_{tag}/eqlong.xtc")
    nm, rn = u.atoms.names, u.atoms.resnames
    po4 = np.where(np.isin(rn, ["DPPC", "POPG"]) & (nm == "PO4"))[0]
    tail = np.where(np.isin(rn, ["DPPC", "POPG"]) & np.isin(nm, ["C4A", "C4B"]))[0]
    start = u.atoms.n_atoms - nprot * N
    series = {k: [[] for _ in range(nprot)] for k in stats}
    leaves = None
    for ts in u.trajectory:
        if ts.time < 10000:
            continue
        box = ts.dimensions[:3] / 10.0
        P = u.atoms.positions / 10.0
        if leaves is None:
            mid = P[po4, 2].mean()
            tail_up = P[tail, 2] > mid
            leaves = ["upper" if P[start + c * N: start + (c + 1) * N][bb_h, 2].mean() > mid else "lower" for c in range(nprot)]
        plane = {}
        for leaf, msk in (("upper", tail_up), ("lower", ~tail_up)):
            a = np.angle(np.exp(2j * np.pi * P[tail, 2][msk] / box[2]).mean())
            plane[leaf] = (a * box[2] / (2 * np.pi)) % box[2]
        for c in range(nprot):
            leaf = leaves[c]
            X = P[start + c * N: start + (c + 1) * N]
            ref = X[bb_h[0]]
            d = X - ref
            d -= box * np.round(d / box)
            X = ref + d
            def depth(z):
                dz = z - plane[leaf]
                dz -= box[2] * np.round(dz / box[2])
                return dz if leaf == "upper" else -dz
            Xh = X[bb_h]
            A = unit(Xh[-4:].mean(0) - Xh[:4].mean(0))
            series["helix depth (nm)"][c].append(depth(Xh[:, 2].mean()))
            series["helix tilt (deg)"][c].append(math.degrees(math.asin(min(1.0, abs(A[2])))))
            if c4:
                series["palmitoyl C4 depth (nm)"][c].append(depth(X[c4][:, 2].mean()))
    for k in stats:
        if series[k][0]:
            arr = np.array(series[k])
            between[k].append(np.var(arr.mean(1), ddof=1))
            within[k].append(np.mean(arr.std(1, ddof=1)))
print("Noise from the fixed-area pilot (10-50 ns; no means or system comparisons printed)")
print(f"{'quantity':<26}{'SD between the 4 proteins':>28}{'frame-to-frame SD':>22}")
for k in stats:
    if between[k]:
        print(f"{k:<26}{math.sqrt(np.mean(between[k])):>28.3f}{np.mean(within[k]):>22.3f}")
print("\nrough guide: the difference of two Delta values (Delta cys - Delta cysp), each from 4-protein means, has noise of about the 'between' SD (if windows are independent; likely optimistic).")
print("A margin of about twice that is a common convention, not a rule. Record that you used this pilot.")
