import os, sys, re, math, glob
import numpy as np
import MDAnalysis as mda

TAGS = [a for a in sys.argv[1:]] or ["cysp"]
LADDER = [30, 20, 10, 0, 10, 20, 30, 40]
REP = 1
NAMES = ["helix depth (nm)", "Lys11/Arg12 depth (nm)", "Leu1 depth (nm)", "palmitoyl C4 depth (nm)",
         "roll of charges (deg)", "roll of palmitoyl (deg)", "helix tilt (deg)", "helix RMSD (nm)", "N-term 1-8 RMSD (nm)"]

def unit(v):
    return v / np.linalg.norm(v)

for tag in TAGS:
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
    bb_n = [loc[(r, "BB")] for r in range(1, 9)]
    chg = [loc[(11, "SC2")], loc[(12, "SC2")]]
    have_pal = (5, "C4") in loc and (6, "C4") in loc
    c4 = [loc[(5, "C4")], loc[(6, "C4")]] if have_pal else []
    ref_i, l1 = loc[(17, "BB")], loc[(1, "BB")]
    H0 = [None] * nprot; N0 = [None] * nprot
    leaves, po4, up_mask = None, None, None
    table = {}
    gros = sorted(glob.glob(f"sim12_{tag}/ladder_r{REP}/s[0-9].gro"))
    for gro in gros:
        k = int(os.path.basename(gro)[1:-4])
        xtc = gro.replace(".gro", ".xtc")
        if not os.path.exists(xtc):
            continue
        u = mda.Universe(gro, xtc)
        nm, rn = u.atoms.names, u.atoms.resnames
        start = u.atoms.n_atoms - nprot * N
        if po4 is None:
            po4 = np.where(np.isin(rn, ["DPPC", "POPG"]) & (nm == "PO4"))[0]
        data = {n: [[] for _ in range(nprot)] for n in NAMES}
        nfr = len(u.trajectory)
        for fi, ts in enumerate(u.trajectory):
            if fi >= nfr // 2 or fi == 0:
                pass
            keep = fi >= nfr // 2 and (fi - nfr // 2) % 5 == 0
            first = (k == gros and False) or (H0[0] is None)
            if not keep and not (H0[0] is None and fi == 0):
                continue
            box = ts.dimensions[:3] / 10.0
            P = u.atoms.positions / 10.0
            if leaves is None:
                mid = P[po4, 2].mean()
                up_mask = P[po4, 2] > mid
                leaves = ["upper" if P[start + c * N: start + (c + 1) * N][bb_h, 2].mean() > mid else "lower" for c in range(nprot)]
            zpo = P[po4, 2]
            plane = {}
            for leaf, msk in (("upper", up_mask), ("lower", ~up_mask)):
                a = np.angle(np.exp(2j * np.pi * zpo[msk] / box[2]).mean())
                plane[leaf] = (a * box[2] / (2 * np.pi)) % box[2]
            for c in range(nprot):
                leaf = leaves[c]
                X = P[start + c * N: start + (c + 1) * N].copy()
                ref = X[ref_i]
                d = X - ref
                d -= box * np.round(d / box)
                X = ref + d
                def depth(z):
                    dz = z - plane[leaf]
                    dz -= box[2] * np.round(dz / box[2])
                    return -dz if leaf == "upper" else dz
                Xh = X[bb_h]
                cen = Xh.mean(0)
                A = unit(Xh[-4:].mean(0) - Xh[:4].mean(0))
                perp = lambda v: unit(v - (v @ A) * A)
                nvec = np.array([0, 0, -1.0]) if leaf == "upper" else np.array([0, 0, 1.0])
                Hc, Nt = Xh - cen, X[bb_n] - cen
                if H0[c] is None:
                    H0[c], N0[c] = Hc, Nt
                if not keep:
                    continue
                data[NAMES[0]][c].append(depth(cen[2]))
                data[NAMES[1]][c].append(depth(X[chg][:, 2].mean()))
                data[NAMES[2]][c].append(depth(X[l1][2]))
                data[NAMES[3]][c].append(depth(X[c4][:, 2].mean()) if have_pal else np.nan)
                qd = perp(X[chg].mean(0) - cen)
                data[NAMES[4]][c].append(math.degrees(math.acos(np.clip(qd @ nvec, -1, 1))))
                data[NAMES[5]][c].append(math.degrees(math.acos(np.clip(perp(X[c4].mean(0) - cen) @ nvec, -1, 1))) if have_pal else np.nan)
                data[NAMES[6]][c].append(math.degrees(math.asin(min(1.0, abs(A[2])))))
                U, S, Vt = np.linalg.svd(Hc.T @ H0[c])
                R = U @ np.diag([1, 1, np.sign(np.linalg.det(U @ Vt))]) @ Vt
                data[NAMES[7]][c].append(math.sqrt(((Hc @ R - H0[c]) ** 2).sum(1).mean()))
                data[NAMES[8]][c].append(math.sqrt(((Nt @ R - N0[c]) ** 2).sum(1).mean()))
        table[k] = {n: np.array([np.mean(v) for v in data[n]]) for n in NAMES}
    if not table:
        print(f"{tag}: no finished ladder steps with trajectories")
        continue
    ks = sorted(table)
    print(f"\n=== {tag} replica {REP}: protein behavior per ladder step (mean of 4 copies +/- across-copy SE, frames from the second half of each step) ===")
    print(f"{'quantity':<26}" + "".join(f"{'step ' + str(k) + ' (' + str(LADDER[k - 1]) + ')':>18}" for k in ks))
    for n in NAMES:
        if all(np.isnan(table[k][n]).all() for k in ks):
            continue
        row = ""
        for k in ks:
            v = table[k][n]
            row += f"{v.mean():>10.2f} +/- {v.std(ddof=1) / math.sqrt(len(v)):<4.2f}"
        print(f"{n:<26}{row}")
    with open(f"analysis_ladder_protein_{tag}.csv", "w") as f:
        f.write("step,nominal_mNm,quantity," + ",".join(f"copy{c + 1}" for c in range(nprot)) + "\n")
        for k in ks:
            for n in NAMES:
                f.write(f"{k},{LADDER[k - 1]},{n}," + ",".join(f"{x:.4f}" for x in table[k][n]) + "\n")
    print(f"saved analysis_ladder_protein_{tag}.csv")
