import os, shutil, subprocess
import numpy as np

LZ_NEW = 30.0
FRAME_PS = {1: 30000, 2: 40000, 3: 50000}
SYSTEMS = ["cyspnd", "cys", "none"]
LIP = ("DPPC", "POPG")

for tag in SYSTEMS:
    SRC, OUT = f"sim12_{tag}", f"sim30_{tag}"
    os.makedirs(OUT, exist_ok=True)
    for f in ("system.top", "index.ndx"):
        shutil.copy(f"{SRC}/{f}", f"{OUT}/{f}")
    for rep, ps in FRAME_PS.items():
        raw = f"{OUT}/rep{rep}_raw.gro"
        if not os.path.exists(raw):
            r = subprocess.run(["gmx", "trjconv", "-f", f"{SRC}/eqlong.xtc", "-s", f"{SRC}/eqlong.tpr",
                                "-dump", str(ps), "-o", raw], input="0\n", capture_output=True, text=True)
            if not os.path.exists(raw):
                print("\n".join((r.stdout + r.stderr).strip().splitlines()[-10:]))
                raise SystemExit(f"could not extract the {ps} ps frame for {tag}")
        L = open(raw).read().splitlines()
        n = int(L[1]); atoms = L[2:2 + n]
        bx, by, bz = [float(v) for v in L[2 + n].split()[:3]]
        names = [(l[5:10].strip(), l[10:15].strip()) for l in atoms]
        z = np.array([float(l[36:44]) for l in atoms]) % bz
        po4 = [i for i, (r_, a) in enumerate(names) if r_ in LIP and a == "PO4"]
        tail = [i for i, (r_, a) in enumerate(names) if r_ in LIP and a in ("C4A", "C4B")]
        mid = z[po4].mean()
        zt = z[tail]
        z_lo, z_up = zt[zt <= mid].mean(), zt[zt > mid].mean()
        cut = (z_lo + z_up) / 2
        solid = [i for i, (r_, a) in enumerate(names) if r_ not in ("W", "NA", "CL")]
        nearest = np.abs(z[solid] - cut).min()
        if nearest < 1.5:
            raise SystemExit(f"{tag} rep {rep}: a lipid/protein bead is only {nearest:.2f} nm from the cut - paste this")
        dz = LZ_NEW - bz
        newz = np.where(z > cut, z + dz, z)
        out = [L[0], str(n)] + [l[:36] + f"{zz:8.3f}" + l[44:] for l, zz in zip(atoms, newz)]
        out.append(f"{bx:10.5f}{by:10.5f}{LZ_NEW:10.5f}")
        open(f"{OUT}/rep{rep}_start.gro", "w").write("\n".join(out) + "\n")
        print(f"{tag} rep {rep}: {n} beads; tail-end to tail-end vacuum {z_up - z_lo:.2f} -> {z_up - z_lo + dz:.2f} nm; "
              f"nearest lipid/protein bead to the cut {nearest:.2f} nm; box {bx:.2f} x {by:.2f} x {LZ_NEW:.1f}")
