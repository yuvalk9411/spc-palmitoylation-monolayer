import os, re, subprocess
import numpy as np

def read_xvg(path):
    hdr, rows = [], []
    for l in open(path):
        if l.startswith("@ s"):
            hdr.append(l.split('"')[1])
        elif not l.startswith(("#", "@")) and l.strip():
            rows.append([float(x) for x in l.split()])
    return hdr, np.array(rows)

for tag in ("cysp", "cys", "none"):
    OUT = f"sim12_{tag}"
    name = f"{OUT}/eqlong"
    if not os.path.exists(name + ".gro"):
        print(f"\n{tag}: eqlong not finished yet")
        continue
    xvg = name + "_en.xvg"
    if os.path.exists(xvg):
        os.remove(xvg)
    subprocess.run(["gmx", "energy", "-f", name + ".edr", "-o", xvg],
                   input="T-Membrane\nT-Solvent\nPotential\nPres-XX\nPres-YY\nPres-ZZ\n\n", capture_output=True, text=True)
    hdr, A = read_xvg(xvg)
    L = open(name + ".gro").read().splitlines()
    beads, box = int(L[1]), [float(v) for v in L[-1].split()[:3]]
    cnt = {}
    for line in open(f"{OUT}/system.top"):
        t = line.split()
        if len(t) == 2 and t[1].isdigit():
            cnt[t[0]] = cnt.get(t[0], 0) + int(t[1])
    nlip = sum(cnt.get(k, 0) for k in ("DPPC", "POPG", "CHOL"))
    col = lambda n: A[:, hdr.index(n) + 1]
    t = (A[:, 0] - A[0, 0]) / 1000.0
    gam = (box[2] / 2) * (col("Pres-ZZ") - (col("Pres-XX") + col("Pres-YY")) / 2) * 0.1
    print(f"\n=== {tag}: {beads} beads, {nlip} lipids ({nlip // 2} per leaflet), box {box[0]:.2f} x {box[1]:.2f} nm; "
          f"box area / lipids per leaflet = {box[0] * box[1] / (nlip / 2):.3f} nm^2 (protein footprint not subtracted) ===")
    print(f"{'window (ns)':<14}{'T-Memb':>9}{'T-Solv':>9}{'Pot/bead':>12}{'gamma (mN/m)':>16}")
    for a, b in ((10, 20), (20, 30), (30, 40), (40, 50)):
        m = (t >= a) & (t < b + 0.001)
        g = gam[m]
        e = np.std([x.mean() for x in np.array_split(g, 5)], ddof=1) / np.sqrt(5)
        print(f"{a:>4}-{b:<9}{col('T-Membrane')[m].mean():>9.2f}{col('T-Solvent')[m].mean():>9.2f}"
              f"{col('Potential')[m].mean() / beads:>12.4f}{g.mean():>10.1f} +/- {e:.1f}")
    m = t >= 10
    slope = np.polyfit(t[m], col("Potential")[m] / beads, 1)[0]
    print(f"potential energy trend over 10-50 ns: {slope:+.4f} per bead per ns")
