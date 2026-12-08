import glob, os
import numpy as np

def nlip(tag):
    c = 0
    for l in open(f"sim12_{tag}/system.top"):
        t = l.split()
        if len(t) == 2 and t[0] in ("DPPC", "POPG", "CHOL") and t[1].isdigit():
            c += int(t[1])
    return c / 2

for tag in ("cysp", "cys", "none"):
    for p in sorted(glob.glob(f"sim12_{tag}/ladder_r1/s[0-9]_an.xvg")):
        hdr, rows = [], []
        for l in open(p):
            if l.startswith("@ s"):
                hdr.append(l.split('"')[1])
            elif not l.startswith(("#", "@")) and l.strip():
                rows.append([float(x) for x in l.split()])
        A = np.array(rows)
        col = lambda n: A[:, hdr.index(n) + 1]
        apl = col("Box-X") * col("Box-Y") / nlip(tag)
        gam = (col("Box-Z") / 2) * (col("Pres-ZZ") - (col("Pres-XX") + col("Pres-YY")) / 2) * 0.1
        t = (A[:, 0] - A[0, 0]) / 1000.0
        step = os.path.basename(p)[1:-7]
        print(f"\n{tag}, step {step}: area per lipid (nm^2) and tension (mN/m) in 10 ns blocks")
        for k, (a, g) in enumerate(zip(np.array_split(apl, 10), np.array_split(gam, 10))):
            print(f"  {k * 10:3d}-{k * 10 + 10:3d} ns  {a.mean():.4f}   {g.mean():6.1f}")
