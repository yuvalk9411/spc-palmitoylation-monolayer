import os, re, glob
import numpy as np
import MDAnalysis as mda
from scipy.spatial import cKDTree

G, THR, FOOT = 0.25, 1.0, 0.4
LADDER = [30, 20, 10, 0, 10, 20, 30, 40]

def prot_info(tag):
    npr = 0
    for l in open(f"sim12_{tag}/system.top"):
        t = l.split()
        if len(t) == 2 and t[0] == "molecule_0":
            npr = int(t[1])
    N, sec = 0, None
    if npr:
        for line in open(f"proteins/{tag}/molecule_0.itp", errors="replace"):
            s = line.split(";")[0].strip()
            m = re.match(r"^\[\s*(\w+)\s*\]", s)
            if m:
                sec = m.group(1).lower(); continue
            if sec == "atoms" and s and not s.startswith("#"):
                N += 1
    return npr, N

print(f"{'system':<6}{'step':>5}{'nominal':>8}{'frames':>7}{'box area':>10}{'void radius (nm)':>22}{'void area (nm2)':>17}{'protein foot (nm2)':>20}{'area/lipid incl':>17}{'excl protein':>14}")
for tag in ("cysp", "cys", "none"):
    npr, N = prot_info(tag)
    for gro in sorted(glob.glob(f"sim12_{tag}/ladder_r1/s[0-9].gro")):
        k = int(os.path.basename(gro)[1:-4])
        xtc = gro.replace(".gro", ".xtc")
        if not os.path.exists(xtc):
            continue
        u = mda.Universe(gro, xtc)
        nm = u.atoms.names
        hidx = np.where((nm == "PO4") | (nm == "ROH"))[0]
        R, V, F, AL, AE, BA = [], [], [], [], [], []
        for ts in u.trajectory[500::10]:
            box = ts.dimensions[:3] / 10.0
            P = u.atoms.positions / 10.0
            H = P[hidx]
            prot = P[len(P) - npr * N:] if npr else np.zeros((0, 3))
            gx = (np.arange(int(round(box[0] / G))) + 0.5) * G
            gy = (np.arange(int(round(box[1] / G))) + 0.5) * G
            grid = np.array(np.meshgrid(gx, gy)).reshape(2, -1).T
            for up in (True, False):
                h = H[(H[:, 2] > box[2] / 2) == up][:, :2] % box[:2]
                pp = np.zeros((0, 2))
                for c in range(npr):
                    cp = prot[c * N:(c + 1) * N]
                    if (cp[:, 2].mean() > box[2] / 2) == up:
                        pp = np.vstack([pp, cp[:, :2] % box[:2]])
                pts = np.vstack([h, pp])
                d, _ = cKDTree(pts, boxsize=box[:2]).query(grid)
                foot = 0.0
                if len(pp):
                    dp, _ = cKDTree(pp, boxsize=box[:2]).query(grid)
                    foot = (dp < FOOT).sum() * G * G
                area = box[0] * box[1]
                R.append(d.max()); V.append((d > THR).sum() * G * G); F.append(foot)
                AL.append(area / len(h)); AE.append((area - foot) / len(h)); BA.append(area)
        print(f"{tag:<6}{k:>5}{LADDER[k - 1]:>8}{len(R) // 2:>7}{np.mean(BA):>10.1f}{np.mean(R):>12.2f} (max {np.max(R):.2f}){np.mean(V):>11.2f}{np.mean(F):>20.1f}{np.mean(AL):>17.3f}{np.mean(AE):>14.3f}")
