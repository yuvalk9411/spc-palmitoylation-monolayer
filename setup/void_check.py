import os, re, glob
import numpy as np
from scipy.spatial import cKDTree

HEAD = {"DPPC": "PO4", "POPG": "PO4", "CHOL": "ROH"}
G, THR = 0.25, 1.0

def nprot_n(tag):
    npr = 0
    for l in open(f"sim12_{tag}/system.top"):
        t = l.split()
        if len(t) == 2 and t[0] == "molecule_0":
            npr = int(t[1])
    n, sec = 0, None
    if npr:
        for line in open(f"proteins/{tag}/molecule_0.itp", errors="replace"):
            s = line.split(";")[0].strip()
            m = re.match(r"^\[\s*(\w+)\s*\]", s)
            if m:
                sec = m.group(1).lower(); continue
            if sec == "atoms" and s and not s.startswith("#"):
                n += 1
    return npr, n

def run(tag, path, label):
    npr, N = nprot_n(tag)
    L = open(path).read().splitlines()
    n = int(L[1])
    box = np.array([float(x) for x in L[-1].split()[:3]])
    pos = np.array([[float(l[20:28]), float(l[28:36]), float(l[36:44])] for l in L[2:2 + n]])
    heads = np.array([i for i, l in enumerate(L[2:2 + n]) if l[5:10].strip() in HEAD and l[10:15].strip() == HEAD[l[5:10].strip()]])
    H = pos[heads]
    mid = H[:, 2].mean()
    P = pos[n - npr * N:] if npr else np.zeros((0, 3))
    print(f"\n=== {tag}, {label}: {len(H)} headgroups, {npr} proteins; area per leaflet {box[0] * box[1]:.0f} nm^2 ===")
    xs = (np.arange(int(round(box[0] / G))) + 0.5) * G
    ys = (np.arange(int(round(box[1] / G))) + 0.5) * G
    grid = np.array([(x, y) for x in xs for y in ys])
    for name, up in (("upper", True), ("lower", False)):
        h = H[(H[:, 2] > mid) == up][:, :2]
        prot = np.zeros((0, 2))
        for c in range(npr):
            cp = P[c * N:(c + 1) * N]
            if (cp[:, 2].mean() > mid) == up:
                prot = np.vstack([prot, cp[:, :2]])
        pts = np.vstack([h, prot]) % box[:2]
        d, _ = cKDTree(pts, boxsize=box[:2]).query(grid)
        i = int(np.argmax(d))
        near = ""
        if len(prot):
            dp, _ = cKDTree(prot % box[:2], boxsize=box[:2]).query(grid[i])
            near = f", {dp:.2f} nm from the nearest protein bead"
        area = (d > THR).sum() * G * G
        print(f"  {name}: largest empty circle radius {d[i]:.2f} nm at ({grid[i][0]:.1f}, {grid[i][1]:.1f}){near}; area farther than {THR} nm from any bead: {area:.2f} nm^2")

for tag in ("none", "cysp", "cys"):
    run(tag, f"sim12_{tag}/start.gro", "built")
    run(tag, f"sim12_{tag}/eqlong.gro", "50 ns")
    last = sorted(glob.glob(f"sim12_{tag}/ladder_r1/s[0-9].gro"))
    if last:
        run(tag, last[-1], f"ladder step {os.path.basename(last[-1])[1:-4]}")
