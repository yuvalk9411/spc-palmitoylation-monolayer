import numpy as np
from collections import deque

HEAD = {"DPPC": "PO4", "POPG": "PO4", "CHOL": "ROH"}
OTHER = {"W", "NA", "CL"}
NB = 12                       # 1 nm cells
PROT_MARGIN = 1.0             # nm

def analyse(path, label):
    L = open(path).read().splitlines()
    n = int(L[1])
    box = [float(x) for x in L[-1].split()[:3]]
    heads, prot = [], []
    for l in L[2:2 + n]:
        rn, an = l[5:10].strip(), l[10:15].strip()
        p = (float(l[20:28]), float(l[28:36]), float(l[36:44]))
        if rn in HEAD and an == HEAD[rn]:
            heads.append(p)
        elif rn not in HEAD and rn not in OTHER:
            prot.append(p)
    H, P = np.array(heads), np.array(prot) if prot else np.zeros((0, 3))
    mid = H[:, 2].mean()
    print(f"\n=== {label}: {len(H)} headgroup beads, {len(P)} protein beads ===")
    for name, up in (("upper", True), ("lower", False)):
        h = H[(H[:, 2] > mid) == up]
        p = P[(P[:, 2] > mid) == up] if len(P) else P
        ix = np.floor(h[:, 0] / box[0] * NB).astype(int) % NB
        iy = np.floor(h[:, 1] / box[1] * NB).astype(int) % NB
        cnt = np.zeros((NB, NB), int)
        for a, b in zip(ix, iy):
            cnt[a, b] += 1
        near = np.zeros((NB, NB), bool)
        cx = (np.arange(NB) + 0.5) * box[0] / NB
        cy = (np.arange(NB) + 0.5) * box[1] / NB
        for a in range(NB):
            for b in range(NB):
                if len(p):
                    dx = np.abs(p[:, 0] - cx[a]); dx = np.minimum(dx, box[0] - dx)
                    dy = np.abs(p[:, 1] - cy[b]); dy = np.minimum(dy, box[1] - dy)
                    near[a, b] = (np.hypot(dx, dy) < PROT_MARGIN).any()
        empty = (cnt == 0) & ~near
        seen = np.zeros((NB, NB), bool)
        best = 0
        for a in range(NB):
            for b in range(NB):
                if empty[a, b] and not seen[a, b]:
                    q, size = deque([(a, b)]), 0
                    seen[a, b] = True
                    while q:
                        i, j = q.popleft(); size += 1
                        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                            k, m = (i + di) % NB, (j + dj) % NB
                            if empty[k, m] and not seen[k, m]:
                                seen[k, m] = True; q.append((k, m))
                    best = max(best, size)
        print(f"{name} monolayer: {len(h)} headgroups; mean {len(h) / NB ** 2:.2f} per 1 nm cell; "
              f"empty cells away from protein: {int(empty.sum())}; largest empty patch: {best} cells (1 cell = 1 nm^2)")
        print("   x ->  (digits = headgroups per cell, P = protein within 1 nm and no lipid, . = empty, protein-free)")
        for b in range(NB - 1, -1, -1):
            row = ""
            for a in range(NB):
                if cnt[a, b] == 0:
                    row += "P" if near[a, b] else "."
                else:
                    row += str(min(cnt[a, b], 9))
            print(f"   y{b:2d} {row}")

for tag in ("cysp", "cys", "none"):
    for label, rel in (("built", "start.gro"), ("50 ns", "eqlong.gro")):
        analyse(f"sim12_{tag}/{rel}", f"{tag}, {label}")
