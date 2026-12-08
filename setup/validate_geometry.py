import sys, re, math
import numpy as np

itp_path, coord_path = sys.argv[1], sys.argv[2]
ncopies = int(sys.argv[3]) if len(sys.argv) > 3 else 1

def parse_itp(path):
    sec = None
    d = {"atoms": [], "pairs": [], "bonds": [], "angs": [], "dihs": []}
    for line in open(path, errors="replace"):
        s = line.split(";")[0].strip()
        if not s or s.startswith("#"):
            continue
        m = re.match(r"^\[\s*(\w+)\s*\]", s)
        if m:
            sec = m.group(1).lower(); continue
        t = s.split()
        try:
            if sec == "atoms":
                d["atoms"].append((int(t[0]), t[1], int(t[2]), t[3], t[4]))
            elif sec in ("bonds", "constraints"):
                d["bonds"].append((int(t[0]) - 1, int(t[1]) - 1, float(t[3])))
                d["pairs"].append((int(t[0]) - 1, int(t[1]) - 1))
            elif sec == "angles":
                d["angs"].append((int(t[0]) - 1, int(t[1]) - 1, int(t[2]) - 1, int(t[3]), float(t[4])))
            elif sec == "dihedrals" and int(t[4]) in (1, 9):
                d["dihs"].append((int(t[0]) - 1, int(t[1]) - 1, int(t[2]) - 1, int(t[3]) - 1,
                                  float(t[5]), float(t[6]), int(t[7]) if len(t) > 7 else 1))
        except (ValueError, IndexError):
            pass
    return d

def angle(a, b, c):
    v1, v2 = a - b, c - b
    return math.degrees(math.acos(max(-1, min(1, v1 @ v2 / (np.linalg.norm(v1) * np.linalg.norm(v2))))))

def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1n) * b1n, b2 - (b2 @ b1n) * b1n
    return math.degrees(math.atan2(np.cross(b1n, v) @ w, v @ w))

def read_coords(path):
    L = open(path, errors="replace").read().splitlines()
    if path.endswith(".gro"):
        n = int(L[1])
        X = np.array([[float(l[20:28]), float(l[28:36]), float(l[36:44])] for l in L[2:2 + n]])
        return X, np.array([float(v) for v in L[-1].split()[:3]])
    X = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in L if l.startswith(("ATOM", "HETATM"))]) / 10
    return X, None

def unwrap(X, pairs, box):
    if box is None:
        return X
    adj = {}
    for i, j in pairs:
        adj.setdefault(i, []).append(j); adj.setdefault(j, []).append(i)
    Y, seen, stack = X.copy(), {0}, [0]
    while stack:
        i = stack.pop()
        for j in adj.get(i, []):
            if j not in seen:
                d = X[j] - X[i]; d -= box * np.round(d / box)
                Y[j] = Y[i] + d; seen.add(j); stack.append(j)
    return Y

d = parse_itp(itp_path)
atoms = d["atoms"]
N = len(atoms)
Xall, box = read_coords(coord_path)
Xp = Xall[-ncopies * N:]
isbb = lambda i: atoms[i][4] == "BB"
helix = lambda i: 12 <= atoms[i][2] <= 30
lab = lambda i: f"{atoms[i][3]}{atoms[i][2]}:{atoms[i][4]}"

print(f"{itp_path}  |  {coord_path}  |  {ncopies} copies x {N} beads")
for c in range(ncopies):
    X = unwrap(Xp[c * N:(c + 1) * N], d["pairs"], box)
    print(f"\n--- copy {c + 1} ---")
    bd = sorted([(abs(np.linalg.norm(X[i] - X[j]) - L), i, j, L) for i, j, L in d["bonds"]], reverse=True)
    print(f"bonds: mean deviation {np.mean([b[0] for b in bd]):.3f} nm, max {bd[0][0]:.3f} nm ({len(bd)} terms)")
    for dev, i, j, L in bd[:2]:
        print(f"   worst {lab(i)} - {lab(j)}: off by {dev:.3f} nm (target {L})")
    ad = sorted([(abs(angle(X[i], X[j], X[k]) - a0), i, j, k, a0) for i, j, k, f, a0 in d["angs"]], reverse=True)
    ha = [a[0] for a in ad if all(isbb(n) and helix(n) for n in a[1:4])]
    print(f"angles: mean deviation {np.mean([a[0] for a in ad]):.1f} deg, max {ad[0][0]:.1f} deg; "
          f"helix backbone angles mean {np.mean(ha):.1f} deg")
    for dev, i, j, k, a0 in ad[:2]:
        print(f"   worst {lab(j)} (with {lab(i)}, {lab(k)}): off by {dev:.1f} deg (target {a0})")
    E = []
    for i, j, k, l, ps, kf, n in d["dihs"]:
        phi = dihedral(X[i], X[j], X[k], X[l])
        E.append((kf * (1 + math.cos(math.radians(n * phi - ps))), i, j, k, l, phi, n))
    E.sort(reverse=True)
    hb = [e[0] for e in E if all(isbb(n) and helix(n) for n in e[1:5])]
    print(f"dihedrals (energy k(1+cos(n*phi - phi_s)), kJ/mol): total {sum(e[0] for e in E):.0f}, "
          f"mean {np.mean([e[0] for e in E]):.1f}, max {E[0][0]:.0f}; helix backbone mean {np.mean(hb) if hb else float('nan'):.1f} (n={len(hb)})")
    for e, i, j, k, l, phi, n in E[:3]:
        print(f"   highest {lab(j)}-{lab(k)}: {e:.0f} kJ/mol (phi = {phi:.0f} deg, n = {n})")
    for r in (5, 6):
        idx = [i for i, a in enumerate(atoms) if a[2] == r and a[4] in ("C1", "C2", "C3", "C4")]
        if idx:
            print(f"palmitoyl residue {r}: C1-C4 distance {np.linalg.norm(X[idx[0]] - X[idx[-1]]):.2f} nm (at equilibrium 1.37 nm if straight)")
