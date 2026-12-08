import os, re, math
import numpy as np

AA = "spc_monolayer/validation/model11_cysp_name_test/model11_normalized.pdb"

def parse_itp(path):
    sec = None
    d = {"atoms": [], "bonds": [], "cons": [], "angs": [], "dihs": []}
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
                d["atoms"].append((int(t[0]), t[1], int(t[2]), t[3], t[4], float(t[6]) if len(t) > 6 else 0.0))
            elif sec == "bonds":
                d["bonds"].append((int(t[0]), int(t[1]), int(t[2]), float(t[3]), float(t[4])))
            elif sec == "constraints":
                d["cons"].append((int(t[0]), int(t[1]), int(t[2]), float(t[3])))
            elif sec == "angles":
                d["angs"].append((int(t[0]), int(t[1]), int(t[2]), int(t[3]), float(t[4]), float(t[5])))
            elif sec == "dihedrals":
                d["dihs"].append((int(t[0]), int(t[1]), int(t[2]), int(t[3]), int(t[4]), float(t[5]), float(t[6])))
        except (ValueError, IndexError):
            pass
    return d

def read_pdb(path):
    out = []
    for l in open(path, errors="replace"):
        if l.startswith(("ATOM", "HETATM")):
            out.append({"name": l[12:16].strip(), "res": int(l[22:26]),
                        "p": np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]) / 10})
    return out

def kabsch_rmsd(P, Q):
    P = P - P.mean(0); Q = Q - Q.mean(0)
    U, S, Vt = np.linalg.svd(P.T @ Q)
    d = np.sign(np.linalg.det(U @ Vt))
    R = U @ np.diag([1, 1, d]) @ Vt
    return math.sqrt(((P @ R - Q) ** 2).sum() / len(P))

def angle(a, b, c):
    v1, v2 = a - b, c - b
    return math.degrees(math.acos(max(-1, min(1, v1 @ v2 / (np.linalg.norm(v1) * np.linalg.norm(v2))))))

def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1n) * b1n, b2 - (b2 @ b1n) * b1n
    return math.degrees(math.atan2(np.cross(b1n, v) @ w, v @ w))

wrap = lambda x: (x + 180) % 360 - 180

# all-atom backbone centroid per residue
aa = {}
for l in open(AA, errors="replace"):
    if l.startswith("ATOM") and l[12:16].strip() in ("N", "CA", "C", "O"):
        aa.setdefault(int(l[22:26]), []).append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
aa_bb = {r: np.mean(v, axis=0) / 10 for r, v in aa.items() if len(v) == 4}

for tag in ("cysp", "cys"):
    print(f"\n================ {tag} ================")
    itp = parse_itp(f"proteins/{tag}/molecule_0.itp")
    pdb = read_pdb(f"proteins/{tag}/{tag}_CG.pdb")
    atoms = itp["atoms"]
    print(f"beads in topology {len(atoms)}, in CG pdb {len(pdb)}, net charge {sum(a[5] for a in atoms):+.1f}")
    if len(atoms) != len(pdb) or any(a[4] != p["name"] for a, p in zip(atoms, pdb)):
        print("MISMATCH between topology and pdb bead order - stop and paste this"); continue
    X = np.array([p["p"] for p in pdb])

    # 1. mapping versus all-atom backbone
    bbi = [i for i, a in enumerate(atoms) if a[4] == "BB"]
    res = [atoms[i][2] for i in bbi]
    for lo, hi, label in ((1, 35, "all residues"), (9, 34, "helix 9-34")):
        sel = [(X[i], aa_bb[r]) for i, r in zip(bbi, res) if lo <= r <= hi and r in aa_bb]
        P = np.array([s[0] for s in sel]); Q = np.array([s[1] for s in sel])
        print(f"BB bead vs all-atom backbone centroid, {label}: RMSD {kabsch_rmsd(P, Q):.3f} nm ({len(sel)} residues)")

    # 2. connectivity
    parent = list(range(len(atoms) + 1))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for i, j, *_ in itp["bonds"] + itp["cons"]:
        parent[find(i)] = find(j)
    comps = len({find(a[0]) for a in atoms})
    print(f"connected components via bonds/constraints: {comps} (should be 1)")

    # 3. bonds
    dev = []
    for i, j, f, L, k in itp["bonds"]:
        dev.append((abs(np.linalg.norm(X[i-1] - X[j-1]) - L), i, j, L))
    for i, j, f, L in itp["cons"]:
        dev.append((abs(np.linalg.norm(X[i-1] - X[j-1]) - L), i, j, L))
    dev.sort(reverse=True)
    print(f"bond/constraint length deviation: mean {np.mean([d[0] for d in dev]):.3f} nm, max {dev[0][0]:.3f} nm over {len(dev)} terms")
    for d, i, j, L in dev[:3]:
        print(f"   worst: beads {i}-{j} ({atoms[i-1][3]}{atoms[i-1][2]} {atoms[i-1][4]} - {atoms[j-1][3]}{atoms[j-1][2]} {atoms[j-1][4]}): off by {d:.3f} nm (target {L})")

    # 4. angles
    ad = []
    for i, j, k, f, a0, kf in itp["angs"]:
        ad.append((abs(angle(X[i-1], X[j-1], X[k-1]) - a0), i, j, k, a0, f))
    ad.sort(reverse=True)
    helix_a = [x[0] for x in ad if all(atoms[n-1][4] == "BB" and 12 <= atoms[n-1][2] <= 30 for n in x[1:4])]
    print(f"angle deviation (deg): mean {np.mean([x[0] for x in ad]):.1f}, max {ad[0][0]:.1f} over {len(ad)} terms; "
          f"helix backbone angles: mean {np.mean(helix_a):.1f} (n={len(helix_a)})")
    for d, i, j, k, a0, f in ad[:3]:
        print(f"   worst: beads {i}-{j}-{k} ({atoms[j-1][3]}{atoms[j-1][2]} {atoms[j-1][4]}): off by {d:.1f} deg (target {a0}, funct {f})")

    # 5. dihedrals (periodic, funct 1/9)
    dd, hd = [], []
    for i, j, k, l, f, p0, kf in itp["dihs"]:
        if f not in (1, 9):
            continue
        dev = abs(wrap(dihedral(X[i-1], X[j-1], X[k-1], X[l-1]) - p0))
        dd.append((dev, i, j, k, l, p0))
        if all(atoms[n-1][4] == "BB" and 12 <= atoms[n-1][2] <= 30 for n in (i, j, k, l)):
            hd.append(dev)
    if dd:
        dd.sort(reverse=True)
        print(f"dihedral deviation (deg): mean {np.mean([x[0] for x in dd]):.0f}, max {dd[0][0]:.0f} over {len(dd)} terms; "
              f"helix backbone dihedrals: mean {np.mean(hd) if hd else float('nan'):.0f} (n={len(hd)})")
        for dev, i, j, k, l, p0 in dd[:3]:
            print(f"   worst: beads {i}-{j}-{k}-{l} ({atoms[j-1][3]}{atoms[j-1][2]}): off by {dev:.0f} deg (target {p0})")

    # 6. palmitoyl tails
    for r in (5, 6):
        idx = [i for i, a in enumerate(atoms) if a[2] == r and a[4] in ("C1", "C2", "C3", "C4")]
        if idx:
            print(f"residue {r} palmitoyl: C1-C4 end-to-end {np.linalg.norm(X[idx[0]] - X[idx[-1]]):.2f} nm "
                  f"(sum of bonds 1.37 nm if fully straight)")

print("\n================ palmitoyl block in the lipidation force field file ================")
ff = open("spc_monolayer/lipidation_parameters/force_fields/martini3001/lipidated_cysteines.ff", errors="replace").read().splitlines()
k = next((i for i, l in enumerate(ff) if "PALMITO" in l.upper()), None)
print("\n".join(l.rstrip() for l in ff[k:k + 70]) if k is not None else "no PALMITO section found")
