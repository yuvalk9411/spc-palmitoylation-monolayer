import os, re, sys, math, subprocess, collections
import numpy as np

TAG = sys.argv[1] if len(sys.argv) > 1 else "cysp"
ATOM = int(sys.argv[2]) if len(sys.argv) > 2 else 0
OUT = f"sim12_{TAG}"
HEAD = {"DPPC": "PO4", "POPG": "PO4", "CHOL": "ROH"}
CHARGE = {"POPG": -1, "NA": 1, "CL": -1}

def read_gro(path):
    L = open(path).read().splitlines()
    n = int(L[1])
    rows = [(int(l[0:5]), l[5:10].strip(), l[10:15].strip(), float(l[20:28]), float(l[28:36]), float(l[36:44])) for l in L[2:2 + n]]
    X = np.array([[r[3], r[4], r[5]] for r in rows])
    return rows, X, np.array([float(v) for v in L[-1].split()[:3]])

def read_molecules(top):
    out, on = [], False
    for l in open(top):
        s = l.split(";")[0].strip()
        if s.startswith("["):
            on = "molecules" in s.lower(); continue
        if on and s and not s.startswith("#"):
            t = s.split(); out.append((t[0], int(t[1])))
    return out

def parse_itp(path):
    sec, atoms, angs = None, [], []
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
                atoms.append((t[3], int(t[2]), t[4]))
            elif sec == "angles":
                angs.append((int(t[0]) - 1, int(t[1]) - 1, int(t[2]) - 1, int(t[3]), float(t[4]), float(t[5])))
        except (ValueError, IndexError):
            pass
    return atoms, angs

mols = read_molecules(f"{OUT}/system.top")
cnt = collections.Counter()
for n, k in mols:
    cnt[n] += k
nprot = cnt.get("molecule_0", 0)
itp = f"proteins/{TAG}/molecule_0.itp" if TAG != "none" else None
patoms, pangs = parse_itp(itp) if itp else ([], [])
N = len(patoms)

def identify(path, atom):
    rows, X, box = read_gro(path)
    r = rows[atom - 1]
    inprot = nprot and atom > len(rows) - nprot * N
    d = X - X[atom - 1]; d -= box * np.round(d / box)
    dist = np.sqrt((d * d).sum(1)); dist[atom - 1] = 1e9
    print(f"atom {atom} in {os.path.basename(path)}: residue {r[0]} {r[1]}, bead {r[2]}, at ({r[3]:.2f}, {r[4]:.2f}, {r[5]:.2f}) nm; "
          f"{'PROTEIN' if inprot else 'not protein'}")
    for j in np.argsort(dist)[:6]:
        rr = rows[j]
        print(f"     neighbor: {rr[1]} {rr[0]} {rr[2]}  distance {dist[j]:.3f} nm")

def mindist_protein(X, box, rows):
    P, O = X[-nprot * N:], X[:-nprot * N]
    best, who = 1e9, None
    for c in range(0, len(O), 2000):
        d = O[c:c + 2000, None, :] - P[None, :, :]
        d -= box * np.round(d / box)
        dd = np.sqrt((d * d).sum(-1))
        m = dd.min()
        if m < best:
            best = m; i = np.unravel_index(dd.argmin(), dd.shape); who = rows[c + i[0]]
    return best, who

print("== system report from start.gro / system.top ==")
print("molecules in topology:", dict(cnt))
rows, X, box = read_gro(f"{OUT}/start.gro")
print(f"box {box[0]:.1f} x {box[1]:.1f} x {box[2]:.1f} nm, {len(rows)} beads")
heads = {}
for r in rows:
    if r[1] in HEAD and r[2] == HEAD[r[1]]:
        heads.setdefault(r[0], []).append(r[5])
zs = [v[0] for v in heads.values()]
mid = sum(zs) / len(zs)
leaf = collections.Counter()
for r in rows:
    if r[1] in HEAD and r[2] == HEAD[r[1]]:
        leaf[("upper" if r[5] > mid else "lower", r[1])] += 1
print("lipids per leaflet:", dict(sorted(leaf.items())))
q = sum(CHARGE.get(n, 0) * k for n, k in cnt.items()) + 3 * nprot
print(f"net charge: {q} (lipids and ions as counted, plus +3 per protein)")
if nprot:
    P = X[-nprot * N:]
    print(f"protein beads: z from {P[:,2].min():.2f} to {P[:,2].max():.2f} nm; mean PO4 z upper/lower {np.mean([r[5] for r in rows if r[1] in ('DPPC','POPG') and r[2]=='PO4' and r[5]>mid]):.2f} / "
          f"{np.mean([r[5] for r in rows if r[1] in ('DPPC','POPG') and r[2]=='PO4' and r[5]<=mid]):.2f}")
    b, w = mindist_protein(X, box, rows)
    print(f"closest non-protein bead to the protein at the start: {b:.3f} nm ({w[1]} {w[0]} {w[2]})")

print("\n== worst-force atom from the first minimization ==")
if ATOM:
    identify(f"{OUT}/em.gro", ATOM)
else:
    print("(no atom number given)")

print("\n== continuing the minimization (up to 20000 more steps) ==")
mdp = open(f"{OUT}/em.mdp").read()
mdp = re.sub(r"nsteps\s*=\s*\d+", "nsteps = 20000", mdp)
open(f"{OUT}/em2.mdp", "w").write(mdp)
g = subprocess.run(["gmx", "grompp", "-f", f"{OUT}/em2.mdp", "-c", f"{OUT}/em.gro", "-p", f"{OUT}/system.top",
                    "-o", f"{OUT}/em2.tpr", "-po", f"{OUT}/em2_out.mdp"], capture_output=True, text=True)
if not os.path.exists(f"{OUT}/em2.tpr"):
    print("\n".join((g.stdout + g.stderr).strip().splitlines()[-15:]))
    raise SystemExit("grompp failed - paste the lines above")
subprocess.run(["gmx", "mdrun", "-deffnm", f"{OUT}/em2", "-ntmpi", "1", "-ntomp", "6"], capture_output=True, text=True)
worst = None
for l in open(f"{OUT}/em2.log", errors="replace").read().splitlines():
    if re.search(r"converged|Potential Energy|Maximum force|Norm of force|Steepest Descents", l):
        print(l.strip())
    m = re.search(r"Maximum force\s*=\s*\S+\s+on atom (\d+)", l)
    if m:
        worst = int(m.group(1))
if worst:
    print()
    identify(f"{OUT}/em2.gro", worst)

if nprot:
    print("\n== protein angle terms as ENERGY (kJ/mol), final structure ==")
    rows2, X2, box2 = read_gro(f"{OUT}/em2.gro")
    P2 = X2[-nprot * N:]
    mi = lambda v: v - box2 * np.round(v / box2)
    for c in range(nprot):
        Y = P2[c * N:(c + 1) * N]
        E = []
        for i, j, k, f, th0, kf in pangs:
            if f not in (2, 10):
                continue
            v1, v2 = mi(Y[i] - Y[j]), mi(Y[k] - Y[j])
            cs = float(v1 @ v2 / (np.linalg.norm(v1) * np.linalg.norm(v2)))
            e = 0.5 * kf * (cs - math.cos(math.radians(th0))) ** 2
            if f == 10:
                e /= max(1 - cs * cs, 1e-6)
            E.append((e, j))
        E.sort(reverse=True)
        top = ", ".join(f"{patoms[j][0]}{patoms[j][1]}:{patoms[j][2]} {e:.1f}" for e, j in E[:3])
        print(f"copy {c + 1}: total {sum(e for e, _ in E):.0f} over {len(E)} terms; highest: {top}")
