import math

GRO = "spc_monolayer/validation/model11_cysp_name_test/grompp_test/model11_minimize.gro"
ITP = "spc_monolayer/molecule_0.itp"

L = open(GRO).read().splitlines()
n = int(L[1])
atoms = []
for l in L[2:2 + n]:
    atoms.append({"res": int(l[0:5]), "rn": l[5:10].strip(), "an": l[10:15].strip(),
                  "x": float(l[20:28]), "y": float(l[28:36]), "z": float(l[36:44])})

# charges from the itp, same atom order
sec, charges = None, []
for line in open(ITP, errors="replace"):
    s = line.split(";")[0].strip()
    if s.startswith("["):
        sec = s.strip("[] ").lower()
        continue
    if sec == "atoms" and s:
        t = s.split()
        if len(t) >= 7:
            charges.append(float(t[6]))
for a, q in zip(atoms, charges):
    a["q"] = q

def vec(a): return (a["x"], a["y"], a["z"])
def sub(u, v): return tuple(i - j for i, j in zip(u, v))
def dot(u, v): return sum(i * j for i, j in zip(u, v))
def norm(u): return math.sqrt(dot(u, u))
def cen(pts): return tuple(sum(p[i] for p in pts) / len(pts) for i in range(3))

bb = [a for a in atoms if a["an"] == "BB"]
c = cen([vec(a) for a in bb])
cov = [[sum((vec(a)[i] - c[i]) * (vec(a)[j] - c[j]) for a in bb) for j in range(3)] for i in range(3)]
v = (1.0, 0.7, 0.3)
for _ in range(200):
    w = tuple(sum(cov[i][j] * v[j] for j in range(3)) for i in range(3))
    nw = norm(w); v = tuple(x / nw for x in w)
if dot(sub(vec(bb[-1]), vec(bb[0])), v) < 0:     # axis points N-terminus -> C-terminus
    v = tuple(-x for x in v)

proj = [dot(sub(vec(a), c), v) for a in bb]
length = max(proj) - min(proj)
print(f"residues: {len(bb)}  beads: {len(atoms)}  net charge: {sum(charges):+.1f}")
print("sequence (3-letter): " + " ".join(a['rn'] for a in bb))
print(f"\nbackbone axis (N->C): ({v[0]:+.2f}, {v[1]:+.2f}, {v[2]:+.2f})")
print(f"backbone length along axis: {length:.2f} nm")

# fraction along the axis: 0 = N-terminal end, 1 = C-terminal end
lo, hi = min(proj), max(proj)
frac = lambda a: (dot(sub(vec(a), c), v) - lo) / (hi - lo)

print("\n== charged beads (position along helix, 0 = N end, 1 = C end) ==")
for a in atoms:
    if abs(a.get("q", 0)) > 0.01:
        print(f"residue {a['res']:2d} {a['rn']:5s} {a['an']:4s} charge {a['q']:+.1f}  at {frac(a):.2f}")

print("\n== palmitoyl tails (CYSP beads C1-C4) ==")
tails = [a for a in atoms if a["rn"].startswith("CYSP") and a["an"].startswith("C") and a["an"] != "CYSP"]
for res in sorted({a["res"] for a in tails}):
    t = [a for a in tails if a["res"] == res]
    ends = [a for a in t if a["an"] == "C4"]
    cc = cen([vec(a) for a in t])
    d = sub(cc, c)
    along = dot(d, v)
    perp = tuple(d[i] - along * v[i] for i in range(3))
    print(f"residue {res}: tail centroid at {frac(t[0]):.2f} along helix, {norm(perp):.2f} nm off-axis,"
          f" tail end to backbone-bead distance {norm(sub(vec(ends[0]), vec([a for a in bb if a['res']==res][0]))):.2f} nm")
tc = cen([vec(a) for a in tails])
d = sub(tc, c); along = dot(d, v)
perp = tuple(d[i] - along * v[i] for i in range(3))
print(f"\nmean palmitoyl direction, perpendicular to axis: ({perp[0]/norm(perp):+.2f}, {perp[1]/norm(perp):+.2f}, {perp[2]/norm(perp):+.2f})")
print(f"extent of all beads (nm): x {max(a['x'] for a in atoms)-min(a['x'] for a in atoms):.1f}, "
      f"y {max(a['y'] for a in atoms)-min(a['y'] for a in atoms):.1f}, z {max(a['z'] for a in atoms)-min(a['z'] for a in atoms):.1f}")
