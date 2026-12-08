import glob, math, os, shutil

GRO = "spc_monolayer/validation/model11_cysp_name_test/grompp_test/model11_minimize.gro"
L = open(GRO).read().splitlines()
n = int(L[1])
atoms = [{"res": int(l[0:5]), "rn": l[5:10].strip(), "an": l[10:15].strip(),
          "p": (float(l[20:28]), float(l[28:36]), float(l[36:44]))} for l in L[2:2 + n]]

dot = lambda u, v: sum(i * j for i, j in zip(u, v))
sub = lambda u, v: tuple(i - j for i, j in zip(u, v))
norm = lambda u: math.sqrt(dot(u, u))
cen = lambda pts: tuple(sum(p[i] for p in pts) / len(pts) for i in range(3))

def axis(points, direction_hint):
    c = cen(points)
    cov = [[sum((p[i] - c[i]) * (p[j] - c[j]) for p in points) for j in range(3)] for i in range(3)]
    v = (1.0, 0.7, 0.3)
    for _ in range(300):
        w = tuple(sum(cov[i][j] * v[j] for j in range(3)) for i in range(3))
        k = norm(w); v = tuple(x / k for x in w)
    if dot(direction_hint, v) < 0:
        v = tuple(-x for x in v)
    return c, v

bb = {a["res"]: a["p"] for a in atoms if a["an"] == "BB"}
c_all, v_all = axis([bb[r] for r in sorted(bb)], sub(bb[35], bb[1]))
hel = [bb[r] for r in range(9, 35)]
c, v = axis(hel, sub(bb[34], bb[9]))

ang = lambda u, w: math.degrees(math.acos(max(-1, min(1, dot(u, w) / (norm(u) * norm(w))))))
proj = lambda p: dot(sub(p, bb[9]), v)           # nm along helix axis, 0 = BB of residue 9

print("== helix (residues 9-34) ==")
print(f"axis N->C: ({v[0]:+.2f}, {v[1]:+.2f}, {v[2]:+.2f})  angle to the old whole-chain axis: {ang(v, v_all):.0f} deg")
print(f"length along axis, residue 9 to 34 backbone beads: {proj(bb[34]):.2f} nm  ({proj(bb[34])/25:.3f} nm per residue)")
rms = math.sqrt(sum(norm(tuple(sub(p, c)[i] - dot(sub(p, c), v) * v[i] for i in range(3))) ** 2 for p in hel) / len(hel))
print(f"rms distance of helix backbone beads from the axis: {rms:.2f} nm")

print("\n== position along helix axis (nm; 0 = residue 9 backbone, negative = beyond the N-terminal end of the helix) ==")
for r in range(1, 9):
    print(f"backbone residue {r}: {proj(bb[r]):+.2f}")
for a in atoms:
    if a["an"] == "SC2" and a["res"] in (2, 11, 12):
        d = sub(a["p"], bb[9])
        print(f"{a['rn']} {a['res']} charged bead: along {proj(a['p']):+.2f}, off-axis "
              f"{norm(tuple(d[i] - dot(d, v) * v[i] for i in range(3))):.2f}")

print("\n== palmitoyl tails (backbone bead -> C4 end) ==")
for r in (5, 6):
    c4 = [a["p"] for a in atoms if a["res"] == r and a["an"] == "C4"][0]
    t = sub(c4, bb[r])
    print(f"residue {r}: length {norm(t):.2f} nm, angle to helix N->C axis {ang(t, v):.0f} deg, tip along axis {proj(c4):+.2f}")

print("\n== non-palmitoylated protein: tools and files ==")
print("martinize2 on PATH:", shutil.which("martinize2") or "no")
for p in glob.glob("/home/USER/miniconda3/envs/*/bin/martinize2"):
    print("martinize2 found:", p)
for pat in ("**/1spf*", "**/1SPF*"):
    for p in glob.glob(os.path.join("spc_monolayer", pat), recursive=True)[:8]:
        models = sum(1 for l in open(p, errors="replace") if l.startswith("MODEL"))
        print(f"{p}  (MODEL records: {models})")
