import os, re, sys, math, random, subprocess, collections
import numpy as np

TAG = sys.argv[1] if len(sys.argv) > 1 else "cysp"
if TAG not in ("cysp", "cys", "none"):
    raise SystemExit("usage: python3 build_system.py cysp|cys|none")

INSANE = "/home/USER/miniconda3/envs/insane/bin/insane"
ITP = os.path.abspath("m3_lipids/ITPs")
BASE, OUT = "base_12x12", f"sim12_{TAG}"
BOX_X = BOX_Y = 12.0
BOX_Z0, GAP, APL, SALT = 10.0, 6.0, 0.6, 0.15
DEPTH = 0.8
UP_POS = [(5.0, 3.0), (5.0, 9.0)]     # helix-center (x, y) of the 2 proteins in the upper leaflet
R_LIP, R_SOL = 0.40, 0.35
SEED = 2026
NT_OMP = 6
random.seed(SEED)
os.makedirs(BASE, exist_ok=True)
os.makedirs(OUT, exist_ok=True)

HEAD = {"DPPC": "PO4", "POPG": "PO4", "CHOL": "ROH"}
CHARGE = {"POPG": -1, "NA": 1, "CL": -1}
cen = lambda pts: tuple(sum(p[i] for p in pts) / len(pts) for i in range(3))
sub = lambda u, v: tuple(a - b for a, b in zip(u, v))
add = lambda u, v: tuple(a + b for a, b in zip(u, v))
dot = lambda u, v: sum(a * b for a, b in zip(u, v))
scl = lambda k, u: tuple(k * a for a in u)
norm = lambda u: math.sqrt(dot(u, u))
unit = lambda u: scl(1 / norm(u), u)
cross = lambda u, v: (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])
mean = lambda x: sum(x) / len(x)
perp_unit = lambda d, v: unit(sub(d, scl(dot(d, v), v)))

def read_gro(path):
    L = open(path).read().splitlines()
    box = [float(v) for v in L[-1].split()[:3]]
    res, prev = [], None
    for l in L[2:-1]:
        key = (l[0:5], l[5:10])
        if key != prev:
            res.append({"rn": l[5:10].strip(), "atoms": []})
            prev = key
        res[-1]["atoms"].append([l[10:15].strip(), float(l[20:28]), float(l[28:36]), float(l[36:44])])
    return res, box

def write_gro(path, title, residues, box):
    out, n = [], 0
    for i, r in enumerate(residues, 1):
        for a in r["atoms"]:
            n += 1
            out.append(f"{i % 100000:5d}{r['rn']:<5s}{a[0]:>5s}{n % 100000:5d}{a[1]:8.3f}{a[2]:8.3f}{a[3]:8.3f}")
    with open(path, "w") as f:
        f.write(title + "\n" + f"{n}\n" + "\n".join(out) + f"\n{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")

def read_pdb(path):
    return [{"name": l[12:16].strip(), "rn": l[17:21].strip(), "res": int(l[22:26]),
             "p": (float(l[30:38]) / 10, float(l[38:46]) / 10, float(l[46:54]) / 10)}
            for l in open(path, errors="replace") if l.startswith(("ATOM", "HETATM"))]

def itp_info(path):
    sec, atoms, name = None, [], None
    for line in open(path, errors="replace"):
        s = line.split(";")[0].strip()
        if not s or s.startswith("#"):
            continue
        m = re.match(r"^\[\s*(\w+)\s*\]", s)
        if m:
            sec = m.group(1).lower(); continue
        t = s.split()
        if sec == "moleculetype" and name is None:
            name = t[0]
        elif sec == "atoms" and len(t) >= 5:
            atoms.append((int(t[2]), t[3], t[4]))
    return name, atoms

# ---------------- base lipid monolayer (cached; shared by all three systems)
base = f"{BASE}/base.gro"
if not os.path.exists(base):
    raw = f"{BASE}/bilayer_raw.gro"
    cmd = [INSANE, "-o", raw, "-p", f"{BASE}/insane_unused.top", "-pbc", "rectangular",
           "-x", str(BOX_X), "-y", str(BOX_Y), "-z", str(BOX_Z0), "-a", str(APL),
           "-l", "DPPC:8", "-l", "POPG:2", "-l", "CHOL:1", "-sol", "W", "-salt", str(SALT)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0 or not os.path.exists(raw):
        raise SystemExit("insane failed:\n" + (r.stdout + r.stderr)[-800:])
    res, box = read_gro(raw)
    CHOL_OLD = ["ROH", "R1", "R2", "R3", "R4", "R5", "C1", "C2"]
    for rr in res:
        if rr["rn"] in ("NA+", "CL-"):
            rr["rn"] = rr["rn"][:2]
            for a in rr["atoms"]:
                a[0] = rr["rn"]
        if rr["rn"] == "CHOL":
            if [a[0] for a in rr["atoms"]] != CHOL_OLD:
                raise SystemExit("unexpected CHOL bead order")
            r5 = rr["atoms"][5]
            rr["atoms"].insert(6, ["R6", r5[1], r5[2], r5[3]])
    hz = lambda rr: next(a[3] for a in rr["atoms"] if a[0] == HEAD[rr["rn"]])
    mid = mean([hz(rr) for rr in res if rr["rn"] in HEAD])
    for rr in res:
        if rr["rn"] in HEAD:
            if hz(rr) > mid:
                for a in rr["atoms"]:
                    a[3] += GAP
        else:
            for a in rr["atoms"]:
                if a[3] > mid:
                    a[3] += GAP
    write_gro(base, "base monolayer 12x12, no protein", res, [box[0], box[1], box[2] + GAP])
    print(f"built base system {base}")
else:
    print(f"using cached {base}")

res, box = read_gro(base)
BX, BY, BZ = box
lip = [r for r in res if r["rn"] in HEAD]
hz = lambda rr: next(a[3] for a in rr["atoms"] if a[0] == HEAD[rr["rn"]])
mid = mean([hz(r) for r in lip])
for r in lip:
    r["leaf"] = "upper" if hz(r) > mid else "lower"
pz = lambda leaf, names: [a[3] for r in lip if r["leaf"] == leaf and r["rn"] in ("DPPC", "POPG")
                          for a in r["atoms"] if a[0] in names]
z_up, z_lo = mean(pz("upper", ["PO4"])), mean(pz("lower", ["PO4"]))
zt_up = mean(pz("upper", ["C4A", "C4B"]))
zmid = (z_up + z_lo) / 2
print(f"box {BX:.1f} x {BY:.1f} x {BZ:.1f} nm; PO4 plane upper {z_up:.2f}, lower {z_lo:.2f}; upper tail-end plane {zt_up:.2f}")
print("base lipids per leaflet:", dict(sorted(collections.Counter((r["leaf"], r["rn"]) for r in lip).items())))

removed = collections.Counter()
prot_res, mname, nprot = [], None, 0
if TAG != "none":
    ref = read_pdb("proteins/cysp/cysp_CG.pdb")
    bbr = {a["res"]: a["p"] for a in ref if a["name"] == "BB"}
    hel = [bbr[i] for i in range(9, 35)]
    c = cen(hel)
    cov = [[sum((p[i] - c[i]) * (p[j] - c[j]) for p in hel) for j in range(3)] for i in range(3)]
    v = (1.0, 0.7, 0.3)
    for _ in range(300):
        v = unit(tuple(sum(cov[i][j] * v[j] for j in range(3)) for i in range(3)))
    if dot(sub(bbr[34], bbr[9]), v) < 0:
        v = scl(-1, v)
    tails = [a["p"] for a in ref if a["res"] in (5, 6) and a["name"] in ("C1", "C2", "C3", "C4")]
    chg = [a["p"] for a in ref if a["res"] in (11, 12) and a["name"] == "SC2"]
    p_dir, q_dir = perp_unit(sub(cen(tails), c), v), perp_unit(sub(cen(chg), c), v)
    cosang = dot(p_dir, q_dir)
    print(f"\nhelix length (residues 9-34): {dot(sub(bbr[34], bbr[9]), v):.2f} nm")
    print(f"palmitoyl direction vs Lys11/Arg12 direction: cos = {cosang:+.2f}"
          + ("  -> opposite faces" if cosang < -0.3 else "  -> NOT clearly opposite; tell me before trusting this orientation"))
    e1, e2 = v, p_dir
    e3 = cross(e1, e2)
    t1, t2 = (1.0, 0.0, 0.0), (0.0, 0.0, -1.0)
    t3 = cross(t1, t2)
    def rot(x):
        d = sub(x, c)
        return add(add(scl(dot(e1, d), t1), scl(dot(e2, d), t2)), scl(dot(e3, d), t3))
    def place(x, ox, oy, lower):
        r = rot(x)
        u = (ox + r[0], oy + r[1], z_up - DEPTH + r[2])
        return (BX - u[0], u[1], 2 * zmid - u[2]) if lower else u     # lower = proper 180-degree rotation about y

    pdb = read_pdb(f"proteins/{TAG}/{TAG}_CG.pdb")
    mname, iatoms = itp_info(f"proteins/{TAG}/molecule_0.itp")
    if [a["name"] for a in pdb] != [a[2] for a in iatoms]:
        raise SystemExit("bead names in the CG pdb do not match the topology order - paste this message")
    if TAG == "cys":
        d = max(norm(sub(a["p"], bbr[a["res"]])) for a in pdb if a["name"] == "BB" and a["res"] not in (5, 6))
        print(f"max backbone-bead difference between cys and cysp inputs (outside residues 5,6): {d:.3f} nm")
    coords = [[place(a["p"], ox, oy, lw) for a in pdb] for lw in (False, True) for (ox, oy) in UP_POS]
    nprot = len(coords)
    allp = [p for cc in coords for p in cc]
    xs, ys = [p[0] for p in allp], [p[1] for p in allp]
    print(f"protein beads span x {min(xs):.2f} to {max(xs):.2f}, y {min(ys):.2f} to {max(ys):.2f} nm (box {BX:.0f} x {BY:.0f})")
    if min(xs) < 0.05 or max(xs) > BX - 0.05 or min(ys) < 0.05 or max(ys) > BY - 0.05:
        raise SystemExit("a protein crosses the box edge - paste this message and I will move the placement")
    zs = [p[2] for p in coords[0]]
    low = [z for z in zs if z < zt_up - 0.1]
    print(f"protein z range (one upper copy): {min(zs):.2f} to {max(zs):.2f}; PO4 plane {z_up:.2f}, tail-end plane {zt_up:.2f}")
    print(f"beads beyond the lipid tail-end plane: {len(low)}" + (f" (lowest {zt_up - min(zs):.2f} nm beyond)" if low else ""))
    print(f"beads more than 1.2 nm above the PO4 plane: {sum(1 for z in zs if z > z_up + 1.2)}")

    P = np.array(allp)
    def near(r, thr):
        A = np.array([[a[1], a[2], a[3]] for a in r["atoms"]])
        d = A[:, None, :] - P[None, :, :]
        d[:, :, 0] -= BX * np.round(d[:, :, 0] / BX)
        d[:, :, 1] -= BY * np.round(d[:, :, 1] / BY)
        return bool((np.einsum("ijk,ijk->ij", d, d) < thr * thr).any())

    keep = []
    for r in res:
        if near(r, R_LIP if r["rn"] in HEAD else R_SOL):
            removed[(r.get("leaf", "-"), r["rn"])] += 1
        else:
            keep.append(r)
    res = keep
    q = sum(CHARGE.get(r["rn"], 0) for r in res) + 3 * nprot
    ion = "NA" if q > 0 else "CL"
    pool = [r for r in res if r["rn"] == ion]
    if len(pool) < abs(q):
        raise SystemExit(f"cannot neutralize: need to remove {abs(q)} {ion} but only {len(pool)} present - paste this")
    for r in random.sample(pool, abs(q)):
        res.remove(r)
        removed[("-", ion + " (neutralize)")] += 1
    print("removed:", dict(sorted(removed.items())))
    for cc in coords:
        k = 0
        for resnr in sorted({a[0] for a in iatoms}):
            rn = next(a[1] for a in iatoms if a[0] == resnr)
            ats = []
            while k < len(iatoms) and iatoms[k][0] == resnr:
                ats.append([iatoms[k][2], *cc[k]])
                k += 1
            prot_res.append({"rn": rn, "atoms": ats})

q_final = sum(CHARGE.get(r["rn"], 0) for r in res) + 3 * nprot
cnt1 = collections.Counter((r["leaf"], r["rn"]) for r in res if r["rn"] in HEAD)
print("lipids per leaflet after insertion:", dict(sorted(cnt1.items())))
print("proteins in system:", nprot, "| system charge:", q_final,
      "| ions:", dict(collections.Counter(r["rn"] for r in res if r["rn"] in ("NA", "CL"))),
      "| water beads:", sum(1 for r in res if r["rn"] == "W"))

start = f"{OUT}/start.gro"
write_gro(start, f"DPPC:POPG:CHOL 8:2:1 monolayer, protein={TAG}", res + prot_res, [BX, BY, BZ])
mols = []
for r in res:
    if mols and mols[-1][0] == r["rn"]:
        mols[-1][1] += 1
    else:
        mols.append([r["rn"], 1])
top = f"{OUT}/system.top"
with open(top, "w") as f:
    for inc in ["martini_v3.0.0.itp", "martini_v3.0.0_ffbonded_v2.itp", "martini_v3.0.0_phospholipids_PC_v2.itp",
                "martini_v3.0.0_phospholipids_PG_v2.itp", "martini_v3.0.0_sterols_v1.itp",
                "martini_v3.0.0_ions_v1.itp", "martini_v3.0.0_solvents_v1.itp"]:
        f.write(f'#include "{ITP}/{inc}"\n')
    if TAG != "none":
        f.write(f'#include "{os.path.abspath("proteins/" + TAG + "/molecule_0.itp")}"\n')
    f.write(f"\n[ system ]\nDPPC:POPG:CHOL 8:2:1 monolayer, protein={TAG}\n\n[ molecules ]\n")
    for n, k in mols:
        f.write(f"{n:<10s} {k}\n")
    if TAG != "none":
        f.write(f"{mname:<10s} {nprot}\n")

with open(f"{OUT}/em.mdp", "w") as f:
    f.write(f"""define = -DFLEXIBLE{' -DLIPID_PTM_DIHEDRAL' if TAG == 'cysp' else ''}
include = -I{ITP}
integrator = steep
nsteps = 10000
emtol = 100
emstep = 0.001
cutoff-scheme = Verlet
nstlist = 20
pbc = xyz
coulombtype = reaction-field
rcoulomb = 1.1
epsilon_r = 15
epsilon_rf = 0
vdwtype = cutoff
vdw-modifier = potential-shift-verlet
rvdw = 1.1
""")

print("\n== grompp ==")
g = subprocess.run(["gmx", "grompp", "-f", f"{OUT}/em.mdp", "-c", start, "-p", top, "-o", f"{OUT}/em.tpr",
                    "-po", f"{OUT}/em_out.mdp"], capture_output=True, text=True)
print("\n".join((g.stdout + g.stderr).strip().splitlines()[-25:]))
if not os.path.exists(f"{OUT}/em.tpr"):
    raise SystemExit("grompp did not produce em.tpr - paste everything above")
print("\n== minimization ==")
m = subprocess.run(["gmx", "mdrun", "-deffnm", f"{OUT}/em", "-ntmpi", "1", "-ntomp", str(NT_OMP)],
                   capture_output=True, text=True)
if m.returncode != 0:
    print("\n".join((m.stdout + m.stderr).strip().splitlines()[-20:]))
for l in open(f"{OUT}/em.log", errors="replace").read().splitlines():
    if re.search(r"converged|Potential Energy|Maximum force|Norm of force|Steepest Descents", l):
        print(l.strip())

gv = subprocess.run("gmx --version | grep -i 'GROMACS version'", shell=True, capture_output=True, text=True).stdout.strip()
gh = subprocess.run(["git", "-C", "m3_lipids", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
with open("PROJECT_LOG.md", "a") as f:
    f.write(f"""
## build_system.py {TAG} (12 x 12 nm)
- {nprot} SP-C ({TAG}), 2 per monolayer; base lipids cached in {BASE}/base.gro; random seed {SEED}
- helix axis along x, {DEPTH} nm below PO4 plane, palmitoyl roll toward lipid tails; overlap cutoffs {R_LIP}/{R_SOL} nm (minimum image)
- minimization: define -DFLEXIBLE -DLIPID_PTM_DIHEDRAL; files in {OUT}/
- software: {gv}; m3_lipids commit {gh}; vermouth 0.15.0
""")
