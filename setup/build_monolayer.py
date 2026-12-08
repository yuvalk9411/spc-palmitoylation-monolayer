import os, re, subprocess

INSANE = "/home/USER/miniconda3/envs/insane/bin/insane"
ITP = os.path.abspath("m3_lipids/ITPs")
OUT = "build_monolayer"
BOX_X, BOX_Y, BOX_Z0 = 8.0, 8.0, 10.0   # nm, bilayer stage
GAP = 6.0                                # nm vacuum between the two monolayers' tails
APL = 0.6                                # nm^2 per lipid (starting value)
SALT = 0.15                              # M NaCl
NT = 12

os.makedirs(OUT, exist_ok=True)
raw = f"{OUT}/bilayer_raw.gro"
cmd = [INSANE, "-o", raw, "-p", f"{OUT}/insane_unused.top", "-pbc", "rectangular",
       "-x", str(BOX_X), "-y", str(BOX_Y), "-z", str(BOX_Z0), "-a", str(APL),
       "-l", "DPPC:8", "-l", "POPG:2", "-l", "CHOL:1", "-sol", "W", "-salt", str(SALT)]
r = subprocess.run(cmd, capture_output=True, text=True)
if r.returncode != 0 or not os.path.exists(raw):
    raise SystemExit("insane failed:\n" + (r.stdout + r.stderr)[-800:])

# ---- read insane output, group atoms into residues
L = open(raw).read().splitlines()
bx, by, bz = [float(v) for v in L[-1].split()[:3]]
residues, prev = [], None
for l in L[2:-1]:
    key = (l[0:5], l[5:10])
    if key != prev:
        residues.append({"rn": l[5:10].strip(), "atoms": []})
        prev = key
    residues[-1]["atoms"].append([l[10:15].strip(), float(l[20:28]), float(l[28:36]), float(l[36:44])])

# ---- Martini 2 -> Martini 3 naming, and cholesterol 8 -> 9 beads
RENAME = {"NA+": "NA", "CL-": "CL"}
CHOL_OLD = ["ROH", "R1", "R2", "R3", "R4", "R5", "C1", "C2"]
for res in residues:
    if res["rn"] in RENAME:
        res["rn"] = RENAME[res["rn"]]
        for a in res["atoms"]:
            a[0] = res["rn"]
    if res["rn"] == "CHOL":
        names = [a[0] for a in res["atoms"]]
        if names != CHOL_OLD:
            raise SystemExit(f"unexpected CHOL bead order: {names}")
        r5 = res["atoms"][5]
        res["atoms"].insert(6, ["R6", r5[1], r5[2], r5[3]])   # placeholder; R6 is a virtual site

# ---- open the vacuum gap between leaflets
HEAD = {"DPPC": "PO4", "POPG": "PO4", "CHOL": "ROH"}
TAIL = {"DPPC": ["C4A", "C4B"], "POPG": ["C4A", "C4B"], "CHOL": ["C2"]}
zs = [a[3] for res in residues if res["rn"] in HEAD for a in res["atoms"]]
mid = sum(zs) / len(zs)
for res in residues:
    if res["rn"] in HEAD:
        hz = [a[3] for a in res["atoms"] if a[0] == HEAD[res["rn"]]][0]
        res["leaf"] = "upper" if hz > mid else "lower"
        if res["leaf"] == "upper":
            for a in res["atoms"]:
                a[3] += GAP
    else:
        for a in res["atoms"]:
            if a[3] > mid:
                a[3] += GAP
BOX_Z = bz + GAP

heads = {"lower": [], "upper": []}
tails = {"lower": [], "upper": []}
for res in residues:
    if res["rn"] in HEAD:
        for a in res["atoms"]:
            if a[0] == HEAD[res["rn"]]:
                heads[res["leaf"]].append(a[3])
            if a[0] in TAIL[res["rn"]]:
                tails[res["leaf"]].append(a[3])
mean = lambda v: sum(v) / len(v)
print(f"lipids lower/upper leaflet: {len(heads['lower'])} / {len(heads['upper'])}")
print(f"mean head z: lower {mean(heads['lower']):.2f}, upper {mean(heads['upper']):.2f} nm; box z = {BOX_Z:.2f} nm")
print(f"vacuum between tail ends: {min(tails['upper']) - max(tails['lower']):.2f} nm")
print(f"water slab thickness (through periodic boundary): {(BOX_Z - mean(heads['upper'])) + mean(heads['lower']):.2f} nm")

# ---- write coordinates
gro = f"{OUT}/lipid_monolayer_start.gro"
out, n = [], 0
for i, res in enumerate(residues, 1):
    for a in res["atoms"]:
        n += 1
        out.append(f"{i % 100000:5d}{res['rn']:<5s}{a[0]:>5s}{n % 100000:5d}{a[1]:8.3f}{a[2]:8.3f}{a[3]:8.3f}")
with open(gro, "w") as f:
    f.write("DPPC:POPG:CHOL 8:2:1 monolayer, no protein\n")
    f.write(f"{n}\n" + "\n".join(out) + f"\n{bx:10.5f}{by:10.5f}{BOX_Z:10.5f}\n")

# ---- write topology (molecule order read from the coordinates)
mols = []
for res in residues:
    if mols and mols[-1][0] == res["rn"]:
        mols[-1][1] += 1
    else:
        mols.append([res["rn"], 1])
top = f"{OUT}/lipid_monolayer.top"
with open(top, "w") as f:
    for inc in ["martini_v3.0.0.itp", "martini_v3.0.0_ffbonded_v2.itp", "martini_v3.0.0_phospholipids_PC_v2.itp",
                "martini_v3.0.0_phospholipids_PG_v2.itp", "martini_v3.0.0_sterols_v1.itp",
                "martini_v3.0.0_ions_v1.itp", "martini_v3.0.0_solvents_v1.itp"]:
        f.write(f'#include "{ITP}/{inc}"\n')
    f.write("\n[ system ]\nDPPC:POPG:CHOL 8:2:1 monolayer, no protein\n\n[ molecules ]\n")
    for name, cnt in mols:
        f.write(f"{name:<6s} {cnt}\n")
print("\nmolecules:", {m[0]: sum(x[1] for x in mols if x[0] == m[0]) for m in mols})

# ---- minimization settings
with open(f"{OUT}/em.mdp", "w") as f:
    f.write(f"""define = -DFLEXIBLE
include = -I{ITP}
integrator = steep
nsteps = 5000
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
g = subprocess.run(["gmx", "grompp", "-f", f"{OUT}/em.mdp", "-c", gro, "-p", top,
                    "-o", f"{OUT}/em.tpr", "-po", f"{OUT}/em_out.mdp"], capture_output=True, text=True)
print("\n".join((g.stdout + g.stderr).strip().splitlines()[-30:]))
if not os.path.exists(f"{OUT}/em.tpr"):
    raise SystemExit("\ngrompp did not produce em.tpr - paste everything above")

print("\n== minimization (should take seconds to a minute) ==")
m = subprocess.run(["gmx", "mdrun", "-deffnm", f"{OUT}/em", "-ntmpi", "1", "-ntomp", str(NT)],
                   capture_output=True, text=True)
if m.returncode != 0:
    print("\n".join((m.stdout + m.stderr).strip().splitlines()[-20:]))
log = open(f"{OUT}/em.log", errors="replace").read().splitlines()
for l in log:
    if re.search(r"converged|Potential Energy|Maximum force|Norm of force|Steepest Descents", l):
        print(l.strip())
