import os, re, sys, math, subprocess, collections
import numpy as np

TAG = sys.argv[1] if len(sys.argv) > 1 else "cysp"
OUT = f"sim12_{TAG}"
ITP = os.path.abspath("m3_lipids/ITPs")
HEAD = {"DPPC": "PO4", "POPG": "PO4", "CHOL": "ROH"}
TEMP, SEED, NT = 310, 2026, 6
STAGES = [("eq1", 0.002, 5000), ("eq2", 0.005, 10000), ("eq3", 0.010, 50000), ("eq4", 0.010, 500000)]

def read_gro(path):
    L = open(path).read().splitlines()
    n = int(L[1])
    rows = [(int(l[0:5]), l[5:10].strip(), l[10:15].strip()) for l in L[2:2 + n]]
    X = np.array([[float(l[20:28]), float(l[28:36]), float(l[36:44])] for l in L[2:2 + n]])
    return rows, X, np.array([float(v) for v in L[-1].split()[:3]])

# ---- index file: Membrane (lipids + protein) and Solvent (water + ions)
rows0, X0, box0 = read_gro(f"{OUT}/em2.gro")
mem = [i + 1 for i, r in enumerate(rows0) if r[1] not in ("W", "NA", "CL")]
sol = [i + 1 for i, r in enumerate(rows0) if r[1] in ("W", "NA", "CL")]
with open(f"{OUT}/index.ndx", "w") as f:
    for name, idx in (("Membrane", mem), ("Solvent", sol)):
        f.write(f"[ {name} ]\n")
        for k in range(0, len(idx), 15):
            f.write(" ".join(str(i) for i in idx[k:k + 15]) + "\n")
print(f"index groups: Membrane {len(mem)} beads, Solvent {len(sol)} beads")

def mdp(dt, nsteps, first):
    return f"""define = {'-DLIPID_PTM_DIHEDRAL' if TAG == 'cysp' else ''}
include = -I{ITP}
integrator = md
dt = {dt}
nsteps = {nsteps}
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
tcoupl = v-rescale
tc-grps = Membrane Solvent
tau_t = 1.0 1.0
ref_t = {TEMP} {TEMP}
pcoupl = no
gen_vel = {'yes' if first else 'no'}
gen_temp = {TEMP}
gen_seed = {SEED}
continuation = {'no' if first else 'yes'}
nstcalcenergy = 100
nstenergy = 1000
nstlog = 5000
nstxout-compressed = 5000
"""

prev = f"{OUT}/em2.gro"
for k, (name, dt, nsteps) in enumerate(STAGES):
    open(f"{OUT}/{name}.mdp", "w").write(mdp(dt, nsteps, k == 0))
    g = subprocess.run(["gmx", "grompp", "-f", f"{OUT}/{name}.mdp", "-c", prev, "-p", f"{OUT}/system.top",
                        "-n", f"{OUT}/index.ndx", "-o", f"{OUT}/{name}.tpr", "-po", f"{OUT}/{name}_out.mdp"],
                       capture_output=True, text=True)
    if not os.path.exists(f"{OUT}/{name}.tpr"):
        print("\n".join((g.stdout + g.stderr).strip().splitlines()[-20:]))
        raise SystemExit(f"grompp failed at {name} - paste the lines above")
    print(f"{name}: dt {dt*1000:.0f} fs, {nsteps*dt:.0f} ps ... running", flush=True)
    r = subprocess.run(["gmx", "mdrun", "-deffnm", f"{OUT}/{name}", "-ntmpi", "1", "-ntomp", str(NT)],
                       capture_output=True, text=True)
    if not os.path.exists(f"{OUT}/{name}.gro"):
        print("\n".join((r.stdout + r.stderr).strip().splitlines()[-25:]))
        raise SystemExit(f"mdrun failed at {name} - paste the lines above")
    perf = [l.strip() for l in open(f"{OUT}/{name}.log", errors="replace") if l.startswith("Performance:")]
    print(f"   done. {perf[0] if perf else ''}", flush=True)
    prev = f"{OUT}/{name}.gro"

# ---- energies, temperature, pressure
sel = "T-Membrane\nT-Solvent\nPotential\nPres-XX\nPres-YY\nPres-ZZ\n\n"
subprocess.run(["gmx", "energy", "-f", f"{OUT}/eq4.edr", "-o", f"{OUT}/eq4_energy.xvg"],
               input=sel, capture_output=True, text=True)
rows, hdr = [], []
if os.path.exists(f"{OUT}/eq4_energy.xvg"):
    for l in open(f"{OUT}/eq4_energy.xvg"):
        if l.startswith("@ s"):
            hdr.append(l.split('"')[1])
        elif not l.startswith(("#", "@")) and l.strip():
            rows.append([float(x) for x in l.split()])
rowsE, XE, boxE = read_gro(f"{OUT}/eq4.gro")
if rows and hdr:
    cols = {n: i + 1 for i, n in enumerate(hdr)}
    t0, t1 = rows[0][0], rows[-1][0]
    first = [r for r in rows if r[0] <= (t0 + t1) / 2]
    second = [r for r in rows if r[0] > (t0 + t1) / 2]
    av = lambda sub, n: sum(r[cols[n]] for r in sub) / len(sub)
    print(f"\n== last stage ({t0:.0f} to {t1:.0f} ps) ==")
    for n in ("T-Membrane", "T-Solvent"):
        if n in cols:
            print(f"{n}: {av(second, n):.1f} K")
    if "Potential" in cols:
        print(f"potential energy: first half {av(first, 'Potential'):.0f}, second half {av(second, 'Potential'):.0f} kJ/mol "
              f"(change {av(second, 'Potential') - av(first, 'Potential'):+.0f}, per bead {(av(second, 'Potential') - av(first, 'Potential'))/len(rowsE):+.3f})")
    if all(n in cols for n in ("Pres-XX", "Pres-YY", "Pres-ZZ")):
        pxx, pyy, pzz = (av(second, n) for n in ("Pres-XX", "Pres-YY", "Pres-ZZ"))
        print(f"pressure components (bar): xx {pxx:.0f}, yy {pyy:.0f}, zz {pzz:.0f}; "
              f"surface tension per interface (noisy, first look only): {(boxE[2]/2)*(pzz-(pxx+pyy)/2)*0.1:.1f} mN/m")
else:
    print("could not read energy file - paste this message")

# ---- lipid flips and protein report
mi = lambda v, box: v - box * np.round(v / box)
def lipid_dz(rows_, X_, box):
    res = collections.OrderedDict()
    for (n, rn, an), p in zip(rows_, X_):
        res.setdefault((n, rn), {})[an] = p[2]
    head = {"DPPC": "PO4", "POPG": "PO4", "CHOL": "ROH"}
    tail = {"DPPC": "C4A", "POPG": "C4A", "CHOL": "C2"}
    return [mi(np.array([a[tail[rn]] - a[head[rn]]]), np.array([box[2]]))[0] for (n, rn), a in res.items() if rn in head]
d0, d1 = lipid_dz(rows0, X0, box0), lipid_dz(rowsE, XE, boxE)
print(f"\n== lipids ==\nchecked {len(d0)}; head-to-tail direction flipped: {sum(1 for a, b in zip(d0, d1) if a * b < 0)}")

mol = collections.Counter()
for l in open(f"{OUT}/system.top"):
    t = l.split()
    if len(t) == 2 and t[0] == "molecule_0":
        mol["n"] = int(t[1])
nprot = mol["n"]
if nprot:
    sec, patoms = None, []
    for line in open(f"proteins/{TAG}/molecule_0.itp", errors="replace"):
        s = line.split(";")[0].strip()
        if not s or s.startswith("#"):
            continue
        m = re.match(r"^\[\s*(\w+)\s*\]", s)
        if m:
            sec = m.group(1).lower(); continue
        t = s.split()
        if sec == "atoms" and len(t) >= 5:
            patoms.append((t[3], int(t[2]), t[4], float(t[6]) if len(t) > 6 else 0.0))
    N = len(patoms)
    bb = [i for i, a in enumerate(patoms) if a[2] == "BB" and 9 <= a[1] <= 34]
    chg = [i for i, a in enumerate(patoms) if abs(a[3]) > 0.5 and a[0] != "CYSP"]
    c4 = [i for i, a in enumerate(patoms) if a[0] == "CYSP" and a[2] == "C4"]

    def kabsch(P, Q):
        P = P - P.mean(0); Q = Q - Q.mean(0)
        U, S, Vt = np.linalg.svd(P.T @ Q)
        R = U @ np.diag([1, 1, np.sign(np.linalg.det(U @ Vt))]) @ Vt
        return math.sqrt(((P @ R - Q) ** 2).sum() / len(P))

    zE = np.array([p[2] for r, p in zip(rowsE, XE) if r[1] in ("DPPC", "POPG") and r[2] == "PO4"])
    mid = zE.mean()
    po4 = {"upper": zE[zE > mid].mean(), "lower": zE[zE <= mid].mean()}
    tails = collections.defaultdict(list)
    for r, p in zip(rowsE, XE):
        if r[1] == "DPPC" and r[2] in ("C4A", "C4B"):
            tails["upper" if p[2] > mid else "lower"].append(p[2])
    print("\n== proteins (depth = nm into the lipid tails, measured from the mean PO4 plane of that leaflet) ==")
    for leaf in ("upper", "lower"):
        print(f"DPPC tail-end depth, {leaf} leaflet: {abs(np.mean(tails[leaf]) - po4[leaf]):.2f} nm")
    P0, PE = X0[-nprot * N:], XE[-nprot * N:]
    for c in range(nprot):
        A = P0[c * N:(c + 1) * N]; B = PE[c * N:(c + 1) * N]
        A = A[0] + mi(A - A[0], box0); B = B[0] + mi(B - B[0], boxE)
        leaf = "upper" if B[bb][:, 2].mean() > mid else "lower"
        sgn = 1 if leaf == "upper" else -1
        depth = lambda idx: sgn * (po4[leaf] - B[idx][:, 2].mean())
        pts = B[bb] - B[bb].mean(0)
        w, V = np.linalg.eigh(pts.T @ pts)
        ax = V[:, -1]
        tilt = math.degrees(math.asin(min(1, abs(ax[2]))))
        line = (f"copy {c + 1} ({leaf}): helix center depth {depth(bb):+.2f}, tilt from the film plane {tilt:.0f} deg, "
                f"charged beads depth {depth(chg):+.2f}")
        if c4:
            line += f", palmitoyl C4 depth {depth(c4):+.2f}"
        line += f", helix backbone RMSD vs start {kabsch(B[bb], A[bb]):.2f} nm"
        print(line)
