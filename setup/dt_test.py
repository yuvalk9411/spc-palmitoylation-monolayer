import os, re, subprocess
import numpy as np

TAG = "cysp"
OUT = f"sim12_{TAG}"
ITP = os.path.abspath("m3_lipids/ITPs")
os.makedirs(f"{OUT}/dttest", exist_ok=True)

def mdp(dt, nsteps):
    return f"""define = -DLIPID_PTM_DIHEDRAL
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
ref_t = 310 310
pcoupl = no
gen_vel = no
continuation = yes
nstcalcenergy = 100
nstenergy = 500
nstlog = 10000
"""

runs = {}
for dt in (0.010, 0.020):
    name = f"{OUT}/dttest/dt{int(dt * 1000)}"
    nsteps = int(2000 / dt)       # 2 ns
    open(name + ".mdp", "w").write(mdp(dt, nsteps))
    g = subprocess.run(["gmx", "grompp", "-f", name + ".mdp", "-c", f"{OUT}/eq4.gro", "-t", f"{OUT}/eq4.cpt",
                        "-p", f"{OUT}/system.top", "-n", f"{OUT}/index.ndx", "-o", name + ".tpr", "-po", name + "_out.mdp"],
                       capture_output=True, text=True)
    if not os.path.exists(name + ".tpr"):
        print("\n".join((g.stdout + g.stderr).strip().splitlines()[-15:]))
        raise SystemExit("grompp failed - paste the lines above")
    print(f"running {dt*1000:.0f} fs for 2 ns ...", flush=True)
    r = subprocess.run(["gmx", "mdrun", "-deffnm", name, "-ntmpi", "1", "-ntomp", "6"], capture_output=True, text=True)
    if not os.path.exists(name + ".gro"):
        print("\n".join((r.stdout + r.stderr).strip().splitlines()[-20:]))
        raise SystemExit(f"{dt*1000:.0f} fs run failed - paste the lines above")
    log = open(name + ".log", errors="replace").read()
    warn = len(re.findall(r"LINCS|SETTLE|Step.*warning|WARNING", log))
    perf = re.search(r"^Performance:\s+([\d.]+)", log, re.M)
    subprocess.run(["gmx", "energy", "-f", name + ".edr", "-o", name + ".xvg"],
                   input="T-Membrane\nT-Solvent\nPotential\nPres-XX\nPres-YY\nPres-ZZ\n\n", capture_output=True, text=True)
    hdr, rows = [], []
    for l in open(name + ".xvg"):
        if l.startswith("@ s"):
            hdr.append(l.split('"')[1])
        elif not l.startswith(("#", "@")) and l.strip():
            rows.append([float(x) for x in l.split()])
    beads = int(open(name + ".gro").read().splitlines()[1])
    runs[dt] = (hdr, np.array(rows), beads, warn, perf.group(1) if perf else "?")

def stat(hdr, A, col, t0=500.0):
    v = A[A[:, 0] >= t0, hdr.index(col) + 1]
    blocks = [b.mean() for b in np.array_split(v, 5)]
    return v.mean(), np.std(blocks, ddof=1) / np.sqrt(5)

print(f"\n{'quantity':<28}{'10 fs':>22}{'20 fs':>22}")
for col in ("T-Membrane", "T-Solvent", "Pres-XX", "Pres-YY", "Pres-ZZ"):
    row = []
    for dt in (0.010, 0.020):
        h, A, n, w, p = runs[dt]
        m, e = stat(h, A, col)
        row.append(f"{m:10.1f} +/- {e:5.1f}")
    print(f"{col:<28}{row[0]:>22}{row[1]:>22}")
row, drift = [], []
for dt in (0.010, 0.020):
    h, A, n, w, p = runs[dt]
    m, e = stat(h, A, "Potential")
    row.append(f"{m / n:10.3f} +/- {e / n:5.3f}")
    slope = np.polyfit(A[:, 0] / 1000.0, A[:, h.index("Potential") + 1], 1)[0]
    drift.append(f"{slope / n:+.3f}")
print(f"{'Potential per bead':<28}{row[0]:>22}{row[1]:>22}")
print(f"{'Potential drift/bead/ns':<28}{drift[0]:>22}{drift[1]:>22}")
print(f"{'log warnings (LINCS etc.)':<28}{runs[0.010][3]:>22}{runs[0.020][3]:>22}")
print(f"{'speed (ns/day)':<28}{runs[0.010][4]:>22}{runs[0.020][4]:>22}")
