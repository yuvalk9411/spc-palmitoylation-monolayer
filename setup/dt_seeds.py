import os, re, subprocess
import numpy as np

TAG = "cysp"
OUT = f"sim12_{TAG}"
ITP = os.path.abspath("m3_lipids/ITPs")
D = f"{OUT}/dtseeds"
os.makedirs(D, exist_ok=True)
SEEDS = (11, 22, 33)
SKIP_PS = 1000.0

def mdp(dt, nsteps, seed):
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
gen_vel = yes
gen_temp = 310
gen_seed = {seed}
continuation = no
nstcalcenergy = 50
nstenergy = {int(round(1.0 / dt))}
nstlog = 50000
"""

def read_xvg(path):
    hdr, rows = [], []
    for l in open(path):
        if l.startswith("@ s"):
            hdr.append(l.split('"')[1])
        elif not l.startswith(("#", "@")) and l.strip():
            rows.append([float(x) for x in l.split()])
    return hdr, np.array(rows)

results = {}
for dt in (0.010, 0.020):
    for seed in SEEDS:
        name = f"{D}/dt{int(dt * 1000)}_s{seed}"
        if not os.path.exists(name + ".edr"):
            open(name + ".mdp", "w").write(mdp(dt, int(round(5000 / dt)), seed))
            g = subprocess.run(["gmx", "grompp", "-f", name + ".mdp", "-c", f"{OUT}/eq4.gro", "-p", f"{OUT}/system.top",
                                "-n", f"{OUT}/index.ndx", "-o", name + ".tpr", "-po", name + "_out.mdp"],
                               capture_output=True, text=True)
            if not os.path.exists(name + ".tpr"):
                print("\n".join((g.stdout + g.stderr).strip().splitlines()[-15:]))
                raise SystemExit("grompp failed - paste the lines above")
            print(f"running {dt*1000:.0f} fs, seed {seed}, 5 ns ...", flush=True)
            r = subprocess.run(["gmx", "mdrun", "-deffnm", name, "-ntmpi", "1", "-ntomp", "6"], capture_output=True, text=True)
            if not os.path.exists(name + ".edr"):
                print("\n".join((r.stdout + r.stderr).strip().splitlines()[-20:]))
                raise SystemExit(f"run failed ({dt*1000:.0f} fs, seed {seed}) - paste the lines above")
        names = ["T-Membrane", "T-Solvent", "Potential", "Pres-XX", "Pres-YY", "Pres-ZZ", "Conserved-En."]
        for attempt in (names, names[:-1]):
            if os.path.exists(name + ".xvg"):
                os.remove(name + ".xvg")
            subprocess.run(["gmx", "energy", "-f", name + ".edr", "-o", name + ".xvg"],
                           input="\n".join(attempt) + "\n\n", capture_output=True, text=True)
            if os.path.exists(name + ".xvg"):
                break
        hdr, A = read_xvg(name + ".xvg")
        beads = int(open(f"{OUT}/eq4.gro").read().splitlines()[1])
        Lz = float(open(f"{OUT}/eq4.gro").read().splitlines()[-1].split()[2])
        A = A[A[:, 0] >= SKIP_PS]
        col = lambda n: A[:, [h.lower().replace(" ", "-") for h in hdr].index(n.lower()) + 1]
        res = {"T-Membrane": col("T-Membrane").mean(), "T-Solvent": col("T-Solvent").mean(),
               "Potential/bead": col("Potential").mean() / beads,
               "Pres-XX": col("Pres-XX").mean(), "Pres-YY": col("Pres-YY").mean(), "Pres-ZZ": col("Pres-ZZ").mean()}
        res["gamma (mN/m)"] = (Lz / 2) * (res["Pres-ZZ"] - (res["Pres-XX"] + res["Pres-YY"]) / 2) * 0.1
        if any(h.lower().replace(" ", "-") == "conserved-en." for h in hdr):
            c = col("Conserved-En.")
            res["Conserved drift/bead/ns"] = np.polyfit(A[:, 0] / 1000.0, c, 1)[0] / beads
        results[(dt, seed)] = res

keys = list(next(iter(results.values())).keys())
print(f"\n{'quantity':<26}{'10 fs (mean +/- SEM, 3 seeds)':>34}{'20 fs':>26}{'20 - 10 fs':>20}")
for k in keys:
    v10 = np.array([results[(0.010, s)][k] for s in SEEDS])
    v20 = np.array([results[(0.020, s)][k] for s in SEEDS])
    se10, se20 = v10.std(ddof=1) / np.sqrt(3), v20.std(ddof=1) / np.sqrt(3)
    diff, sed = v20.mean() - v10.mean(), np.sqrt(se10 ** 2 + se20 ** 2)
    print(f"{k:<26}{v10.mean():>20.4f} +/- {se10:6.4f}{v20.mean():>14.4f} +/- {se20:6.4f}{diff:>+12.4f} ({abs(diff)/sed if sed else 0:.1f} SE)")
