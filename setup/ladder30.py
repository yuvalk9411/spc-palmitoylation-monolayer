import os, sys, re, subprocess

TAG, REP = sys.argv[1], int(sys.argv[2])
TEST = len(sys.argv) > 3 and sys.argv[3] == "test"
OUT = f"sim30_{TAG}"
ITP = os.path.abspath("m3_lipids/ITPs")
LADDER = [30, 20, 10, 0, 10, 20, 30, 40]
PN = 0.4
D = f"{OUT}/ladder_r{REP}" + ("_test" if TEST else "")
os.makedirs(D, exist_ok=True)
start = f"{OUT}/rep{REP}_start.gro"
LZ = float(open(start).read().splitlines()[-1].split()[2])

def mdp(first, pl, nsteps, seed):
    return f"""define =
include = -I{ITP}
integrator = md
dt = 0.010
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
pcoupl = c-rescale
pcoupltype = semiisotropic
tau_p = 4.0
ref_p = {pl:.2f} 1.0
compressibility = 5e-5 0
gen_vel = {'yes' if first else 'no'}
gen_temp = 310
gen_seed = {seed}
continuation = {'no' if first else 'yes'}
nstcalcenergy = 100
nstenergy = 1000
nstlog = 100000
nstxout-compressed = 10000
"""

prev_gro, prev_cpt = start, None
for k, g in enumerate(LADDER, 1):
    name = f"{D}/s{k}"
    pl = PN - g / (0.05 * LZ)
    nsteps = 100000 if TEST else 10_000_000
    seed = 10000 + 1000 * REP + k
    if os.path.exists(name + ".gro"):
        prev_gro, prev_cpt = name + ".gro", name + ".cpt"
        continue
    if os.path.exists(name + ".cpt") and os.path.exists(name + ".tpr"):
        cmd = ["gmx", "mdrun", "-deffnm", name, "-cpi", name + ".cpt", "-ntmpi", "1", "-ntomp", "6"]
        print(f"{TAG} rep {REP} step {k}: resuming", flush=True)
    else:
        open(name + ".mdp", "w").write(mdp(k == 1, pl, nsteps, seed))
        args = ["gmx", "grompp", "-f", name + ".mdp", "-c", prev_gro, "-p", f"{OUT}/system.top",
                "-n", f"{OUT}/index.ndx", "-o", name + ".tpr", "-po", name + "_out.mdp"]
        if prev_cpt:
            args += ["-t", prev_cpt]
        g_ = subprocess.run(args, capture_output=True, text=True)
        if not os.path.exists(name + ".tpr"):
            print("\n".join((g_.stdout + g_.stderr).strip().splitlines()[-20:]))
            raise SystemExit(f"grompp failed at step {k}")
        cmd = ["gmx", "mdrun", "-deffnm", name, "-ntmpi", "1", "-ntomp", "6"]
        print(f"{TAG} rep {REP} step {k}: target {g} mN/m (P_L {pl:.1f} bar), box height {LZ:.0f} nm", flush=True)
    with open(name + "_run.out", "a") as f:
        subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    if not os.path.exists(name + ".gro"):
        raise SystemExit(f"{TAG} rep {REP} step {k} stopped before finishing - rerun to resume")
    prev_gro, prev_cpt = name + ".gro", name + ".cpt"
    if TEST:
        break
if TEST:
    perf = [l.strip() for l in open(f"{D}/s1.log", errors="replace") if l.startswith("Performance:")]
    print(perf[0] if perf else "no performance line")
    print("box after 1 ns:", open(f"{D}/s1.gro").read().splitlines()[-1].strip())
