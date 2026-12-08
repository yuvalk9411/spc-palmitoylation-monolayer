import os, sys, re, subprocess
import numpy as np

TAG = sys.argv[1]
REP = int(sys.argv[2])
TEST = len(sys.argv) > 3 and sys.argv[3] == "test"
OUT = f"sim12_{TAG}"
ITP = os.path.abspath("m3_lipids/ITPs")
define = "-DLIPID_PTM_DIHEDRAL" if TAG == "cysp" else ""
LADDER = [30, 20, 10, 0, 10, 20, 30, 40]
PN = 0.4
STEP_NS = 100
FRAME_PS = {1: 30000, 2: 40000, 3: 50000}
D = f"{OUT}/ladder_r{REP}" + ("_test" if TEST else "")
os.makedirs(D, exist_ok=True)

def mdp(first, pl, nsteps, seed):
    return f"""define = {define}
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

start = f"{D}/start.gro"
if not os.path.exists(start):
    r = subprocess.run(["gmx", "trjconv", "-f", f"{OUT}/eqlong.xtc", "-s", f"{OUT}/eqlong.tpr",
                        "-dump", str(FRAME_PS[REP]), "-o", start], input="0\n", capture_output=True, text=True)
    if not os.path.exists(start):
        print("\n".join((r.stdout + r.stderr).strip().splitlines()[-15:]))
        raise SystemExit("could not extract the starting frame - paste the lines above")

prev_gro, prev_cpt = start, None
for k, g in enumerate(LADDER, 1):
    name = f"{D}/s{k}"
    pl = PN - g / 0.8
    nsteps = 100000 if TEST else int(STEP_NS * 1000 / 0.010)
    seed = 1000 * REP + k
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
            raise SystemExit(f"grompp failed at step {k} - paste the lines above")
        cmd = ["gmx", "mdrun", "-deffnm", name, "-ntmpi", "1", "-ntomp", "6"]
        print(f"{TAG} rep {REP} step {k}: target {g} mN/m (P_L {pl:.1f} bar), {nsteps * 0.010 / 1000:.0f} ns", flush=True)
    with open(name + "_run.out", "a") as f:
        subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    if not os.path.exists(name + ".gro"):
        raise SystemExit(f"{TAG} rep {REP} step {k} stopped before finishing - rerun to resume")
    prev_gro, prev_cpt = name + ".gro", name + ".cpt"
    if TEST:
        break

if TEST:
    name = f"{D}/s1"
    subprocess.run(["gmx", "energy", "-f", name + ".edr", "-o", name + ".xvg"],
                   input="Box-X\nBox-Y\nBox-Z\nPres-XX\nPres-YY\nPres-ZZ\nT-Membrane\nT-Solvent\n\n", capture_output=True, text=True)
    hdr, rows = [], []
    for l in open(name + ".xvg"):
        if l.startswith("@ s"):
            hdr.append(l.split('"')[1])
        elif not l.startswith(("#", "@")) and l.strip():
            rows.append([float(x) for x in l.split()])
    A = np.array(rows)
    col = lambda n: A[:, hdr.index(n) + 1]
    last = A[:, 0] >= A[-1, 0] - 500
    lz = col("Box-Z")[last].mean()
    gam = (lz / 2) * (col("Pres-ZZ") - (col("Pres-XX") + col("Pres-YY")) / 2) * 0.1
    print(f"\n== 1 ns test, {TAG}, target 30 mN/m (P_L {PN - 30 / 0.8:.1f} bar) ==")
    print(f"box x,y at start: {col('Box-X')[0]:.3f} x {col('Box-Y')[0]:.3f} nm; last 0.5 ns: {col('Box-X')[last].mean():.3f} x {col('Box-Y')[last].mean():.3f} nm")
    print(f"box z (should not change): start {col('Box-Z')[0]:.3f}, last {lz:.3f} nm")
    print(f"mean P_L over last 0.5 ns: {((col('Pres-XX') + col('Pres-YY')) / 2)[last].mean():.1f} bar; P_N: {col('Pres-ZZ')[last].mean():.1f} bar")
    print(f"surface tension per interface, last 0.5 ns: {gam[last].mean():.1f} mN/m (first 0.5 ns: {gam[A[:, 0] <= 500].mean():.1f})")
    print(f"temperatures: membrane {col('T-Membrane')[last].mean():.1f} K, solvent {col('T-Solvent')[last].mean():.1f} K")
    perf = [l.strip() for l in open(name + ".log", errors="replace") if l.startswith("Performance:")]
    print(perf[0] if perf else "no performance line")
