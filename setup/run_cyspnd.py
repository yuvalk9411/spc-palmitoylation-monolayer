import os, sys, shutil, subprocess

SRC, OUT = "sim12_cysp", "sim12_cyspnd"
ITP = os.path.abspath("m3_lipids/ITPs")
TEMP, SEED, NT, REP = 310, 2026, 6, 1
LADDER = [30, 20, 10, 0, 10, 20, 30, 40]
PN = 0.4
os.makedirs(f"{OUT}/ladder_r{REP}", exist_ok=True)
for f in ("start.gro", "system.top", "index.ndx"):
    if not os.path.exists(f"{OUT}/{f}"):
        shutil.copy(f"{SRC}/{f}", f"{OUT}/{f}")

def run(args, **kw):
    return subprocess.run(args, capture_output=True, text=True, **kw)

def stage(name, mdp_text, c, t=None, use_index=True):
    if os.path.exists(f"{OUT}/{name}.gro"):
        return f"{OUT}/{name}.gro"
    if os.path.exists(f"{OUT}/{name}.cpt") and os.path.exists(f"{OUT}/{name}.tpr"):
        cmd = ["gmx", "mdrun", "-deffnm", f"{OUT}/{name}", "-cpi", f"{OUT}/{name}.cpt", "-ntmpi", "1", "-ntomp", str(NT)]
        print(f"{name}: resuming", flush=True)
    else:
        open(f"{OUT}/{name}.mdp", "w").write(mdp_text)
        args = ["gmx", "grompp", "-f", f"{OUT}/{name}.mdp", "-c", c, "-p", f"{OUT}/system.top",
                "-o", f"{OUT}/{name}.tpr", "-po", f"{OUT}/{name}_out.mdp"]
        if use_index:
            args += ["-n", f"{OUT}/index.ndx"]
        if t:
            args += ["-t", t]
        g = run(args)
        if not os.path.exists(f"{OUT}/{name}.tpr"):
            print("\n".join((g.stdout + g.stderr).strip().splitlines()[-20:]))
            sys.exit(f"grompp failed at {name}")
        cmd = ["gmx", "mdrun", "-deffnm", f"{OUT}/{name}", "-ntmpi", "1", "-ntomp", str(NT)]
        print(f"{name}: running", flush=True)
    with open(f"{OUT}/{name}_run.out", "a") as f:
        subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    if not os.path.exists(f"{OUT}/{name}.gro"):
        sys.exit(f"{name} stopped before finishing - rerun to resume")
    return f"{OUT}/{name}.gro"

NB = """cutoff-scheme = Verlet
nstlist = 20
pbc = xyz
coulombtype = reaction-field
rcoulomb = 1.1
epsilon_r = 15
epsilon_rf = 0
vdwtype = cutoff
vdw-modifier = potential-shift-verlet
rvdw = 1.1
"""
def em_mdp(n):
    return f"define = -DFLEXIBLE\ninclude = -I{ITP}\nintegrator = steep\nnsteps = {n}\nemtol = 100\nemstep = 0.001\n" + NB

def md_mdp(dt, n, first, extra, seed=SEED, pcoupl=""):
    return f"""define =
include = -I{ITP}
integrator = md
dt = {dt}
nsteps = {n}
{NB}tcoupl = v-rescale
tc-grps = Membrane Solvent
tau_t = 1.0 1.0
ref_t = {TEMP} {TEMP}
{pcoupl if pcoupl else 'pcoupl = no'}
gen_vel = {'yes' if first else 'no'}
gen_temp = {TEMP}
gen_seed = {seed}
continuation = {'no' if first else 'yes'}
{extra}"""

EXTRA = "nstcalcenergy = 100\nnstenergy = 1000\nnstlog = 5000\nnstxout-compressed = 5000\n"
c = stage("em", em_mdp(10000), f"{OUT}/start.gro", use_index=False)
c = stage("em2", em_mdp(20000), c, use_index=False)
c = stage("eq1", md_mdp(0.002, 5000, True, EXTRA), c)
c = stage("eq2", md_mdp(0.005, 10000, False, EXTRA), c)
c = stage("eq3", md_mdp(0.010, 50000, False, EXTRA), c)
c = stage("eq4", md_mdp(0.010, 500000, False, EXTRA), c)
stage("eqlong", md_mdp(0.010, 5000000, False, "nstcalcenergy = 100\nnstenergy = 1000\nnstlog = 50000\nnstxout-compressed = 5000\n"),
      f"{OUT}/eq4.gro", t=f"{OUT}/eq4.cpt")

D = f"{OUT}/ladder_r{REP}"
start = f"{D}/start.gro"
if not os.path.exists(start):
    r = run(["gmx", "trjconv", "-f", f"{OUT}/eqlong.xtc", "-s", f"{OUT}/eqlong.tpr", "-dump", "30000", "-o", start], input="0\n")
    if not os.path.exists(start):
        print("\n".join((r.stdout + r.stderr).strip().splitlines()[-12:]))
        sys.exit("could not extract the starting frame")

prev_gro, prev_cpt = start, None
for k, g in enumerate(LADDER, 1):
    name = f"ladder_r{REP}/s{k}"
    pl = PN - g / 0.8
    pc = f"pcoupl = c-rescale\npcoupltype = semiisotropic\ntau_p = 4.0\nref_p = {pl:.2f} 1.0\ncompressibility = 5e-5 0"
    extra = "nstcalcenergy = 100\nnstenergy = 1000\nnstlog = 100000\nnstxout-compressed = 10000\n"
    print(f"ladder step {k}: target {g} mN/m (P_L {pl:.1f} bar)", flush=True)
    prev_gro = stage(name, md_mdp(0.010, 10_000_000, k == 1, extra, seed=1000 * REP + k, pcoupl=pc), prev_gro, t=prev_cpt)
    prev_cpt = f"{OUT}/{name}.cpt"
print("ALL DONE: cyspnd replica 1")
