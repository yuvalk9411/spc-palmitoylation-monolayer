import os, sys, subprocess

TAG = sys.argv[1]
OUT = f"sim12_{TAG}"
ITP = os.path.abspath("m3_lipids/ITPs")
define = "-DLIPID_PTM_DIHEDRAL" if TAG == "cysp" else ""
name = f"{OUT}/eqlong"

mdp = f"""define = {define}
include = -I{ITP}
integrator = md
dt = 0.010
nsteps = 5000000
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
nstenergy = 1000
nstlog = 50000
nstxout-compressed = 5000
"""
open(name + ".mdp", "w").write(mdp)

if os.path.exists(name + ".gro"):
    raise SystemExit(f"{TAG}: already finished")
if os.path.exists(name + ".cpt") and os.path.exists(name + ".tpr"):
    cmd = ["gmx", "mdrun", "-v", "-deffnm", name, "-cpi", name + ".cpt", "-ntmpi", "1", "-ntomp", "6"]
    print(f"{TAG}: resuming from checkpoint", flush=True)
else:
    g = subprocess.run(["gmx", "grompp", "-f", name + ".mdp", "-c", f"{OUT}/eq4.gro", "-t", f"{OUT}/eq4.cpt",
                        "-p", f"{OUT}/system.top", "-n", f"{OUT}/index.ndx", "-o", name + ".tpr", "-po", name + "_out.mdp"],
                       capture_output=True, text=True)
    if not os.path.exists(name + ".tpr"):
        print("\n".join((g.stdout + g.stderr).strip().splitlines()[-15:]))
        raise SystemExit("grompp failed - paste the lines above")
    cmd = ["gmx", "mdrun", "-v", "-deffnm", name, "-ntmpi", "1", "-ntomp", "6"]
    print(f"{TAG}: starting 50 ns", flush=True)
with open(name + "_run.out", "a") as f:
    subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
print(f"{TAG}: finished" if os.path.exists(name + ".gro") else f"{TAG}: stopped before finishing - rerun to resume", flush=True)
