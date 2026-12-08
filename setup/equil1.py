import os, subprocess, time

OUT = "build_monolayer"
TEMP = 310        # K  (change here if you want a different temperature)
DT = 0.010        # ps (10 fs)
NSTEPS = 100000   # 1 ns
SEED = 12345
NT = 12

mdp = f"""integrator = md
dt = {DT}
nsteps = {NSTEPS}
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
tc-grps = System
tau_t = 1.0
ref_t = {TEMP}
pcoupl = no
gen_vel = yes
gen_temp = {TEMP}
gen_seed = {SEED}
continuation = no
nstcalcenergy = 100
nstenergy = 1000
nstlog = 5000
nstxout-compressed = 5000
"""
open(f"{OUT}/nvt1.mdp", "w").write(mdp)

g = subprocess.run(["gmx", "grompp", "-f", f"{OUT}/nvt1.mdp", "-c", f"{OUT}/em.gro",
                    "-p", f"{OUT}/lipid_monolayer.top", "-o", f"{OUT}/nvt1.tpr",
                    "-po", f"{OUT}/nvt1_out.mdp"], capture_output=True, text=True)
print("\n".join((g.stdout + g.stderr).strip().splitlines()[-12:]))
if not os.path.exists(f"{OUT}/nvt1.tpr"):
    raise SystemExit("grompp failed - paste everything above")

with open("PROJECT_LOG.md", "a") as f:
    f.write(f"""
## {time.strftime('%Y-%m-%d %H:%M')} - lipid-only monolayer, equilibration 1
- System: DPPC:POPG:CHOL 8:2:1, 99 lipids per leaflet, 8 x 8 nm, no protein, Martini 3
- Lipid parameters: M3-Lipid-Parameters repo (Pedersen et al. 2025), cholesterol Borges-Araujo et al. 2023
- Built with insane, leaflets separated by 6 nm vacuum gap; cholesterol R6 virtual-site placeholder added
- Minimization: steepest descent, 5001 steps, max force 332 kJ/mol/nm, FLEXIBLE cholesterol
- Equilibration 1: NVT, {TEMP} K, dt {DT*1000:.0f} fs, {NSTEPS*DT/1000:.1f} ns, v-rescale, RF epsilon_r=15, seed {SEED}
- Files: {OUT}/nvt1.mdp, nvt1.tpr
""")

with open(f"{OUT}/nvt1_run.out", "w") as logf:
    subprocess.Popen(["gmx", "mdrun", "-deffnm", f"{OUT}/nvt1", "-ntmpi", "1", "-ntomp", str(NT), "-v"],
                     stdout=logf, stderr=subprocess.STDOUT, start_new_session=True)
print("\nStarted in the background. Check progress with:")
print("  tr '\\r' '\\n' < build_monolayer/nvt1_run.out | tail -n 4")
