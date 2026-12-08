import os, re, subprocess
import numpy as np
from scipy.spatial import cKDTree

D = "water_ref"
os.makedirs(D, exist_ok=True)
ITP = os.path.abspath("m3_lipids/ITPs")
LX = LY = 12.0
LZ, SLAB = 16.0, 6.5
NW = int(round(LX * LY * SLAB * 8.34))          # Martini water bead density ~8.34 per nm^3
rng = np.random.default_rng(1)
box = np.array([LX, LY, SLAB])
pts, d0 = np.empty((0, 3)), 0.32
while len(pts) < NW:
    cand = rng.random((20000, 3)) * box
    if len(pts):
        dist, _ = cKDTree(pts, boxsize=box).query(cand)
        cand = cand[dist > d0]
    drop = set()
    for i, j in sorted(cKDTree(cand, boxsize=box).query_pairs(d0)):
        if i not in drop and j not in drop:
            drop.add(j)
    cand = cand[[i for i in range(len(cand)) if i not in drop]]
    pts = np.vstack([pts, cand])
pts = pts[:NW]
pts[:, 2] += (LZ - SLAB) / 2
with open(f"{D}/start.gro", "w") as f:
    f.write(f"Martini 3 water slab\n{NW}\n")
    for i, p in enumerate(pts, 1):
        f.write(f"{i % 100000:5d}{'W':<5s}{'W':>5s}{i % 100000:5d}{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}\n")
    f.write(f"{LX:10.5f}{LY:10.5f}{LZ:10.5f}\n")
open(f"{D}/system.top", "w").write(
    f'#include "{ITP}/martini_v3.0.0.itp"\n#include "{ITP}/martini_v3.0.0_solvents_v1.itp"\n\n'
    f"[ system ]\nMartini 3 water slab\n\n[ molecules ]\nW {NW}\n")
print(f"{NW} water beads in a {LX} x {LY} x {SLAB} nm slab (box height {LZ} nm)")

common = f"""include = -I{ITP}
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
"""
md = lambda dt, n, vel: common + f"""integrator = md
dt = {dt}
nsteps = {n}
tcoupl = v-rescale
tc-grps = System
tau_t = 1.0
ref_t = 310
pcoupl = no
gen_vel = {'yes' if vel else 'no'}
gen_temp = 310
gen_seed = 1
continuation = {'no' if vel else 'yes'}
nstcalcenergy = 100
nstenergy = 1000
nstlog = 50000
"""
mdps = {"em": common + "integrator = steep\nnsteps = 5000\nemtol = 100\nemstep = 0.001\n",
        "nvt1": md(0.005, 20000, True), "nvt2": md(0.010, 2000000, False)}

def run(name, c, extra=()):
    open(f"{D}/{name}.mdp", "w").write(mdps[name])
    g = subprocess.run(["gmx", "grompp", "-f", f"{D}/{name}.mdp", "-c", c, "-p", f"{D}/system.top",
                        "-o", f"{D}/{name}.tpr", "-po", f"{D}/{name}_out.mdp", *extra], capture_output=True, text=True)
    if not os.path.exists(f"{D}/{name}.tpr"):
        print("\n".join((g.stdout + g.stderr).strip().splitlines()[-15:]))
        raise SystemExit(f"grompp failed at {name}")
    print(f"{name} ...", flush=True)
    r = subprocess.run(["gmx", "mdrun", "-deffnm", f"{D}/{name}", "-ntmpi", "1", "-ntomp", "6"], capture_output=True, text=True)
    if not os.path.exists(f"{D}/{name}.gro"):
        print("\n".join((r.stdout + r.stderr).strip().splitlines()[-20:]))
        raise SystemExit(f"mdrun failed at {name}")
    return f"{D}/{name}.gro"

c = run("em", f"{D}/start.gro")
c = run("nvt1", c)
if True:
    t = [l for l in open(f"{D}/em.log", errors="replace") if re.search(r"Maximum force|converged", l)]
    print("minimization:", " | ".join(x.strip() for x in t[-2:]))
c = run("nvt2", c)

subprocess.run(["gmx", "energy", "-f", f"{D}/nvt2.edr", "-o", f"{D}/nvt2.xvg"],
               input="Temperature\nPres-XX\nPres-YY\nPres-ZZ\n\n", capture_output=True, text=True)
hdr, rows = [], []
for l in open(f"{D}/nvt2.xvg"):
    if l.startswith("@ s"):
        hdr.append(l.split('"')[1])
    elif not l.startswith(("#", "@")) and l.strip():
        rows.append([float(x) for x in l.split()])
A = np.array(rows)
A = A[A[:, 0] >= 5000.0]
col = lambda n: A[:, hdr.index(n) + 1]
gam = (LZ / 2) * (col("Pres-ZZ") - (col("Pres-XX") + col("Pres-YY")) / 2) * 0.1
blocks = [b.mean() for b in np.array_split(gam, 5)]
print(f"\nTemperature (last 15 ns): {col('Temperature').mean():.1f} K")
print(f"Pressure components (bar): xx {col('Pres-XX').mean():.1f}, yy {col('Pres-YY').mean():.1f}, zz {col('Pres-ZZ').mean():.1f}")
print(f"Martini 3 water surface tension per interface: {gam.mean():.1f} +/- {np.std(blocks, ddof=1) / np.sqrt(5):.1f} mN/m (5 blocks)")
print("blocks:", " ".join(f"{b:.1f}" for b in blocks))
