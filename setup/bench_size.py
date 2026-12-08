import os, re, subprocess

SRC_GRO = "build_monolayer/nvt1.gro"
SRC_TOP = "build_monolayer/lipid_monolayer.top"
DT, NSTEPS = 0.02, 2000
tiles = [(1, 1), (2, 2), (3, 3), (4, 4)]
layouts = [(1, 6), (2, 3), (3, 2), (6, 1)]
os.makedirs("bench_size", exist_ok=True)

top = open(SRC_TOP).read()
head, mols = top.split("[ molecules ]")
mol_lines = [l for l in mols.splitlines() if l.strip() and not l.strip().startswith(";")]
base_box = [float(v) for v in open(SRC_GRO).read().splitlines()[-1].split()[:3]]

open("bench_size/bench.mdp", "w").write(f"""integrator = md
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
ref_t = 310
pcoupl = no
gen_vel = yes
gen_temp = 310
gen_seed = 1
nstcalcenergy = 100
nstenergy = 0
nstlog = 1000
""")

print(f"{'box (nm)':>14} {'beads':>8}  {'best layout':>12} {'ns/day (20 fs)':>15} {'days per 1 us':>14}")
rows = []
for nx, ny in tiles:
    tag = f"bench_size/t{nx}{ny}"
    if (nx, ny) == (1, 1):
        gro = SRC_GRO
    else:
        gro = tag + ".gro"
        subprocess.run(["gmx", "genconf", "-f", SRC_GRO, "-nbox", str(nx), str(ny), "1", "-o", gro],
                       capture_output=True, text=True)
    open(tag + ".top", "w").write(head + "[ molecules ]\n" + "\n".join(mol_lines * (nx * ny)) + "\n")
    g = subprocess.run(["gmx", "grompp", "-f", "bench_size/bench.mdp", "-c", gro, "-p", tag + ".top",
                        "-o", tag + ".tpr", "-po", tag + "_out.mdp", "-maxwarn", "1"], capture_output=True, text=True)
    if not os.path.exists(tag + ".tpr"):
        print(f"tile {nx}x{ny}: grompp failed")
        print("\n".join((g.stdout + g.stderr).strip().splitlines()[-8:]))
        continue
    beads = int(open(gro).read().splitlines()[1])
    best = None
    for r, t in layouts:
        lt = f"{tag}_r{r}t{t}"
        subprocess.run(["gmx", "mdrun", "-s", tag + ".tpr", "-g", lt + ".log", "-e", lt + ".edr", "-o", lt + ".trr",
                        "-cpo", lt + ".cpt", "-ntmpi", str(r), "-ntomp", str(t), "-nsteps", str(NSTEPS),
                        "-resethway", "-noconfout", "-nb", "cpu"], capture_output=True, text=True, timeout=3600)
        perf = None
        if os.path.exists(lt + ".log"):
            m = re.search(r"^Performance:\s+([\d.]+)", open(lt + ".log", errors="replace").read(), re.M)
            perf = float(m.group(1)) if m else None
        if perf and (best is None or perf > best[0]):
            best = (perf, r, t)
    if best:
        box = f"{base_box[0]*nx:.0f}x{base_box[1]*ny:.0f}x{base_box[2]:.0f}"
        print(f"{box:>14} {beads:>8}  {best[1]:>5}x{best[2]:<6} {best[0]:>15.0f} {1000 / best[0]:>14.2f}")
        rows.append((beads, best[0]))
    else:
        print(f"tile {nx}x{ny}: all layouts failed")

if len(rows) >= 2:
    K = sum(b * p for b, p in rows) / len(rows)
    print(f"\nrough rule from these runs: ns/day is about {K/1000:.0f} thousand divided by the number of beads")
    print("(use it only as an estimate; the real 12 x 12 nm system with protein will be measured directly)")
