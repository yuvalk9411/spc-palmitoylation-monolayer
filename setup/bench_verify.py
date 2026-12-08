import os, re, subprocess, time

TPR = "build_monolayer/nvt1.tpr"
DT_PS = 0.010
NSTEPS = 10000
os.makedirs("bench", exist_ok=True)

print("== Why did the suspicious runs finish in 0 s? (tail of their logs) ==")
for tag in ("bench/r1_t6", "bench/r2_t3"):
    p = tag + ".log"
    if os.path.exists(p):
        L = open(p, errors="replace").read().splitlines()
        keep = [l.strip() for l in L if re.search(r"Fatal|rror|Warning|Step.*Time|Finished|Performance|Time:|resetting|Writing", l)]
        print(f"--- {p} ---")
        print("\n".join(keep[-8:]))

print("\n== Stopwatch test: 10000 steps each ==")
for ranks, omp in [(1, 6), (2, 3), (6, 2)]:
    tag = f"bench/v_r{ranks}_t{omp}"
    cmd = ["gmx", "mdrun", "-s", TPR, "-g", tag + ".log", "-e", tag + ".edr",
           "-o", tag + ".trr", "-x", tag + ".xtc", "-cpo", tag + ".cpt",
           "-ntmpi", str(ranks), "-ntomp", str(omp),
           "-nsteps", str(NSTEPS), "-noconfout", "-nb", "cpu"]
    t0 = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    wall = time.time() - t0
    steps_done, perf = None, None
    if os.path.exists(tag + ".log"):
        txt = open(tag + ".log", errors="replace").read()
        m = re.search(r"Statistics over (\d+) steps", txt)
        steps_done = int(m.group(1)) if m else None
        m2 = re.search(r"^Performance:\s+([\d.]+)", txt, re.M)
        perf = float(m2.group(1)) if m2 else None
    real = (NSTEPS * DT_PS / 1000.0) / (wall / 86400.0) if wall > 0 else 0
    print(f"{ranks}x{omp}: wall {wall:6.1f} s | steps completed {steps_done} | GROMACS says {perf} ns/day | stopwatch says {real:7.1f} ns/day | exit {r.returncode}")
    if r.returncode != 0:
        print("   error:", "\n   ".join((r.stderr + r.stdout).strip().splitlines()[-4:]))
