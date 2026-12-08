import os, re, subprocess, time

TPR = "build_monolayer/nvt1.tpr"
os.makedirs("bench", exist_ok=True)
# (MPI ranks, OpenMP threads per rank)
configs = [(1, 12), (1, 6), (2, 3), (2, 6), (3, 4), (4, 3), (6, 2), (12, 1)]
results = []

for ranks, omp in configs:
    tag = f"bench/r{ranks}_t{omp}"
    cmd = ["gmx", "mdrun", "-s", TPR, "-g", tag + ".log", "-e", tag + ".edr",
           "-o", tag + ".trr", "-x", tag + ".xtc", "-cpo", tag + ".cpt",
           "-ntmpi", str(ranks), "-ntomp", str(omp),
           "-nsteps", "1000", "-resethway", "-noconfout", "-nb", "cpu"]
    t0 = time.time()
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    except subprocess.TimeoutExpired:
        print(f"{ranks} ranks x {omp} threads: timed out"); continue
    perf = None
    if os.path.exists(tag + ".log"):
        for l in open(tag + ".log", errors="replace"):
            if l.startswith("Performance:"):
                perf = float(l.split()[1])
    if perf is None:
        err = [l for l in (r.stderr + r.stdout).splitlines() if "rror" in l or "annot" in l or "too" in l]
        print(f"{ranks} ranks x {omp} threads: FAILED  {err[:2]}")
    else:
        print(f"{ranks} ranks x {omp} threads ({ranks*omp} total): {perf:7.1f} ns/day  ({time.time()-t0:.0f} s)")
        results.append((perf, ranks, omp))

print("\n== ranked (at 10 fs time step) ==")
for perf, ranks, omp in sorted(results, reverse=True):
    print(f"{perf:7.1f} ns/day   -ntmpi {ranks} -ntomp {omp}")
if results:
    best = max(results)
    print(f"\nbest: -ntmpi {best[1]} -ntomp {best[2]}  =  {best[0]:.1f} ns/day  (about {best[0]*2:.0f} ns/day if a 20 fs step proves stable)")
