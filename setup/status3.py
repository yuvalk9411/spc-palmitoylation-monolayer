import os, re, shutil, subprocess, time
from datetime import datetime

LADDER = [30, 20, 10, 0, 10, 20, 30, 40]
ERR = re.compile(r"Fatal error|LINCS|Segmentation|Killed|MPI_ABORT|not finite|Out of memory|Traceback")
now = time.time()

def sh(c):
    return subprocess.run(c, shell=True, capture_output=True, text=True).stdout.strip()

def fmt(sec):
    sec = int(max(sec, 0))
    return f"{sec // 3600}h {sec % 3600 // 60:02d}m"

def read_tail(path, n=60000):
    try:
        with open(path, "rb") as f:
            f.seek(0, 2); size = f.tell(); f.seek(max(0, size - n))
            return f.read().decode(errors="replace")
    except Exception:
        return ""

def last_ps(log):
    m = re.findall(r"^\s+(\d+)\s+([\d.]+)\s*$", read_tail(log), re.M)
    return float(m[-1][1]) if m else None

problems = []
def step_state(base, label):
    if os.path.exists(base + ".gro"):
        return "done", os.path.getmtime(base + ".gro"), None
    if os.path.exists(base + ".tpr"):
        alive = bool(sh(f"pgrep -af 'deffnm {base}( |$)'"))
        for l in read_tail(base + ".log", 30000).splitlines():
            if ERR.search(l):
                problems.append(f"{label}: {l.strip()[:110]}"); break
        ps = last_ps(base + ".log")
        if alive:
            if ps:
                f = min(ps / 100000, 0.999)
                el = now - os.path.getmtime(base + ".tpr")
                return "running", None, (f, el * (1 - f) / max(f, 1e-3))
            return "running", None, (0.0, None)
        problems.append(f"{label}: started, no process running, did not finish")
        return "stopped", None, None
    return "not started", None, None

print(f"== status at {datetime.now():%a %Y-%m-%d %H:%M} ==\n")
print("== running processes ==")
print(sh("pgrep -a gmx") or "no gmx process running")
print(sh("ps -eo pid,etime,cmd | grep -E 'wait_then|run_replicas|run_ladder|ladder.py|bilayer_test|run_cyspnd' | grep -v grep") or "no launcher or python jobs running")

print("\n== bilayer settings test ==")
out = open("bilayer_test.out", errors="replace").read().splitlines() if os.path.exists("bilayer_test.out") else []
fin = [l for l in out if re.match(r"^(DPPC|POPG)_\d+: APL", l)]
tab = []
for i, l in enumerate(out):
    if l.startswith("case "):
        tab = out[i:]
print(f"cases with results: {len(fin)} of 5")
print("\n".join(tab) if tab else "(final table not printed yet)")
for l in out:
    if ERR.search(l) or "failed" in l:
        problems.append("bilayer_test.out: " + l.strip()[:120])

summary = {}
for rep, tags in ((1, ["cysp", "cyspnd", "cys", "none"]), (2, ["cyspnd", "cys", "none"]), (3, ["cyspnd", "cys", "none"])):
    print(f"\n== replica {rep} ==")
    for tag in tags:
        D = f"sim12_{tag}/ladder_r{rep}"
        if not os.path.isdir(D):
            print(f"  {tag:<7}: not started"); summary[(rep, tag)] = 0; continue
        done, prev, line = 0, None, ""
        for k, g in enumerate(LADDER, 1):
            st, t, info = step_state(f"{D}/s{k}", f"{tag} replica {rep} step {k}")
            if st == "done":
                done += 1
                if prev and t - prev > 9000:
                    problems.append(f"{tag} replica {rep} step {k}: {fmt(t - prev)} since previous step (laptop asleep?)")
                prev = t
                last = datetime.fromtimestamp(t)
            else:
                if st == "running" and info:
                    rem = (8 - k) * 5800 + (info[1] or 0)
                    line = f"step {k} ({g} mN/m) running, {100 * info[0]:.0f}%; about {fmt(rem)} to finish this system"
                elif st == "stopped":
                    line = f"step {k} STOPPED"
                else:
                    line = f"next: step {k} not started"
                break
        if done == 8:
            line = f"all 8 steps done, last finished {last:%a %H:%M}"
        print(f"  {tag:<7}: {done}/8 steps; {line}")
        summary[(rep, tag)] = done

print("\n== launcher log (run_replicas.out, last lines) ==")
print("\n".join(open("run_replicas.out", errors="replace").read().splitlines()[-6:]) if os.path.exists("run_replicas.out") else "(not present)")

print("\n== problems ==")
print("\n".join("  " + p for p in problems) if problems else "  none found")
du = shutil.disk_usage(".")
print(f"\n== disk ==\n  free {du.free / 1e9:.0f} GB of {du.total / 1e9:.0f} GB")

print("\n== what to do next ==")
alive = bool(sh("pgrep gmx"))
complete = all(summary.get((r, t), 0) == 8 for r in (2, 3) for t in ("cyspnd", "cys", "none"))
if complete:
    print("-> replicas 2 and 3 are finished. All simulations planned so far are done; tell me and we move to analysis once your hypothesis record is frozen.")
elif alive:
    print("-> runs are active; leave them alone.")
else:
    print("-> nothing is running but replicas 2/3 are unfinished. Check 'problems' above, then restart (finished steps are skipped, partial steps resume from checkpoints):")
    print("   nohup bash wait_then_replicas.sh > run_replicas.out 2>&1 &")
