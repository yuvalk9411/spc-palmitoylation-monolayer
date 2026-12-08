import os, re, glob, shutil, subprocess, time
from datetime import datetime

LADDER = [30, 20, 10, 0, 10, 20, 30, 40]
PRE = [("em", None), ("em2", None), ("eq1", 10), ("eq2", 50), ("eq3", 500), ("eq4", 5000), ("eqlong", 50000)]
ERR = re.compile(r"Fatal error|LINCS|Segmentation|Killed|MPI_ABORT|not finite|Out of memory")
now = time.time()

def sh(c):
    return subprocess.run(c, shell=True, capture_output=True, text=True).stdout.strip()

def fmt(sec):
    sec = int(max(sec, 0))
    return f"{sec // 3600}h {sec % 3600 // 60:02d}m"

def last_ps(log):
    try:
        with open(log, "rb") as f:
            f.seek(0, 2); n = f.tell(); f.seek(max(0, n - 60000))
            txt = f.read().decode(errors="replace")
    except Exception:
        return None
    m = re.findall(r"^\s+(\d+)\s+([\d.]+)\s*$", txt, re.M)
    return float(m[-1][1]) if m else None

def tail_err(log):
    try:
        with open(log, "rb") as f:
            f.seek(0, 2); n = f.tell(); f.seek(max(0, n - 30000))
            txt = f.read().decode(errors="replace")
    except Exception:
        return []
    return [l.strip()[:110] for l in txt.splitlines() if ERR.search(l)][:2]

problems, running_now = [], bool(sh("pgrep -a gmx"))

def state(base, total_ps, label):
    if os.path.exists(base + ".gro"):
        return f"finished {datetime.fromtimestamp(os.path.getmtime(base + '.gro')):%a %H:%M}", os.path.getmtime(base + ".gro")
    if os.path.exists(base + ".tpr"):
        alive = bool(sh(f"pgrep -af 'deffnm {base}( |$)'"))
        ps = last_ps(base + ".log")
        for e in tail_err(base + ".log"):
            problems.append(f"{label}: {e}")
        if alive:
            if ps and total_ps:
                f = min(ps / total_ps, 0.999)
                el = now - os.path.getmtime(base + ".tpr")
                eta = el * (1 - f) / max(f, 1e-3)
                return f"RUNNING {100 * f:.0f}% ({ps:.0f} of {total_ps} ps), about {fmt(eta)} left", None
            return "RUNNING (no progress in the log yet)", None
        stale = now - max(os.path.getmtime(p) for p in (base + ".tpr", base + ".log") if os.path.exists(p))
        problems.append(f"{label}: started but no process is running and it did not finish (last file activity {fmt(stale)} ago)")
        return "STOPPED before finishing (restart resumes from the checkpoint)", None
    return "not started", None

print(f"== status at {datetime.now():%a %Y-%m-%d %H:%M} ==\n")
print("== running processes ==")
print(sh("pgrep -a gmx") or "no gmx process running")
print(sh("ps -eo pid,etime,cmd | grep -E 'run_ladder|ladder.py|run_cyspnd|wait_then|bilayer_test|dt_seeds|eqlong.py|water_ref' | grep -v grep") or "no launcher/python jobs running")

finished = {}
for tag in ("cysp", "cys", "none", "cyspnd"):
    D = f"sim12_{tag}"
    print(f"\n== {tag} ==")
    if not os.path.isdir(D):
        print("  folder not found / not started")
        continue
    if tag == "cyspnd":
        for name, total in PRE:
            s, t = state(f"{D}/{name}", total, f"{tag} {name}")
            print(f"  {name:<7}: {s}")
            if "not started" in s:
                break
    prev, done = None, 0
    L = f"{D}/ladder_r1"
    for k, g in enumerate(LADDER, 1):
        s, t = state(f"{L}/s{k}", 100000, f"{tag} step {k}")
        extra = ""
        if t:
            done += 1
            if prev and (t - prev) > 9000:
                extra = f"  <-- {fmt(t - prev)} since previous step (laptop asleep?)"
            prev = t
        print(f"  step {k} (target {g:>2} mN/m): {s}{extra}")
        if "not started" in s:
            break
    finished[tag] = done

print("\n== launcher logs (last lines) ==")
for f in ("run_ladder_r1.out", "run_cyspnd.out", "bilayer_test.out"):
    print(f"--- {f} ---")
    print("\n".join(open(f, errors="replace").read().splitlines()[-4:]) if os.path.exists(f) else "(file not present)")

print("\n== problems ==")
print("\n".join("  " + p for p in problems) if problems else "  none found")
du = shutil.disk_usage(".")
print(f"\n== disk ==\n  free {du.free / 1e9:.0f} GB of {du.total / 1e9:.0f} GB")

print("\n== what to do next ==")
ladder_done = {t: finished.get(t, 0) == 8 for t in ("cysp", "cys", "none", "cyspnd")}
print("ladder steps finished:", {t: f"{finished.get(t, 0)}/8" for t in ladder_done})
if running_now:
    print("-> something is still running. Wait for it to finish; starting a second heavy job would slow both and distort timings.")
elif all(ladder_done.values()):
    print("-> all four replica-1 ladders are finished and nothing is running. It is safe to start the bilayer settings test (about 7-8 hours):")
    print("   nohup python3 bilayer_test.py > bilayer_test.out 2>&1 &")
    print("   Replicas 2 and 3 should wait for the bilayer result and for your decision on the rest of the protocol.")
else:
    miss = [t for t, d in ladder_done.items() if not d]
    print(f"-> nothing is running but these are unfinished: {miss}. Look at 'problems' above, then restart what is missing:")
    if not ladder_done["cyspnd"]:
        print("   nohup python3 run_cyspnd.py > run_cyspnd.out 2>&1 &     (resumes from the last stage/checkpoint)")
    if not (ladder_done["cysp"] and ladder_done["cys"] and ladder_done["none"]):
        print("   nohup bash run_ladder.sh 1 > run_ladder_r1.out 2>&1 &     (resumes the original ladders)")
