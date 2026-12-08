import os, re, time, shutil, subprocess
from datetime import datetime

def sh(c):
    return subprocess.run(c, shell=True, capture_output=True, text=True).stdout.strip()

def tail(path, n=60000):
    try:
        with open(path, "rb") as f:
            f.seek(0, 2); s = f.tell(); f.seek(max(0, s - n))
            return f.read().decode(errors="replace")
    except Exception:
        return ""

STEP_S = 5800          # about 1.6 h per 100 ns step (observed in the pilot)
now = time.time()
print(f"== status at {datetime.now():%a %Y-%m-%d %H:%M %Z} ==\n")
print("== running processes ==")
print(sh("pgrep -a gmx") or "no gmx process running")
print(sh("ps -eo pid,etime,cmd | grep -E 'ladder30|run_rest30|run_replicas30|run_queue30' | grep -v grep") or "no launcher or ladder30 job running")

problems, remaining_s, finished_runs = [], 0, 0
print("\n== 30 nm runs (8 stages of 100 ns each) ==")
for tag in ("cyspnd", "cys", "none"):
    for rep in (1, 2, 3):
        D = f"sim30_{tag}/ladder_r{rep}"
        label = f"{tag:<7} replica {rep}"
        if not os.path.isdir(D):
            print(f"  {label}: not started")
            remaining_s += 8 * STEP_S
            continue
        done = [k for k in range(1, 9) if os.path.exists(f"{D}/s{k}.gro")]
        n = len(done)
        if n == 8:
            t = os.path.getmtime(f"{D}/s8.gro")
            print(f"  {label}: 8/8 finished {datetime.fromtimestamp(t):%a %H:%M}")
            finished_runs += 1
            continue
        k = n + 1
        base = f"{D}/s{k}"
        state, extra = "waiting", ""
        if os.path.exists(base + ".tpr"):
            alive = bool(sh(f"pgrep -af 'deffnm {base}( |$)'"))
            m = re.findall(r"^\s+(\d+)\s+([\d.]+)\s*$", tail(base + ".log"), re.M)
            ps = float(m[-1][1]) if m else 0.0
            if alive:
                state = f"RUNNING stage {k}"
                extra = f", {ps / 1000:.0f}% of this stage" if ps else ", just started"
                remaining_s += (8 - k) * STEP_S + (1 - ps / 100000) * STEP_S
            else:
                state = f"STOPPED in stage {k}"
                problems.append(f"{label}: stage {k} started but no process is running (laptop slept or job died)")
                remaining_s += (9 - k) * STEP_S
            for l in tail(base + ".log", 30000).splitlines():
                if re.search(r"Fatal error|not finite|Segmentation|Killed", l):
                    problems.append(f"{label}: {l.strip()[:110]}"); break
        else:
            remaining_s += (9 - k) * STEP_S
        print(f"  {label}: {n}/8 stages done; {state}{extra}")

print(f"\nruns finished: {finished_runs} of 9")
print(f"rough time to finish everything left, back to back: {remaining_s / 3600:.0f} h (about {remaining_s / 86400:.1f} days), if the pace stays about 1.6 h per stage")
print("\n== problems ==")
print("\n".join("  " + p for p in problems) if problems else "  none found")
du = shutil.disk_usage(".")
print(f"\n== disk ==\n  free {du.free / 1e9:.0f} GB of {du.total / 1e9:.0f} GB")
