import os, re, glob, shutil, subprocess
from datetime import datetime

LADDER = [30, 20, 10, 0, 10, 20, 30, 40]
TOTAL_STEPS = 10_000_000          # 100 ns at 10 fs
ERR = re.compile(r"Fatal error|LINCS|Segmentation|Killed|MPI_ABORT|not finite|Out of memory")

def sh(cmd):
    return subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout.strip()

def fmt(sec):
    sec = int(sec)
    return f"{sec // 3600}h {sec % 3600 // 60:02d}m"

now = datetime.now()
print(f"== status at {now:%a %Y-%m-%d %H:%M} ==\n")

print("== running processes ==")
print(sh("pgrep -a gmx || echo 'no gmx process running'"))
print(sh("ps -eo pid,etime,cmd | grep -E 'run_ladder|ladder.py|bilayer_test|dt_seeds|eqlong|water_ref|equil12' | grep -v grep || echo 'no related launcher/python jobs running'"))

print("\n== ladder launcher log (run_ladder_r1.out), last lines ==")
if os.path.exists("run_ladder_r1.out"):
    L = open("run_ladder_r1.out", errors="replace").read().splitlines()
    print("\n".join(L[-8:]))
    if any("ALL DONE" in l for l in L):
        print(">> launcher reports ALL DONE")
    if any("FAILED" in l for l in L):
        print(">> launcher reports a FAILURE: see the lines above")
else:
    print("run_ladder_r1.out not found")

problems = []
for tag in ("cysp", "cys", "none"):
    D = f"sim12_{tag}/ladder_r1"
    print(f"\n== {tag} ==")
    if not os.path.isdir(D):
        print("  ladder not started")
        continue
    prev = os.path.getmtime(f"{D}/start.gro") if os.path.exists(f"{D}/start.gro") else None
    for k, g in enumerate(LADDER, 1):
        gro, runout = f"{D}/s{k}.gro", f"{D}/s{k}_run.out"
        if os.path.exists(gro):
            t = os.path.getmtime(gro)
            dur = fmt(t - prev) if prev else "?"
            print(f"  step {k} (target {g:>2} mN/m): finished {datetime.fromtimestamp(t):%a %H:%M}, took {dur}")
            prev = t
        elif os.path.exists(runout):
            txt = open(runout, errors="replace").read().replace("\r", "\n")
            lines = [l for l in txt.splitlines() if l.startswith("step ")]
            age = now.timestamp() - os.path.getmtime(runout)
            if lines:
                m = re.match(r"step (\d+), will finish (.+)", lines[-1])
                if m:
                    step = int(m.group(1))
                    print(f"  step {k} (target {g:>2} mN/m): RUNNING, {100 * step / TOTAL_STEPS:.0f}% done, expected finish {m.group(2).strip()}, output last updated {fmt(age)} ago")
                else:
                    print(f"  step {k} (target {g:>2} mN/m): running, last line: {lines[-1][:80]}")
            else:
                print(f"  step {k} (target {g:>2} mN/m): started, no progress lines yet, output last updated {fmt(age)} ago")
            if age > 900 and sh("pgrep gmx"):
                problems.append(f"{tag} step {k}: output not updated for {fmt(age)} although gmx is running (possible stall or sleep)")
            elif age > 900:
                problems.append(f"{tag} step {k}: run output stopped {fmt(age)} ago and no gmx is running (stopped before finishing)")
            bad = [l for l in txt.splitlines() if ERR.search(l)]
            if bad:
                problems.append(f"{tag} step {k}: {len(bad)} suspicious lines, first: {bad[0][:100]}")
            break
        else:
            print(f"  step {k} (target {g:>2} mN/m): not started")
            break

print("\n== problems ==")
print("\n".join("  " + p for p in problems) if problems else "  none found")

du = shutil.disk_usage(".")
print(f"\n== disk ==\n  free {du.free / 1e9:.0f} GB of {du.total / 1e9:.0f} GB")
print(sh("du -sh sim12_cysp sim12_cys sim12_none 2>/dev/null"))

print("\n== realized tension and area for finished steps (analyze_ladder.py 1) ==")
r = subprocess.run(["python3", "analyze_ladder.py", "1"], capture_output=True, text=True)
out = r.stdout.splitlines()
print("\n".join(l for l in out if not l.startswith("notes:") and not l.startswith("drift =")) if out else r.stderr[-500:])
