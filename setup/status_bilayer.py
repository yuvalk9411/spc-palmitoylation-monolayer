import os, re, subprocess, time
from datetime import datetime

CASES = ["DPPC_323", "DPPC_333", "POPG_303", "POPG_323", "DPPC_310"]
STAGES = [("em", None), ("a", 10), ("b", 50), ("eq", 50000), ("prod", 100000)]   # total ps
ERR = re.compile(r"Fatal error|LINCS|Segmentation|Killed|not finite|Out of memory|Traceback|SystemExit|failed")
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

print(f"== status at {datetime.now():%a %Y-%m-%d %H:%M} ==\n")
print("== running processes ==")
print(sh("pgrep -a gmx") or "no gmx process running")
print(sh("ps -eo pid,etime,cmd | grep -E 'bilayer_test|wait_then_bilayer' | grep -v grep") or "no bilayer_test launcher/python process running")

print("\n== end of bilayer_test.out ==")
out = open("bilayer_test.out", errors="replace").read().splitlines() if os.path.exists("bilayer_test.out") else []
print("\n".join(out[-12:]) if out else "(file not present or empty)")
errs = [l for l in out if ERR.search(l)]

print("\n== per case ==")
for case in CASES:
    D = f"bilayer_test/{case}"
    if not os.path.isdir(D):
        print(f"{case}: not started")
        continue
    line = []
    for name, total in STAGES:
        base = f"{D}/{name}"
        if os.path.exists(base + ".gro"):
            line.append(f"{name}: done {datetime.fromtimestamp(os.path.getmtime(base + '.gro')):%a %H:%M}")
        elif os.path.exists(base + ".tpr"):
            ps = last_ps(base + ".log")
            alive = bool(sh(f"pgrep -af 'deffnm {base}( |$)'"))
            if alive and ps and total:
                f = min(ps / total, 0.999)
                el = now - os.path.getmtime(base + ".tpr")
                line.append(f"{name}: RUNNING {100 * f:.0f}%, about {fmt(el * (1 - f) / max(f, 1e-3))} left")
            elif alive:
                line.append(f"{name}: RUNNING")
            else:
                line.append(f"{name}: STOPPED before finishing")
            break
        else:
            line.append(f"{name}: not started")
            break
    print(f"{case}: " + " | ".join(line))

print("\n== results so far (this work vs the benchmark's own simulation, from bilayer_test.out) ==")
res = [l for l in out if re.match(r"^(DPPC|POPG)_\d+: APL", l)]
print("\n".join(res) if res else "no case has finished its analysis yet")
tab = []
for i, l in enumerate(out):
    if l.startswith("case "):
        tab = out[i:]
if tab:
    print("\n== final table ==")
    print("\n".join(tab))

print("\n== problems ==")
print("\n".join("  " + e[:160] for e in errs) if errs else "  none found")

print("\n== next ==")
alive = bool(sh("pgrep gmx"))
done = all(os.path.exists(f"bilayer_test/{c}/prod.gro") for c in CASES)
if done and tab:
    print("-> the bilayer test is finished. Paste the final table here before starting replicas 2 and 3.")
elif alive:
    print("-> still running; wait.")
else:
    print("-> nothing is running and the test is not finished. If a case stopped, restart (finished cases are skipped):")
    print("   nohup python3 bilayer_test.py >> bilayer_test.out 2>&1 &")
