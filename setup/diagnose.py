import os
import re
import subprocess

ROOT = "."
SKIP_DIRS = {"martini-forcefields", "__pycache__"}
EXTS = (".itp", ".top", ".gro", ".pdb", ".mdp")
CLUE = re.compile(r"palm|sp-?c|sftpc|martinize|lipidat", re.I)
V3 = re.compile(r"martini_v3|martini3", re.I)
V2 = re.compile(r"martini_v2|martini\.itp|martini_v2\.\d", re.I)

out = []
def say(s=""):
    out.append(s)

def read_lines(path):
    try:
        with open(path, errors="replace") as f:
            return f.read().splitlines()
    except Exception:
        return []

def head(path, n=40):
    return read_lines(path)[:n]

files = []
for dp, dn, fn in os.walk(ROOT):
    dn[:] = [d for d in dn if d not in SKIP_DIRS]
    for f in fn:
        if f.endswith(EXTS):
            files.append(os.path.join(dp, f))
files.sort()

say("===== 1. GROMACS =====")
try:
    r = subprocess.run(["gmx", "--version"], capture_output=True, text=True)
    say("\n".join((r.stdout + r.stderr).splitlines()[:6]))
except Exception as e:
    say(f"gmx not found: {e}")

say("\n===== 2. FOLDERS =====")
for d in sorted(os.listdir(ROOT)):
    p = os.path.join(ROOT, d)
    if os.path.isdir(p):
        say(f"{d}/  ({len(os.listdir(p))} items)")

say("\n===== 3. FORCE FIELD FOLDER =====")
ff = os.path.join(ROOT, "martini-forcefields")
if os.path.isdir(ff):
    for dp, dn, fn in os.walk(ff):
        if dp.count(os.sep) <= 2:
            say(f"{dp}: {sorted(dn)[:10]} {sorted(fn)[:10]}")
else:
    say("not found")

say("\n===== 4. STRUCTURE/TOPOLOGY FILES (excluding force field folder) =====")
for f in files:
    say(f"{os.path.getsize(f):>9} bytes  {f}")

say("\n===== 5. PROBABLE SP-C / PALMITOYL FILES =====")
candidates = []
for f in files:
    if any(CLUE.search(l) for l in read_lines(f)[:2000]) or CLUE.search(os.path.basename(f)):
        candidates.append(f)
        say(f)
if not candidates:
    say("none found by name/content search")

say("\n===== 6. #include LINES AND VERSION CHECK =====")
for f in files:
    if f.endswith((".top", ".itp")):
        for i, l in enumerate(read_lines(f), 1):
            if "#include" in l:
                tag = ""
                if l.count("#include") > 1:
                    tag += "  <-- WARNING: multiple includes on one line"
                if V3.search(l):
                    tag += "  [Martini 3]"
                elif V2.search(l):
                    tag += "  [Martini 2 naming]"
                say(f"{f}:{i}: {l.strip()}{tag}")

say("\n===== 7. VERSION SUMMARY PER TOPOLOGY =====")
for f in files:
    if f.endswith(".top"):
        txt = "\n".join(read_lines(f))
        v3, v2 = bool(V3.search(txt)), bool(V2.search(txt))
        status = "MIXED Martini 2 + 3" if v2 and v3 else "Martini 3" if v3 else "Martini 2" if v2 else "unknown"
        say(f"{f}: {status}")

say("\n===== 8. HEADERS OF CANDIDATE AND PROTEIN FILES =====")
shown = set()
for f in candidates + [x for x in files if x.endswith(".itp")]:
    if f in shown:
        continue
    shown.add(f)
    say(f"\n--- {f} (first 40 lines) ---")
    say("\n".join(head(f)))

say("\n===== 9. MOLECULETYPE NAMES IN .itp FILES =====")
for f in files:
    if f.endswith(".itp"):
        lines = read_lines(f)
        for i, l in enumerate(lines):
            if l.strip().lower().startswith("[ moleculetype"):
                nxt = [x for x in lines[i+1:i+6] if x.strip() and not x.strip().startswith(";")]
                say(f"{f}: {nxt[0].strip() if nxt else '?'}")

say("\n===== 10. .gro FILE SUMMARIES (atoms, box) =====")
for f in files:
    if f.endswith(".gro"):
        L = read_lines(f)
        if len(L) >= 3:
            say(f"{f}: title='{L[0][:50]}' atoms={L[1].strip()} box={L[-1].strip()}")

text = "\n".join(out)
with open("diagnose_full.txt", "w") as fh:
    fh.write(text)
print(text)
print("\nSaved to diagnose_full.txt")
