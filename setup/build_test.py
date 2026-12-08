import os, re, subprocess, collections

INSANE = "/home/USER/miniconda3/envs/insane/bin/insane"
BOX_X, BOX_Y, BOX_Z = 8, 8, 10   # nm
APL = 0.6                         # nm^2 per lipid
SALT = 0.15                       # M NaCl (also neutralizes)

os.makedirs("build", exist_ok=True)
cmd = [INSANE, "-o", "build/bilayer_test.gro", "-p", "build/bilayer_test.top",
       "-pbc", "rectangular", "-x", str(BOX_X), "-y", str(BOX_Y), "-z", str(BOX_Z),
       "-a", str(APL), "-l", "DPPC:8", "-l", "POPG:2", "-l", "CHOL:1",
       "-sol", "W", "-salt", str(SALT)]
print("Running:", " ".join(cmd))
r = subprocess.run(cmd, capture_output=True, text=True)
msg = (r.stdout + r.stderr).strip().splitlines()
print("\n".join(msg[-12:]))
if r.returncode != 0 or not os.path.exists("build/bilayer_test.gro"):
    raise SystemExit("insane failed - paste the message above")

print("\n== molecules insane wrote (build/bilayer_test.top) ==")
print(open("build/bilayer_test.top").read())

print("== atoms per molecule in the .gro (should match topology) ==")
L = open("build/bilayer_test.gro").read().splitlines()
print("total beads:", L[1].strip(), " box:", L[-1].strip())
res = collections.OrderedDict()
for l in L[2:-1]:
    key = (l[0:5], l[5:10].strip())
    res[key] = res.get(key, 0) + 1
per = collections.defaultdict(collections.Counter)
for (num, name), n in res.items():
    per[name][n] += 1
for name, c in per.items():
    print(f"{name}: residues={sum(c.values())}, beads-per-residue={dict(c)}")

def itp_counts(path):
    out, cur, sec = {}, None, None
    for line in open(path, errors="replace"):
        s = line.split(";")[0].strip()
        m = re.match(r"^\[\s*(\w+)\s*\]", s)
        if m:
            sec = m.group(1).lower()
            continue
        if not s:
            continue
        if sec == "moleculetype":
            cur = s.split()[0]
            out[cur] = 0
            sec = None
        elif sec == "atoms" and cur:
            out[cur] += 1
    return out

print("\n== beads per molecule in your Martini 3 topology ==")
pl = itp_counts("top/martini_v3.0.0_phospholipids_v1.itp")
for n in ("DPPC", "POPG"):
    print(f"{n}: {pl.get(n, 'NOT FOUND')}")

print("\n== cholesterol .itp search (home folder, depth<=4) ==")
home = os.path.expanduser("~")
found = []
for dp, dn, fn in os.walk(home):
    if "miniconda3" in dp or "/." in dp or dp[len(home):].count(os.sep) > 4:
        dn[:] = []
        continue
    for f in fn:
        if f.endswith(".itp") and re.search(r"chol|sterol", f, re.I):
            found.append(os.path.join(dp, f))
if not found:
    print("none found - download the Martini 3 cholesterol topology (2023 paper) first")
for p in found[:8]:
    c = itp_counts(p)
    print(p, {k: v for k, v in c.items() if re.match(r"CHOL", k, re.I)} or "(no CHOL molecule inside)")
