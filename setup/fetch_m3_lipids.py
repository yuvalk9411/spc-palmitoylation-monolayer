import os, re, subprocess

REPO = "https://github.com/Martini-Force-Field-Initiative/M3-Lipid-Parameters"
DEST = "m3_lipids"
WANT = ("DPPC", "POPG", "CHOL")

if not os.path.isdir(DEST):
    r = subprocess.run(["git", "clone", "--depth", "1", REPO, DEST], capture_output=True, text=True)
    print((r.stdout + r.stderr).strip()[-400:])
    if r.returncode != 0:
        raise SystemExit("clone failed - paste the message above (check internet / git installed: sudo apt install git)")
else:
    print(f"{DEST}/ already exists, using it")

def parse(path):
    mols, cur, sec = {}, None, None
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
            mols[cur] = []
            sec = None
        elif sec == "atoms" and cur:
            t = s.split()
            if len(t) >= 5:
                mols[cur].append(t[4])
    return mols

print("\n== Files in repository (itp, top level + 1 level down) ==")
itps = []
for dp, dn, fn in os.walk(DEST):
    if ".git" in dp:
        continue
    for f in fn:
        if f.endswith(".itp"):
            itps.append(os.path.join(dp, f))
for p in sorted(itps)[:30]:
    print(p)
print(f"({len(itps)} .itp files total)")

print("\n== Target molecules found ==")
found = {}
for p in itps:
    for name, atoms in parse(p).items():
        if name.upper() in WANT or re.match(r"CHOL", name, re.I):
            found.setdefault(name, []).append((p, atoms))
for name, lst in found.items():
    for p, atoms in lst:
        print(f"{name}: {len(atoms)} beads in {p}\n   {' '.join(atoms)}")
for w in WANT:
    if not any(n.upper() == w for n in found):
        print(f"{w}: NOT FOUND")

print("\n== Bead names/order as written by insane (first residue of each) ==")
gro = open("build/bilayer_test.gro").read().splitlines()[2:-1]
seen = {}
for l in gro:
    rn, an, resnum = l[5:10].strip(), l[10:15].strip(), l[0:5]
    if rn in WANT:
        if rn not in seen:
            seen[rn] = (resnum, [])
        if seen[rn][0] == resnum:
            seen[rn][1].append(an)
for rn, (_, names) in seen.items():
    print(f"{rn}: {' '.join(names)}")
