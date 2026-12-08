import os, re

MT = re.compile(r"^\s*\[\s*moleculetype\s*\]", re.I)
WANT = re.compile(r"^(DPPC|POPG|CHOL|CHOL\w*|DPPG|POPC)$", re.I)

def names_in(path):
    try:
        L = open(path, errors="replace").read().splitlines()
    except Exception:
        return []
    out = []
    for i, l in enumerate(L):
        if MT.match(l):
            for nxt in L[i+1:i+6]:
                s = nxt.strip()
                if s and not s.startswith(";"):
                    out.append(s.split()[0])
                    break
    return out

print("== Lipid definitions (DPPC / POPG / CHOL) ==")
hits = {}
for dp, dn, fn in os.walk("."):
    for f in fn:
        if f.endswith(".itp"):
            p = os.path.join(dp, f)
            for n in names_in(p):
                if WANT.match(n):
                    hits.setdefault(n.upper(), []).append(p)
for want in ("DPPC", "POPG", "CHOL"):
    print(f"{want}: {sorted(set(hits.get(want, []))) or 'NOT FOUND'}")
for k in hits:
    if k not in ("DPPC", "POPG", "CHOL"):
        print(f"(also found {k}: {len(set(hits[k]))} file(s))")

print("\n== Molecules defined OUTSIDE martini-forcefields (looking for SP-C) ==")
found_any = False
for dp, dn, fn in os.walk("."):
    if "martini-forcefields" in dp:
        continue
    for f in sorted(fn):
        if f.endswith(".itp"):
            p = os.path.join(dp, f)
            ns = names_in(p)
            if ns and not all(WANT.match(n) for n in ns):
                print(f"{p}: {ns[:6]}")
                found_any = True
if not found_any:
    print("none found (SP-C .itp may not be in this folder tree)")

print("\n== Any .itp/.gro/.pdb files with sp, palm or protein in the NAME (whole home folder, 3 levels) ==")
home = os.path.expanduser("~")
for dp, dn, fn in os.walk(home):
    if dp[len(home):].count(os.sep) > 3 or "miniconda3" in dp or "/." in dp:
        dn[:] = []
        continue
    for f in fn:
        if f.endswith((".itp", ".gro", ".pdb")) and re.search(r"sp[-_]?c|palm|protein|sftpc", f, re.I):
            print(os.path.join(dp, f))
