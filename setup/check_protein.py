import os, re, time

MT = re.compile(r"^\s*\[\s*(\w+)\s*\]")

def read(p):
    try:
        return open(p, errors="replace").read().splitlines()
    except Exception:
        return []

print("== Cholesterol / sterol candidates in force field folder ==")
hits = []
for dp, dn, fn in os.walk("martini-forcefields"):
    for f in fn:
        if re.search(r"sterol|chol", f, re.I):
            hits.append(os.path.join(dp, f))
for h in sorted(hits)[:10]:
    print(h)
if not hits:
    for dp, dn, fn in os.walk("martini-forcefields"):
        for f in fn:
            if f.endswith(".itp") and any(re.match(r"^\s*CHOL\b", l) for l in read(os.path.join(dp, f))[:200]):
                print("CHOL text in:", os.path.join(dp, f))
if not hits:
    print("no sterol file names found")

print("\n== Protein topology comparison (molecule_0*.itp) ==")
rows = []
for dp, dn, fn in os.walk("spc_monolayer"):
    for f in fn:
        if f.startswith("molecule_0") and f.endswith(".itp"):
            p = os.path.join(dp, f)
            L = read(p)
            sec = None
            atoms = 0
            charge = 0.0
            cysp = 0
            resnames = set()
            for l in L:
                m = MT.match(l)
                if m:
                    sec = m.group(1).lower()
                    continue
                s = l.strip()
                if not s or s.startswith(";"):
                    continue
                if sec == "atoms":
                    t = s.split()
                    if len(t) >= 7:
                        atoms += 1
                        resnames.add(t[3])
                        try:
                            charge += float(t[6])
                        except ValueError:
                            pass
                        if t[3].upper().startswith("CYSP") or t[3].upper() in ("CYP", "CYSP"):
                            cysp += 1
            head = " ".join(L[:15]).lower()
            tag = "martinize2" if "martinize2" in head else ("martinize.py" if "martinize" in head else "?")
            v = "M3" if re.search(r"martini3|v3|martini_3", " ".join(L[:30]), re.I) else "?"
            rows.append((os.path.getmtime(p), p, atoms, charge, cysp, tag, v))
for mt, p, a, c, cy, tag, v in sorted(rows):
    print(f"{time.strftime('%m-%d %H:%M', time.localtime(mt))}  atoms={a:3d} q={c:+.1f} CYSP-atoms={cy}  {tag} {v}  {p}")

print("\n== Protein structure files in spc_monolayer (gro/pdb), newest 12 ==")
gs = []
for dp, dn, fn in os.walk("spc_monolayer"):
    for f in fn:
        if f.endswith((".gro", ".pdb")):
            p = os.path.join(dp, f)
            gs.append((os.path.getmtime(p), p))
for mt, p in sorted(gs)[-12:]:
    print(time.strftime('%m-%d %H:%M', time.localtime(mt)), p)

print("\n== lipidation_parameters/ contents ==")
for f in sorted(os.listdir("spc_monolayer/lipidation_parameters")) if os.path.isdir("spc_monolayer/lipidation_parameters") else []:
    print(f)
