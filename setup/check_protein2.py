import os, re, difflib

def read(p):
    return open(p, errors="replace").read().splitlines()

def section_rows(L, name):
    sec, rows = None, []
    for l in L:
        m = re.match(r"^\s*\[\s*(\w+)\s*\]", l)
        if m:
            sec = m.group(1).lower()
            continue
        s = l.split(";")[0].strip()
        if s and sec == name:
            rows.append(s.split())
    return rows

ff = read("top/martini_v3.0.0.itp")
m3_types = {r[0] for r in section_rows(ff, "atomtypes")}
print(f"Martini 3 bead types defined in force field: {len(m3_types)}")

print("\n== Bead-type check per protein topology ==")
paths = []
for dp, dn, fn in os.walk("spc_monolayer"):
    for f in fn:
        if f.startswith("molecule_0") and f.endswith(".itp") and not f.startswith("#"):
            paths.append(os.path.join(dp, f))
for p in sorted(paths):
    rows = section_rows(read(p), "atoms")
    types = [r[1] for r in rows if len(r) > 1]
    missing = sorted({t for t in types if t not in m3_types})
    print(f"{p}\n   beads={len(types)} missing_from_M3={missing if missing else 'none'}")

print("\n== Bead types used by CYSP atoms (newest topology) ==")
cur = "spc_monolayer/molecule_0.itp"
rows = section_rows(read(cur), "atoms")
for r in rows:
    if len(r) >= 5 and r[3].upper().startswith("CYSP"):
        print(" ".join(r[:8]))

print("\n== What differs between the newest topology and the two test variants ==")
base = read(cur)
for other in ["spc_monolayer/validation/model11_cysp_name_test/grompp_test/molecule_0_with_cysp_dihedrals.itp",
              "spc_monolayer/validation/model11_cysp_name_test/grompp_test/molecule_0_without_cysp_dihedrals.itp"]:
    if not os.path.exists(other):
        print("missing:", other)
        continue
    d = [l for l in difflib.unified_diff(base, read(other), lineterm="", n=0)
         if (l.startswith("+") or l.startswith("-")) and not l.startswith(("+++", "---"))]
    print(f"\n{os.path.basename(other)}: {len(d)} differing lines vs {cur}")
    for l in d[:12]:
        print("  ", l[:110])
