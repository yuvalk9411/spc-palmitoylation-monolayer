import os, subprocess, re

ITP = "spc_monolayer/molecule_0.itp"
L = open(ITP, errors="replace").read().splitlines()

print("== comment/header lines in molecule_0.itp (first 40 lines) ==")
for l in L[:40]:
    print(l[:170])

print("\n== bonded lines touching the palmitoyl beads or the CYSP backbone (atoms 10-21) ==")
sec, shown = None, 0
for l in L:
    s = l.split(";")[0].strip()
    m = re.match(r"^\[\s*(\w+)\s*\]", s)
    if m:
        sec = m.group(1).lower()
        continue
    if sec in ("bonds", "constraints", "angles", "dihedrals", "virtual_sitesn", "exclusions") and s:
        t = s.split()
        nat = {"bonds": 2, "constraints": 2, "angles": 3, "dihedrals": 4}.get(sec, 0)
        idx = [int(x) for x in t[:nat]] if nat and all(x.lstrip('-').isdigit() for x in t[:nat]) else []
        if idx and any(10 <= i <= 21 for i in idx) and shown < 45:
            print(f"[{sec}] {l.strip()[:120]}")
            shown += 1

for f in ("spc_monolayer/lipidation_parameters/README-mapping.txt",):
    print(f"\n== {f} (first 50 lines) ==")
    print("\n".join(open(f, errors="replace").read().splitlines()[:50]))

print("\n== martinize2_full_test/ and lipidation_parameters/ contents ==")
for d in ("spc_monolayer/martinize2_full_test", "spc_monolayer/lipidation_parameters/force_fields",
          "spc_monolayer/lipidation_parameters/mappings"):
    print(f"--- {d} ---")
    for root, dn, fn in os.walk(d):
        for f in sorted(fn):
            print(os.path.join(root, f))

print("\n== martinize2 version ==")
try:
    r = subprocess.run(["/home/USER/miniconda3/envs/martinize2/bin/martinize2", "--version"],
                       capture_output=True, text=True, timeout=90)
    print((r.stdout + r.stderr).strip()[-300:])
except Exception as e:
    print("could not run:", e)

print("\n== 1SPF.pdb: models and first atoms of model 11 ==")
txt = open("spc_monolayer/structures/1SPF.pdb", errors="replace").read().splitlines()
mod = [i for i, l in enumerate(txt) if l.startswith("MODEL")]
print("models:", len(mod))
if len(mod) >= 11:
    seg = txt[mod[10]:mod[10] + 8]
    print("\n".join(seg))
print("atoms in model 11 (heavy+H):", sum(1 for l in txt[mod[10]:mod[11]] if l.startswith("ATOM")) if len(mod) > 11 else "?")
