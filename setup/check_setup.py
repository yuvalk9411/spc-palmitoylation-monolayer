import os, re, time

def read(p):
    try:
        return open(p, errors="replace").read().splitlines()
    except Exception:
        return []

print("== monolayer/ and mdp/ contents ==")
for d in ("monolayer", "mdp"):
    print(f"--- {d}/ ---")
    if os.path.isdir(d):
        for f in sorted(os.listdir(d)):
            p = os.path.join(d, f)
            print(f"{time.strftime('%m-%d %H:%M', time.localtime(os.path.getmtime(p)))} {os.path.getsize(p):>9}  {f}")

print("\n== 'define' lines in all .mdp files ==")
for dp, dn, fn in os.walk("."):
    if "martini-forcefields" in dp:
        continue
    for f in sorted(fn):
        if f.endswith(".mdp"):
            p = os.path.join(dp, f)
            d = [l.strip() for l in read(p) if re.match(r"^\s*define\b", l)]
            print(f"{p}: {d if d else 'no define line'}")

print("\n== Candidate protein coordinate files ==")
cands = [
 "spc_monolayer/validation/model11_cysp_name_test/grompp_test/model11_minimize.gro",
 "spc_monolayer/validation/model11_cysp_name_test/grompp_test/model11_smoketest.gro",
 "spc_monolayer/validation/model11_cysp_name_test/grompp_test/model11_box.pdb",
 "spc_monolayer/validation/model11_cysp_name_test/grompp_test/model11_CG.pdb",
]
for p in cands:
    if not os.path.exists(p):
        print(f"{p}: missing")
        continue
    L = read(p)
    if p.endswith(".gro"):
        print(f"{p}\n   atoms={L[1].strip()} box={L[-1].strip()}")
    else:
        n = sum(1 for l in L if l.startswith(("ATOM", "HETATM")))
        cr = [l for l in L if l.startswith("CRYST1")]
        print(f"{p}\n   atoms={n} {cr[0][:60] if cr else 'no box'}")

print("\n== topologies inside monolayer/ and spc_monolayer/ ==")
for d in ("monolayer", "spc_monolayer"):
    for f in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        if f.endswith(".top"):
            print(f"--- {d}/{f} ---")
            print("\n".join(read(os.path.join(d, f))[:25]))
