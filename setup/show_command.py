import textwrap

L = open("spc_monolayer/molecule_0.itp", errors="replace").read().splitlines()
print("== full martinize2 command line ==")
for l in L[:6]:
    if l.startswith("; /") or "martinize2" in l:
        print("\n".join(textwrap.wrap(l, 120)))

print("\n== model11_normalized.pdb: residues 4 to 7 (atom names) ==")
P = "spc_monolayer/validation/model11_cysp_name_test/model11_normalized.pdb"
rows = [l for l in open(P, errors="replace") if l.startswith(("ATOM", "HETATM"))]
print("total atoms:", len(rows), " first line:", rows[0].rstrip()[:70])
for r in (5, 6):
    names = [l[12:16].strip() for l in rows if int(l[22:26]) == r]
    print(f"residue {r} ({[l[17:21].strip() for l in rows if int(l[22:26]) == r][0]}): {len(names)} atoms: {' '.join(names)}")
print("hydrogens present:", any(l[12:16].strip().startswith("H") for l in rows))

print("\n== lipidated_cysteines.ff (first 30 lines) ==")
print("".join(open("spc_monolayer/lipidation_parameters/force_fields/martini3001/lipidated_cysteines.ff", errors="replace").readlines()[:30]))
