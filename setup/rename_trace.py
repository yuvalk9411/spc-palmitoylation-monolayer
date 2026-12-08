import os, re, time
import numpy as np

B = "spc_monolayer"
CHAIN = [
 ("1 original model 11 (extracted from 1SPF)", f"{B}/structures/extracted_models/model_11.pdb"),
 ("2 palmitoyl fragment aligned onto model 11", f"{B}/structures/extracted_models/model_11_palmitoylated_aligned.pdb"),
 ("3 all-atom reference copy", f"{B}/structures/extracted_models/model_11_palmitoylated_allatom_reference.pdb"),
 ("4 CYSP test", f"{B}/validation/model11_cysp_name_test/model11_CYSP_test.pdb"),
 ("5 palmitoylated_CYSP", f"{B}/validation/model11_cysp_name_test/model11_palmitoylated_CYSP.pdb"),
 ("6 CYSP_model1", f"{B}/validation/model11_cysp_name_test/model11_CYSP_model1.pdb"),
 ("7 normalized (martinize2 input)", f"{B}/validation/model11_cysp_name_test/model11_normalized.pdb"),
]

def read(p):
    res = {}
    for l in open(p, errors="replace"):
        if l.startswith(("ATOM", "HETATM")):
            r = int(l[22:26])
            e = res.setdefault(r, {"name": l[17:21].strip(), "atoms": {}})
            e["atoms"][l[12:16].strip()] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return res

loaded = []
print("== files ==")
for label, p in CHAIN:
    if os.path.exists(p):
        d = read(p)
        n = sum(len(v["atoms"]) for v in d.values())
        print(f"{label}: {time.strftime('%m-%d %H:%M', time.localtime(os.path.getmtime(p)))}, {len(d)} residues, {n} atoms")
        loaded.append((label, d))
    else:
        print(f"{label}: MISSING ({p})")

def first_model(d):
    return d

print("\n== residue 5 in each file (name and atoms) ==")
for label, d in loaded:
    if 5 in d:
        a = list(d[5]["atoms"])
        print(f"{label}: residue name {d[5]['name']}, {len(a)} atoms: {' '.join(a)}")

print("\n== what changed between consecutive stages ==")
for (la, da), (lb, db) in zip(loaded, loaded[1:]):
    print(f"\n--- {la}  ->  {lb} ---")
    # residue names
    rn = [(r, da[r]["name"], db[r]["name"]) for r in sorted(da) if r in db and da[r]["name"] != db[r]["name"]]
    print("residue name changes:", ", ".join(f"res {r}: {a} -> {b}" for r, a, b in rn) if rn else "none")
    diffs, moved, same = [], [], 0
    for r in sorted(da):
        if r not in db:
            continue
        a, b = da[r]["atoms"], db[r]["atoms"]
        only_a, only_b = [n for n in a if n not in b], [n for n in b if n not in a]
        if only_a or only_b:
            diffs.append((r, only_a, only_b))
        for n in a:
            if n in b:
                same += 1
                if np.linalg.norm(a[n] - b[n]) > 0.01:
                    moved.append((r, n, float(np.linalg.norm(a[n] - b[n]))))
    print(f"residues with different atom-name sets: {len(diffs)}")
    for r, oa, ob in diffs[:14]:
        print(f"   res {r}: only before: {' '.join(oa) or '-'} | only after: {' '.join(ob) or '-'}")
    if len(diffs) > 14:
        print(f"   ... {len(diffs) - 14} more residues")
    print(f"atoms present in both under the same name: {same}; of those, moved by more than 0.01 A: {len(moved)}"
          + (f" (largest {max(m[2] for m in moved):.2f} A, e.g. residue {max(moved, key=lambda m: m[2])[0]} {max(moved, key=lambda m: m[2])[1]})" if moved else ""))

print("\n== code or notes that mention renaming (first hits) ==")
pat = re.compile(r"rename|normaliz|\bHN\b|\bHB1\b|\bHB3\b|CYSP|CSP\b|atom name|residuetypes", re.I)
for root, dn, fn in os.walk(B):
    for f in sorted(fn):
        if f.endswith((".py", ".md", ".txt", ".sh")):
            p = os.path.join(root, f)
            try:
                hits = [(i + 1, l.strip()[:170]) for i, l in enumerate(open(p, errors="replace")) if pat.search(l)]
            except Exception:
                continue
            if hits and ("rename" in " ".join(h[1].lower() for h in hits) or "normaliz" in " ".join(h[1].lower() for h in hits)):
                print(f"--- {p}: {len(hits)} hits")
                for ln, t in hits[:5]:
                    print(f"   {ln}: {t}")
