import os, re, math, time
import numpy as np

print("== files that may document the palmitoylation ==")
for root, dn, fn in os.walk("spc_monolayer"):
    for f in sorted(fn):
        if re.search(r"palm|cysp|model_?0?1|model_?11|normalized|README|\.md$", f, re.I) and not f.startswith("#"):
            p = os.path.join(root, f)
            if f.endswith((".pdb", ".md", ".txt", ".py", ".sh", ".map", ".log")):
                print(f"{time.strftime('%m-%d %H:%M', time.localtime(os.path.getmtime(p)))} {os.path.getsize(p):>9}  {p}")

print("\n== text files mentioning Avogadro, hydrogens, or 'palmitoyl' (first hits per file) ==")
for root, dn, fn in os.walk("spc_monolayer"):
    for f in fn:
        p = os.path.join(root, f)
        if f.endswith((".md", ".txt", ".py", ".sh", ".log")) and os.path.getsize(p) < 5_000_000:
            try:
                hits = [(i + 1, l.strip()[:160]) for i, l in enumerate(open(p, errors="replace")) if re.search(r"avogadro|openbabel|obabel|hydrogen|palmitoyl|thioester", l, re.I)]
            except Exception:
                continue
            if hits:
                print(f"--- {p}: {len(hits)} matching lines")
                for ln, t in hits[:6]:
                    print(f"   {ln}: {t}")

log = "spc_monolayer/AI_CODE_DEVELOPMENT_LOG.md"
if os.path.exists(log):
    print(f"\n== section headings in {log} ==")
    for i, l in enumerate(open(log, errors="replace"), 1):
        if l.startswith("#"):
            print(f"  {i}: {l.strip()[:120]}")

print("\n== thioester geometry in the all-atom model 11 input ==")
pdb = "spc_monolayer/validation/model11_cysp_name_test/model11_normalized.pdb"
atoms = []
for l in open(pdb, errors="replace"):
    if l.startswith("ATOM"):
        atoms.append((l[12:16].strip(), l[17:21].strip(), int(l[22:26]), np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])))
by = {}
for n, r, i, x in atoms:
    by.setdefault(i, {})[n] = x
dist = lambda a, b: float(np.linalg.norm(a - b))
def ang(a, b, c):
    v, w = a - b, c - b
    return math.degrees(math.acos(float(v @ w) / (np.linalg.norm(v) * np.linalg.norm(w))))
for res in (5, 6):
    a = by[res]
    print(f"residue {res}: CB-SG {dist(a['CB'], a['SG']):.2f} A, SG-C1 {dist(a['SG'], a['C1']):.2f} A, C1=O1 {dist(a['C1'], a['O1']):.2f} A, C1-C2 {dist(a['C1'], a['C2']):.2f} A; "
          f"angles CB-SG-C1 {ang(a['CB'], a['SG'], a['C1']):.0f}, SG-C1-O1 {ang(a['SG'], a['C1'], a['O1']):.0f}, SG-C1-C2 {ang(a['SG'], a['C1'], a['C2']):.0f}, O1-C1-C2 {ang(a['O1'], a['C1'], a['C2']):.0f} deg")
    chain = [n for n in a if re.fullmatch(r"C([1-9]|1[0-6])|O1", n)]
    others = [(n, r_, i, x) for n, r_, i, x in atoms if not n.startswith("H") and not (i == res and n in chain)]
    best = (9e9, None)
    for n in chain:
        for n2, r2, i2, x2 in others:
            if i2 == res or abs(i2 - res) <= 1:
                continue
            d = dist(a[n], x2)
            if d < best[0]:
                best = (d, f"{n} (res {res}) to {n2} of {r2} {i2}")
    print(f"   closest heavy-atom contact of the palmitoyl chain to a non-neighbour residue: {best[0]:.2f} A ({best[1]})")
    hn = sum(1 for n in a if n.startswith("H") and re.search(r"\d+[ABC]?$", n))
    print(f"   atoms in residue: {len(a)}; hydrogens: {sum(1 for n in a if n.startswith('H'))}")
print("\nTypical thioester values I remember (verify against the CHARMM/CGenFF parameters you used, not against me): C(=O)-S about 1.75-1.8 A, C=O about 1.2 A, C-C about 1.5 A, C-S-C about 100 deg.")
