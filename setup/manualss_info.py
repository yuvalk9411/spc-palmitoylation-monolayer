import os, re, shutil, subprocess

M2 = "/home/USER/miniconda3/envs/martinize2/bin/martinize2"
D = "spc_monolayer/validation/full_structure/manualSS_run"

print("== full header of manualSS_run/molecule_0.itp (all comment lines before [ moleculetype ]) ==")
for l in open(f"{D}/molecule_0.itp", errors="replace"):
    if l.strip().lower().startswith("[ moleculetype"):
        break
    if l.startswith(";") and "Souza" not in l and "Kroon" not in l and "cite" not in l.lower():
        print(l.rstrip())

print(f"\n== files in {D} ==")
for f in sorted(os.listdir(D)):
    print(f"{os.path.getsize(os.path.join(D, f)):>9}  {f}")

print("\n== any script, history or notes mentioning -ss or secondary structure (spc_monolayer, depth 3) ==")
for root, dn, fn in os.walk("spc_monolayer"):
    if root.count(os.sep) > 3:
        continue
    for f in fn:
        if f.endswith((".sh", ".py", ".txt", ".md", ".log")) or f.startswith("README"):
            p = os.path.join(root, f)
            try:
                for i, l in enumerate(open(p, errors="replace")):
                    if re.search(r"-ss\b|secondary|dssp|HHHH", l, re.I) and i < 5000:
                        print(f"{p}:{i+1}: {l.strip()[:150]}")
                        break
            except Exception:
                pass

print("\n== martinize2 -h: lines about -ss and -dssp ==")
h = subprocess.run([M2, "-h"], capture_output=True, text=True, timeout=120)
txt = (h.stdout + h.stderr).splitlines()
for i, l in enumerate(txt):
    if re.search(r"^\s*-ss\b|^\s*-dssp\b|^\s*-elastic\b|^\s*-collagen", l):
        print("\n".join(x.rstrip() for x in txt[i:i + 8]))
        print("   ...")

print("\n== DSSP executable ==")
print("dssp:", shutil.which("dssp") or "no", "| mkdssp:", shutil.which("mkdssp") or "no")
for p in ("/home/USER/miniconda3/envs/martinize2/bin/mkdssp", "/home/USER/miniconda3/envs/martinize2/bin/dssp"):
    print(p, "exists" if os.path.exists(p) else "absent")
