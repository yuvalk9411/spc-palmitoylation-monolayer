import os, re, shutil, importlib

WANT = ["DPPC", "POPG", "CHOL"]
found = {w: [] for w in WANT}

for dp, dn, fn in os.walk("."):
    for f in fn:
        if f.endswith(".itp") and ("martini" in dp.lower() or "martini" in f.lower() or dp.startswith("./top")):
            p = os.path.join(dp, f)
            try:
                txt = open(p, errors="replace").read().splitlines()
            except Exception:
                continue
            for i, l in enumerate(txt):
                if l.strip().lower().startswith("[ moleculetype"):
                    for nxt in txt[i+1:i+6]:
                        if nxt.strip() and not nxt.strip().startswith(";"):
                            name = nxt.split()[0]
                            if name in WANT:
                                found[name].append(p)
                            break

print("== Lipid definitions found ==")
for w in WANT:
    print(f"{w}: {sorted(set(found[w])) if found[w] else 'NOT FOUND'}")

print("\n== Tools ==")
print("insane (command):", shutil.which("insane") or "not found")
print("gmx:", shutil.which("gmx") or "not found")
for m in ["numpy", "MDAnalysis", "matplotlib", "vermouth"]:
    try:
        mod = importlib.import_module(m)
        print(f"{m}: {getattr(mod, '__version__', 'ok')}")
    except Exception:
        print(f"{m}: not installed")

print("\n== CPU cores ==")
print(os.cpu_count())
