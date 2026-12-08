import os, re, subprocess

INS = "/home/USER/miniconda3/envs/insane/bin/insane"

print("== insane -h (option lines only) ==")
try:
    r = subprocess.run([INS, "-h"], capture_output=True, text=True)
    txt = (r.stdout + r.stderr).splitlines()
    for l in txt:
        if re.match(r"^\s*-", l) or "usage" in l.lower() or "version" in l.lower():
            print(l[:120])
except Exception as e:
    print("could not run insane:", e)

print("\n== Which lipids insane knows (search its package for DPPC/POPG/CHOL/OPPG) ==")
base = "/home/USER/miniconda3/envs/insane"
shown = 0
for dp, dn, fn in os.walk(base):
    if "site-packages" not in dp and not dp.endswith("/bin"):
        continue
    for f in fn:
        if f.endswith((".py", ".json", ".lib", ".txt", "")) and "insane" in (dp + f).lower():
            p = os.path.join(dp, f)
            try:
                L = open(p, errors="replace").read().splitlines()
            except Exception:
                continue
            hits = [l.strip() for l in L if re.search(r"\b(DPPC|POPG|CHOL|OPPG)\b", l)]
            if hits and shown < 6:
                print(f"--- {p} ({len(hits)} matching lines) ---")
                for h in hits[:6]:
                    print("  ", h[:110])
                shown += 1
if shown == 0:
    print("no matches found")

print("\n== Your existing .mdp files ==")
for f in ("mdp/em.mdp", "mdp/nvt.mdp", "mdp/npt.mdp"):
    print(f"--- {f} ---")
    print(open(f, errors="replace").read())

print("== Benchmark monolayer geometry (nvt_500.gro) ==")
L = open("monolayer/nvt_500.gro", errors="replace").read().splitlines()
print("atoms:", L[1].strip(), " box:", L[-1].strip())
