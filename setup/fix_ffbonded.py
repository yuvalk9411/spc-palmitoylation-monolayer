import os, re, subprocess

ITP = os.path.abspath("m3_lipids/ITPs")
OUT = "build_monolayer"
NT = 12
FFB = "martini_v3.0.0_ffbonded_v2.itp"

# 1. verify the diagnosis
txt = open(os.path.join(ITP, FFB), errors="replace").read()
for name in ("a_C4_C4_C4_def", "a_GL_C1_C4_glyc", "a_C1_C4_C4_def"):
    print(f"{name}: {'defined' if name in txt else 'NOT defined'} in {FFB}")
if "a_C4_C4_C4_def" not in txt:
    raise SystemExit("diagnosis wrong - paste this output")

# 2. patch topology
top = f"{OUT}/lipid_monolayer.top"
lines = open(top).read().splitlines()
if not any(FFB in l for l in lines):
    idx = next(i for i, l in enumerate(lines) if "martini_v3.0.0.itp" in l)
    lines.insert(idx + 1, f'#include "{ITP}/{FFB}"')
    open(top, "w").write("\n".join(lines) + "\n")
    print("\nadded ffbonded include to", top)
print("include order now:")
for l in lines:
    if l.startswith("#include"):
        print("  ", os.path.basename(l.split('"')[1]))

# 3. patch the build script so a rebuild is correct too
bs = open("build_monolayer.py").read()
if FFB not in bs:
    bs = bs.replace('"martini_v3.0.0.itp", "martini_v3.0.0_phospholipids_PC_v2.itp",',
                    f'"martini_v3.0.0.itp", "{FFB}", "martini_v3.0.0_phospholipids_PC_v2.itp",')
    open("build_monolayer.py", "w").write(bs)
    print("patched build_monolayer.py")

# 4. rerun grompp + minimization on the SAME coordinates
for ext in ("tpr", "gro", "log", "edr", "trr"):
    p = f"{OUT}/em.{ext}"
    if os.path.exists(p):
        os.remove(p)
print("\n== grompp ==")
g = subprocess.run(["gmx", "grompp", "-f", f"{OUT}/em.mdp", "-c", f"{OUT}/lipid_monolayer_start.gro",
                    "-p", top, "-o", f"{OUT}/em.tpr", "-po", f"{OUT}/em_out.mdp"],
                   capture_output=True, text=True)
out = (g.stdout + g.stderr).strip().splitlines()
print("\n".join(out[-25:]))
if not os.path.exists(f"{OUT}/em.tpr"):
    raise SystemExit("\ngrompp did not produce em.tpr - paste everything above")

print("\n== minimization ==")
m = subprocess.run(["gmx", "mdrun", "-deffnm", f"{OUT}/em", "-ntmpi", "1", "-ntomp", str(NT)],
                   capture_output=True, text=True)
if m.returncode != 0:
    print("\n".join((m.stdout + m.stderr).strip().splitlines()[-20:]))
for l in open(f"{OUT}/em.log", errors="replace").read().splitlines():
    if re.search(r"converged|Potential Energy|Maximum force|Norm of force|Steepest Descents", l):
        print(l.strip())
