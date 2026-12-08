import os, re, subprocess

OUT = "build_monolayer"
NT_MPI, NT_OMP = 1, 6

# clean partial files from the killed run
for ext in ("log", "edr", "trr", "xtc", "cpt", "gro"):
    p = f"{OUT}/nvt1.{ext}"
    if os.path.exists(p):
        os.remove(p)

print("running 1 ns ...")
r = subprocess.run(["gmx", "mdrun", "-deffnm", f"{OUT}/nvt1", "-ntmpi", str(NT_MPI),
                    "-ntomp", str(NT_OMP)], capture_output=True, text=True)
if r.returncode != 0 or not os.path.exists(f"{OUT}/nvt1.gro"):
    print("\n".join((r.stdout + r.stderr).strip().splitlines()[-20:]))
    raise SystemExit("mdrun failed - paste the lines above")
for l in open(f"{OUT}/nvt1.log", errors="replace"):
    if l.startswith("Performance:"):
        print(l.strip())

# ---- energies, temperature, pressure components
sel = "Temperature\nPres-XX\nPres-YY\nPres-ZZ\n\n"
e = subprocess.run(["gmx", "energy", "-f", f"{OUT}/nvt1.edr", "-o", f"{OUT}/nvt1_energy.xvg"],
                   input=sel, capture_output=True, text=True)
rows, hdr = [], []
for l in open(f"{OUT}/nvt1_energy.xvg"):
    if l.startswith("@ s"):
        hdr.append(l.split('"')[1])
    elif not l.startswith(("#", "@")) and l.strip():
        rows.append([float(x) for x in l.split()])
t_end = rows[-1][0]
half = [r for r in rows if r[0] >= t_end / 2]
cols = {name: i + 1 for i, name in enumerate(hdr)}
avg = lambda name: sum(r[cols[name]] for r in half) / len(half)
print(f"\n== last half of run ({half[0][0]:.0f} to {t_end:.0f} ps), {len(half)} samples ==")
print(f"Temperature: {avg('Temperature'):.1f} K")
gro_end = open(f"{OUT}/nvt1.gro").read().splitlines()
Lz = float(gro_end[-1].split()[2])
pxx, pyy, pzz = avg("Pres-XX"), avg("Pres-YY"), avg("Pres-ZZ")
gamma = (Lz / 2.0) * (pzz - (pxx + pyy) / 2.0) * 0.1   # mN/m, two interfaces
print(f"Pressure components (bar): xx {pxx:.0f}, yy {pyy:.0f}, zz {pzz:.0f}")
print(f"Surface tension per interface (smoke test only): {gamma:.1f} mN/m")

# ---- leaflet integrity
def lipid_dz(path):
    L = open(path).read().splitlines()
    bz = float(L[-1].split()[2])
    out, idx, prev, cur = [], -1, None, None
    res = []
    for l in L[2:-1]:
        key = (l[0:5], l[5:10])
        if key != prev:
            res.append((l[5:10].strip(), {}))
            prev = key
        res[-1][1][l[10:15].strip()] = float(l[36:44])
    head = {"DPPC": "PO4", "POPG": "PO4", "CHOL": "ROH"}
    tail = {"DPPC": "C4A", "POPG": "C4A", "CHOL": "C2"}
    dz = []
    for rn, a in res:
        if rn in head:
            d = a[tail[rn]] - a[head[rn]]
            d -= bz * round(d / bz)
            dz.append(d)
    return dz
d0 = lipid_dz(f"{OUT}/lipid_monolayer_start.gro")
d1 = lipid_dz(f"{OUT}/nvt1.gro")
flips = sum(1 for a, b in zip(d0, d1) if a * b < 0)
print(f"\n== leaflet integrity ==\nlipids checked: {len(d0)}; head-to-tail direction flipped: {flips}")
up = [b for a, b in zip(d0, d1) if a > 0]; dn = [b for a, b in zip(d0, d1) if a < 0]
print(f"mean head-to-tail z: {sum(up)/len(up):.2f} nm ({len(up)} lipids), {sum(dn)/len(dn):.2f} nm ({len(dn)} lipids)")
