import os, re, sys, math, subprocess
import numpy as np

INSANE = "/home/USER/miniconda3/envs/insane/bin/insane"
ITP = os.path.abspath("m3_lipids/ITPs")
NT = 6
CASES = [("DPPC", 323.15, (0.5579, 0.0054), (4.0361, 0.1039), 0.631),
         ("DPPC", 333.15, (0.5863, 0.0036), (3.8408, 0.0896), 0.650),
         ("POPG", 303.15, (0.5975, 0.0054), (3.8873, 0.1519), 0.643),
         ("POPG", 323.15, (0.6339, 0.0044), (3.7143, 0.1081), 0.684),
         ("DPPC", 310.0, None, None, None)]
INC = {"DPPC": "martini_v3.0.0_phospholipids_PC_v2.itp", "POPG": "martini_v3.0.0_phospholipids_PG_v2.itp"}
only = sys.argv[1:]          # optional: names like DPPC_323 to run a subset
summary = []

def mdp(T, dt, nsteps, first, xtc):
    return f"""include = -I{ITP}
integrator = md
dt = {dt}
nsteps = {nsteps}
cutoff-scheme = Verlet
nstlist = 20
pbc = xyz
coulombtype = reaction-field
rcoulomb = 1.1
epsilon_r = 15
epsilon_rf = 0
vdwtype = cutoff
vdw-modifier = potential-shift-verlet
rvdw = 1.1
tcoupl = v-rescale
tc-grps = Membrane Solvent
tau_t = 1.0 1.0
ref_t = {T} {T}
pcoupl = c-rescale
pcoupltype = semiisotropic
tau_p = 4.0
ref_p = 1.0 1.0
compressibility = 3e-4 3e-4
gen_vel = {'yes' if first else 'no'}
gen_temp = {T}
gen_seed = 7
continuation = {'no' if first else 'yes'}
nstcalcenergy = 100
nstenergy = 1000
nstlog = 500000
nstxout-compressed = {xtc}
"""

def run(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, **kw)

for lip, T, apl_t, dhh_t, apl_exp in CASES:
    tag = f"{lip}_{int(round(T))}"
    if only and tag not in only:
        continue
    D = f"bilayer_test/{tag}"
    os.makedirs(D, exist_ok=True)
    if not os.path.exists(f"{D}/prod.gro"):
        raw = f"{D}/raw.gro"
        if not os.path.exists(raw):
            cmd = [INSANE, "-o", raw, "-p", f"{D}/unused.top", "-pbc", "rectangular", "-x", "8", "-y", "8", "-z", "10",
                   "-a", "0.64", "-l", lip, "-sol", "W"] + (["-salt", "0"] if lip == "POPG" else [])
            r = run(cmd)
            if not os.path.exists(raw):
                raise SystemExit(f"{tag}: insane failed:\n" + (r.stdout + r.stderr)[-600:])
        L = open(raw).read().splitlines()
        rows = []
        for l in L[2:-1]:
            rn, an = l[5:10].strip(), l[10:15].strip()
            rn = {"NA+": "NA", "CL-": "CL"}.get(rn, rn)
            an = {"NA+": "NA", "CL-": "CL"}.get(an, an)
            rows.append((l[0:5], rn, an, l[20:]))
        nres = {}
        prev = None
        for r_ in rows:
            if (r_[0], r_[1]) != prev:
                nres[r_[1]] = nres.get(r_[1], 0) + 1
                prev = (r_[0], r_[1])
        print(f"{tag}: residues {nres}", flush=True)
        if nres.get(lip) != 200:
            raise SystemExit(f"{tag}: expected 200 {lip}, got {nres.get(lip)} - paste this")
        if lip == "POPG" and nres.get("NA") != 200:
            raise SystemExit(f"{tag}: expected 200 NA counterions, got {nres.get('NA')} - paste this and I will add them differently")
        with open(f"{D}/start.gro", "w") as f:
            f.write(f"{lip} bilayer\n{len(rows)}\n")
            n = 0
            for i, (num, rn, an, rest) in enumerate(rows, 1):
                n += 1
                f.write(f"{num}{rn:<5s}{an:>5s}{n % 100000:5d}{rest[0:24]}\n")
            f.write(L[-1] + "\n")
        mem = [i + 1 for i, r_ in enumerate(rows) if r_[1] not in ("W", "NA", "CL")]
        sol = [i + 1 for i, r_ in enumerate(rows) if r_[1] in ("W", "NA", "CL")]
        with open(f"{D}/index.ndx", "w") as f:
            for name, idx in (("Membrane", mem), ("Solvent", sol)):
                f.write(f"[ {name} ]\n")
                for k in range(0, len(idx), 15):
                    f.write(" ".join(str(i) for i in idx[k:k + 15]) + "\n")
        with open(f"{D}/system.top", "w") as f:
            for inc in ["martini_v3.0.0.itp", "martini_v3.0.0_ffbonded_v2.itp", INC[lip],
                        "martini_v3.0.0_ions_v1.itp", "martini_v3.0.0_solvents_v1.itp"]:
                f.write(f'#include "{ITP}/{inc}"\n')
            f.write(f"\n[ system ]\n{lip} bilayer\n\n[ molecules ]\n")
            for name in ("DPPC", "POPG", "W", "NA", "CL"):
                if nres.get(name):
                    f.write(f"{name:<6s} {nres[name]}\n")
        open(f"{D}/em.mdp", "w").write(f"include = -I{ITP}\nintegrator = steep\nnsteps = 5000\nemtol = 100\nemstep = 0.001\ncutoff-scheme = Verlet\nnstlist = 20\npbc = xyz\n"
                                        "coulombtype = reaction-field\nrcoulomb = 1.1\nepsilon_r = 15\nepsilon_rf = 0\nvdwtype = cutoff\nvdw-modifier = potential-shift-verlet\nrvdw = 1.1\n")
        prev_gro, prev_cpt = f"{D}/start.gro", None
        stages = [("em", None, None, None), ("a", 0.002, 5000, 0), ("b", 0.005, 10000, 0), ("eq", 0.010, 5000000, 0), ("prod", 0.010, 10000000, 10000)]
        for name, dt, ns, xtc in stages:
            if name != "em":
                open(f"{D}/{name}.mdp", "w").write(mdp(T, dt, ns, name == "a", xtc))
            args = ["gmx", "grompp", "-f", f"{D}/{name}.mdp", "-c", prev_gro, "-p", f"{D}/system.top", "-n", f"{D}/index.ndx",
                    "-o", f"{D}/{name}.tpr", "-po", f"{D}/{name}_out.mdp"]
            if prev_cpt and os.path.exists(prev_cpt):
                args += ["-t", prev_cpt]
            g = run(args)
            if not os.path.exists(f"{D}/{name}.tpr"):
                print("\n".join((g.stdout + g.stderr).strip().splitlines()[-15:]))
                raise SystemExit(f"{tag}: grompp failed at {name}")
            print(f"{tag}: {name} ...", flush=True)
            r = run(["gmx", "mdrun", "-deffnm", f"{D}/{name}", "-ntmpi", "1", "-ntomp", str(NT)])
            if not os.path.exists(f"{D}/{name}.gro"):
                print("\n".join((r.stdout + r.stderr).strip().splitlines()[-15:]))
                raise SystemExit(f"{tag}: mdrun failed at {name}")
            prev_gro, prev_cpt = f"{D}/{name}.gro", f"{D}/{name}.cpt"

    # ---- analysis of the 100 ns production run
    xvg = f"{D}/prod_box.xvg"
    if os.path.exists(xvg):
        os.remove(xvg)
    run(["gmx", "energy", "-f", f"{D}/prod.edr", "-o", xvg], input="Box-X\nBox-Y\nBox-Z\n\n")
    hdr, rows_ = [], []
    for l in open(xvg):
        if l.startswith("@ s"):
            hdr.append(l.split('"')[1])
        elif not l.startswith(("#", "@")) and l.strip():
            rows_.append([float(x) for x in l.split()])
    A = np.array(rows_)
    apl = A[:, hdr.index("Box-X") + 1] * A[:, hdr.index("Box-Y") + 1] / 100.0
    b = [x.mean() for x in np.array_split(apl, 5)]
    apl_m, apl_e = apl.mean(), np.std(b, ddof=1) / math.sqrt(5)
    import MDAnalysis as mda
    u = mda.Universe(f"{D}/prod.gro", f"{D}/prod.xtc")
    po4 = np.where(u.atoms.names == "PO4")[0]
    d = []
    for ts in u.trajectory:
        z = u.atoms.positions[po4, 2] / 10.0
        bz = ts.dimensions[2] / 10.0
        c = (np.angle(np.exp(2j * np.pi * z / bz).mean()) * bz / (2 * np.pi))
        dz = z - c
        dz -= bz * np.round(dz / bz)
        d.append(dz[dz > 0].mean() - dz[dz < 0].mean())
    d = np.array(d)
    bd = [x.mean() for x in np.array_split(d, 5)]
    dhh_m, dhh_e = d.mean(), np.std(bd, ddof=1) / math.sqrt(5)
    summary.append((tag, apl_m, apl_e, apl_t, dhh_m, dhh_e, dhh_t, apl_exp))
    print(f"{tag}: APL {apl_m:.4f} +/- {apl_e:.4f} nm^2 | PO4-PO4 {dhh_m:.3f} +/- {dhh_e:.3f} nm", flush=True)

print(f"\n{'case':<12}{'APL (this work)':>20}{'APL benchmark sim':>20}{'APL experiment':>16}{'PO4-PO4 (this work)':>24}{'DHH benchmark sim':>20}")
for tag, am, ae, at, dm, de, dt_, ax in summary:
    print(f"{tag:<12}{am:>12.4f} +/- {ae:.4f}{(f'{at[0]:.4f} +/- {at[1]:.4f}' if at else 'n/a'):>20}{(f'{ax:.3f}' if ax else 'n/a'):>16}"
          f"{dm:>14.3f} +/- {de:.3f}{(f'{dt_[0]:.3f} +/- {dt_[1]:.3f}' if dt_ else 'n/a'):>20}")
print("\nnote: this work's PO4-PO4 distance is the mean separation of the two leaflets' phosphate beads; the benchmark's DHH may be defined from density-profile peaks (see its SI).")
