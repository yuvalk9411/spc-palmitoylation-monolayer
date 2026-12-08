import os, re, glob, hashlib, subprocess, datetime

def sh(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    return (r.stdout + r.stderr).strip()

def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def parse_mdp(path):
    d = {}
    for l in open(path, errors="replace"):
        s = l.split(";")[0].strip()
        if "=" in s:
            k, v = s.split("=", 1)
            d[k.strip().replace("_", "-")] = v.strip()
    return d

def molecules(top):
    out, on = [], False
    for l in open(top):
        s = l.split(";")[0].strip()
        if s.startswith("["):
            on = "molecules" in s.lower(); continue
        if on and s and not s.startswith("#"):
            t = s.split(); out.append(f"{t[0]} {t[1]}")
    return out

NOTES = """# METHODS NOTES (edit freely; the script never overwrites this file)

## Reference study and goal
- Reproducing the approach of a published lung-surfactant monolayer simulation study (TO FILL: full citation) with a different goal:
  effect of SP-C palmitoylation on a DPPC:POPG:cholesterol 8:2:1 monolayer under compression/expansion.
- Reference conditions used as targets: 310 K; 8:2:1 DPPC:POPG:cholesterol; ~1 SP-C per ~120 lipids; semi-isotropic coupling
  (lateral compressibility 5e-5 bar^-1, normal 0) for compression/expansion at applied lateral pressures of 10, 2, -10, -16 bar (50 ns each);
  constant-volume production at selected areas; their box was ~35 x 35 x 50 nm.

## Force field and parameters
- Martini 3.0.0 (core file martini_v3.0.0.itp; identical to the earlier project copy, 0 differing lines).
- Lipids: M3-Lipid-Parameters repository (Pedersen et al., ACS Cent. Sci. 2025, doi 10.1021/acscentsci.5c00755): DPPC (phospholipids_PC_v2),
  POPG (phospholipids_PG_v2), plus martini_v3.0.0_ffbonded_v2.itp. Cholesterol: martini_v3.0.0_sterols_v1.itp (Martini 3 cholesterol v1.0, April 2023,
  Borges-Araujo et al.). Ions v1, solvents v1 (W = Martini water). Commit hash of the repository: see METHODS_AUTO.md.
- Palmitoyl cysteine (CYSP): Martini 3 lipidation parameters (archive in spc_monolayer/lipidation_parameters; TO FILL: citation of that archive).
  Bonds, angles and dihedrals in the protein topology were compared line by line with the source force-field file: identical.

## Protein model
- Porcine SP-C, PDB 1SPF (20 NMR models, solved in chloroform/methanol/HCl 32:64:5). Model 11 used as the medoid of the 20 models
  (TO FILL: exact medoid criterion and residue range used, e.g. lowest mean pairwise backbone RMSD).
- Cys5 and Cys6 palmitoylated at all-atom level, then coarse-grained with martinize2 (vermouth 0.15.0), force field martini3001 with the
  lipidation force field and a CHARMM36-to-Martini mapping. A wrapper (spc_monolayer/martinize2_cysp.py) adds CYSP to vermouth's list of protein residues.
  TO RESOLVE: how the all-atom palmitoyl groups were attached and hydrogenated (project log lists this as unresolved).
- Secondary structure: DSSP (mkdssp) on model 11: residues 1-8 coil, 9-34 helix, 35 coil (string CCCCCCCCHHHHHHHHHHHHHHHHHHHHHHHHHHC),
  passed to martinize2 with -ss. Termini charged (default). Net charge +3.
- Palmitoylated protein: 79 beads. Non-palmitoylated control: same input with the palmitoyl atoms removed and CYSP renamed CYS: 71 beads,
  identical to the palmitoylated topology outside residues 5 and 6.
- Earlier model-11 builds ran martinize2 without secondary-structure information (no helix restraints); the helix-restrained topologies in proteins/ replace them.

## System construction (12 x 12 x 16 nm)
- insane builds a 12 x 12 x 10 nm DPPC:POPG:CHOL (8:2:1) bilayer in Martini water, 0.6 nm^2 per lipid, 0.15 M NaCl; ion names changed to Martini 3 (NA, CL).
- Cholesterol: insane's Martini 2 geometry (8 beads) was extended with the ninth bead (R6, a virtual site rebuilt by GROMACS) and relaxed by minimization.
- The two leaflets were separated by a 6 nm vacuum gap; water above and below joins through the periodic boundary (water slab with a monolayer on each face).
- Proteins: 2 per monolayer (4 per box), helix axis in the film plane, helix center 0.8 nm below the PO4 plane, palmitoyl groups oriented toward the lipid tails;
  lower-leaflet proteins by a proper 180-degree rotation. Lipids with a bead within 0.40 nm, and water/ions within 0.35 nm (minimum image), of a protein bead were removed;
  random ions removed to neutralize (seed 2026). Final counts for each system: see METHODS_AUTO.md.
- Protein-free control built from the same base lipid layout.

## Simulation protocol so far
- Minimization: steepest descent (-DFLEXIBLE -DLIPID_PTM_DIHEDRAL), 10,001 steps then 20,001 more, final max force ~162 kJ/mol/nm (cysp).
- Equilibration (NVT): 2 fs 10 ps, 5 fs 50 ps, 10 fs 500 ps, 10 fs 5 ns; v-rescale 310 K, membrane and solvent coupled separately (tau 1 ps);
  reaction-field (epsilon_r 15), 1.1 nm cutoffs, potential-shift Verlet; random seed 2026. All parameters: METHODS_AUTO.md.
- Hardware: laptop CPU only, 1 MPI rank x 6 OpenMP threads (fastest of the layouts tested; 12 threads in one rank was ~180x slower).

## Validation done so far
- Protein: bead/charge counts; one connected molecule; backbone-bead positions match the all-atom backbone (RMSD 0.002 nm in the helix; this mainly confirms
  the right model was mapped); bonded energies of the minimized structure (helix backbone dihedral energy ~0.2 kJ/mol per term); palmitoyl parameters identical to source.
- System: composition ratio after insertion (DPPC:POPG:CHOL = 268:67:35); zero net charge; no lipid flips in 5 ns; temperatures 309.7 K (membrane) and 310.4 K (solvent).
- Speed benchmark (20 fs, CPU): 5,391 beads 3,971 ns/day; 21,564 beads 1,111; 48,519 beads 487; 86,256 beads 288.

## Known limitations / open issues (state these)
1. 1SPF was solved in an organic solvent mixture; residues 1-8 (including palmitoylated Cys5 and Cys6) are disordered, so the starting N-terminal conformation is one of many.
2. Martini fixes the assigned secondary structure: the helix cannot unfold.
3. Cholesterol started from Martini 2 geometry (relaxed by minimization).
4. Lipids were removed around each protein, shifting local composition slightly.
5. A 12 nm box is far smaller than the reference's ~35 nm box: buckling/collapse is not expected to be reproduced; results are limited to compression/expansion of a flat film.
6. The two monolayers in one box share water and ions: not independent replicas; independent replicas need separate runs with different seeds.
7. Starting orientation and depth of SP-C were chosen by us and are the same for both models; a second starting orientation is planned.
8. The 20 fs time step is not validated yet (equilibration used 10 fs).
9. TO CHECK: whether the lipidation parameter authors recommend enabling LIPID_PTM_DIHEDRAL (we use it).
10. TO DECIDE: barostat for compression runs (reference used Berendsen; C-rescale is the alternative).
11. Surface pressure requires a reference surface tension from a pure water slab simulated the same way (not done yet).
12. Temperature 310 K follows the reference; DPPC phase behavior near this temperature depends on the model (TO FILL: support from the lipidome paper).
"""

if not os.path.exists("METHODS_NOTES.md"):
    open("METHODS_NOTES.md", "w").write(NOTES)
    print("created METHODS_NOTES.md")
else:
    print("METHODS_NOTES.md exists; left unchanged (edit it yourself, or paste new items from chat)")

o = []
add = o.append
add(f"# METHODS (auto-generated {datetime.datetime.now():%Y-%m-%d %H:%M}) - regenerated each run; do not edit\n")
add("## Software and hardware")
add("```")
add(sh("gmx --version | grep -E 'GROMACS version|Precision|SIMD instructions'"))
add(sh("/home/USER/miniconda3/envs/martinize2/bin/martinize2 --version 2>&1 | tail -n 1"))
add(sh("/home/USER/miniconda3/envs/insane/bin/pip show insane 2>&1 | head -n 2"))
add(sh("python3 --version; python3 -c 'import numpy; print(\"numpy\", numpy.__version__)'"))
add(sh("lscpu | grep 'Model name'; uname -sr"))
add("m3_lipids: " + sh("git -C m3_lipids log -1 --format='commit %H, %cd' 2>&1"))
add("```\n")

add("## Checksums of key input files (md5)")
add("```")
files = ["spc_monolayer/structures/1SPF.pdb", "spc_monolayer/validation/model11_cysp_name_test/model11_normalized.pdb",
         "spc_monolayer/lipidation_parameters/force_fields/martini3001/lipidated_cysteines.ff",
         "proteins/cysp/molecule_0.itp", "proteins/cys/molecule_0.itp", "proteins/cysp/cysp_CG.pdb", "proteins/cys/cys_CG.pdb",
         "m3_lipids/ITPs/martini_v3.0.0.itp", "m3_lipids/ITPs/martini_v3.0.0_ffbonded_v2.itp",
         "m3_lipids/ITPs/martini_v3.0.0_phospholipids_PC_v2.itp", "m3_lipids/ITPs/martini_v3.0.0_phospholipids_PG_v2.itp",
         "m3_lipids/ITPs/martini_v3.0.0_sterols_v1.itp", "m3_lipids/ITPs/martini_v3.0.0_ions_v1.itp", "m3_lipids/ITPs/martini_v3.0.0_solvents_v1.itp"]
for f in files:
    add(f"{md5(f) if os.path.exists(f) else 'MISSING':<34} {f}")
add("```\n")

add("## Protein build provenance (header of proteins/*/molecule_0.itp)")
for tag in ("cysp", "cys"):
    p = f"proteins/{tag}/molecule_0.itp"
    if os.path.exists(p):
        add(f"**{tag}**\n```")
        for l in open(p, errors="replace"):
            if l.lower().startswith("[ moleculetype"):
                break
            if l.startswith(";") and not re.search(r"Souza|Kroon|Please cite|Grunewald", l):
                add(l.rstrip())
        add("```")
if os.path.exists("m3_lipids/ITPs/martini_v3.0.0_sterols_v1.itp"):
    add("Cholesterol topology header:\n```")
    add("\n".join(open("m3_lipids/ITPs/martini_v3.0.0_sterols_v1.itp", errors="replace").read().splitlines()[:3]))
    add("```")
add("")

for d in sorted(glob.glob("sim12_*")):
    if not os.path.isdir(d):
        continue
    add(f"## System {d}")
    if os.path.exists(f"{d}/system.top"):
        add("molecules: " + ", ".join(molecules(f"{d}/system.top")))
    if os.path.exists(f"{d}/start.gro"):
        L = open(f"{d}/start.gro").read().splitlines()
        add(f"start: {L[1].strip()} beads, box {' x '.join(L[-1].split()[:3])} nm")
    stages = [s for s in ("em", "em2", "eq1", "eq2", "eq3", "eq4") if os.path.exists(f"{d}/{s}.mdp")]
    if "eq4" in stages:
        ref = parse_mdp(f"{d}/eq4_out.mdp") if os.path.exists(f"{d}/eq4_out.mdp") else parse_mdp(f"{d}/eq4.mdp")
        add("\nResolved parameters of the last equilibration stage (eq4, from grompp's mdout):\n```")
        for k in ("integrator", "dt", "nsteps", "tcoupl", "tc-grps", "tau-t", "ref-t", "pcoupl", "coulombtype", "epsilon-r", "epsilon-rf",
                  "rcoulomb", "vdwtype", "vdw-modifier", "rvdw", "cutoff-scheme", "nstlist", "constraints", "constraint-algorithm", "define", "gen-vel", "gen-seed"):
            if k in ref:
                add(f"{k} = {ref[k]}")
        add("```")
        add("Differences in the other stages:\n```")
        for s in stages:
            if s == "eq4":
                continue
            m = parse_mdp(f"{d}/{s}.mdp")
            diff = {k: v for k, v in m.items() if ref.get(k) != v and k in ("integrator", "dt", "nsteps", "define", "emtol", "emstep", "gen-vel", "continuation")}
            add(f"{s}: {diff}")
        add("```")
    for s in ("em", "em2"):
        if os.path.exists(f"{d}/{s}.log"):
            hits = [l.strip() for l in open(f"{d}/{s}.log", errors="replace") if re.search(r"Potential Energy|Maximum force|did not converge|converged", l)]
            add(f"{s}: " + " | ".join(hits[-3:]))
    for s in ("eq1", "eq2", "eq3", "eq4"):
        if os.path.exists(f"{d}/{s}.log"):
            hits = [l.strip() for l in open(f"{d}/{s}.log", errors="replace") if l.startswith("Performance:")]
            add(f"{s}: {hits[0] if hits else 'no performance line'}")
    for f in (f"{d}_build.log", f"{d}_equil.log"):
        pass
    add("")

if os.path.exists("PROJECT_LOG.md"):
    add("## PROJECT_LOG.md (appended automatically by the build scripts)\n")
    add(open("PROJECT_LOG.md", errors="replace").read())

open("METHODS_AUTO.md", "w").write("\n".join(o) + "\n")
print("wrote METHODS_AUTO.md (%d lines)" % len(o))
