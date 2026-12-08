"""Read-only: did each ladder stage start from the final frame of the previous stage?
For every system/replica and stage k = 2..8: compares s{k-1}.gro (final frame of the previous
stage) with frame 0 of s{k}.xtc (start of stage k), minimum-image distance per atom.
Max deviation < ~0.02 nm (file precision) = continued from the previous stage.
Also prints gen_vel / continuation / tinit from each stage's .mdp (new vs carried-over velocities)."""
import os, re, glob
import numpy as np
import MDAnalysis as mda
import warnings
warnings.filterwarnings("ignore")

ROOT = os.path.expanduser("~/gromacs_projects/monolayer_benchmark")

def mdp_flags(path):
    out = {}
    if not os.path.exists(path):
        return "no mdp"
    for ln in open(path, errors="ignore"):
        ln = ln.split(";")[0].strip()
        m = re.match(r"([\w-]+)\s*=\s*(.+)", ln)
        if m:
            k = m.group(1).lower().replace("-", "_")
            if k in ("gen_vel", "continuation", "tinit", "unconstrained_start"):
                out[k] = m.group(2).strip()
    return ", ".join(f"{k}={v}" for k, v in sorted(out.items())) or "(no gen_vel/continuation lines)"

print("Stage-1 velocity settings:")
for sysd in ["sim30_none", "sim30_cys", "sim30_cyspnd"]:
    print(f"  {sysd}/ladder_r1/s1.mdp: {mdp_flags(os.path.join(ROOT, sysd, 'ladder_r1', 's1.mdp'))}")

print("\nsystem        rep        stage  max deviation (nm)  first-frame time (ps)  mdp velocity settings")
summary = []
for sysd in ["sim30_none", "sim30_cys", "sim30_cyspnd"]:
    for rep in ["ladder_r1", "ladder_r2", "ladder_r3"]:
        d = os.path.join(ROOT, sysd, rep)
        for k in range(2, 9):
            prev, tpr, xtc = (os.path.join(d, f"s{k-1}.gro"), os.path.join(d, f"s{k}.tpr"),
                              os.path.join(d, f"s{k}.xtc"))
            flags = mdp_flags(os.path.join(d, f"s{k}.mdp"))
            if not all(os.path.exists(p) for p in (prev, tpr, xtc)):
                missing = [os.path.basename(p) for p in (prev, tpr, xtc) if not os.path.exists(p)]
                print(f"{sysd:13s} {rep:10s} s{k}     missing: {', '.join(missing)}   {flags}")
                continue
            try:
                u = mda.Universe(tpr, xtc)
                ts = u.trajectory[0]
                a = ts.positions.copy()
                b = mda.Universe(prev).atoms.positions
                if len(a) != len(b):
                    print(f"{sysd:13s} {rep:10s} s{k}     atom counts differ ({len(a)} vs {len(b)})")
                    continue
                box = ts.dimensions[:3]
                diff = a - b
                diff -= box * np.round(diff / box)          # minimum image (orthorhombic box)
                dev = np.abs(diff).max() / 10.0             # Angstrom -> nm
                summary.append(dev)
                print(f"{sysd:13s} {rep:10s} s{k}     {dev:10.4f}          {ts.time:12.1f}        {flags}")
            except Exception as e:
                print(f"{sysd:13s} {rep:10s} s{k}     could not read ({e.__class__.__name__}: {e})")

if summary:
    n_cont = sum(v < 0.02 for v in summary)
    print(f"\n{n_cont} of {len(summary)} stage transitions start from the previous stage's final frame "
          f"(max deviation < 0.02 nm).")
