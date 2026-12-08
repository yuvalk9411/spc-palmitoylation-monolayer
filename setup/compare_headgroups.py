import numpy as np

FILES = {
    "0 ps": "monolayer/em_posres100.gro",
    "5 ps": "/tmp/monolayer_5ps.gro",
}

def read_gro(path):
    with open(path) as f:
        lines = f.readlines()

    n = int(lines[1].split()[0])
    atoms = []

    for line in lines[2:2+n]:
        atoms.append({
            "resid": int(line[0:5]),
            "resname": line[5:10].strip(),
            "atomname": line[10:15].strip(),
            "x": float(line[20:28]),
            "y": float(line[28:36]),
            "z": float(line[36:44]),
        })

    box = np.array([float(v) for v in lines[2+n].split()[:3]])
    return atoms, box

structures = {name: read_gro(path) for name, path in FILES.items()}

for name, (atoms, box) in structures.items():
    heads = [a for a in atoms
             if a["resname"] == "OPPG" and a["atomname"] == "PO4"]
    z = np.array([a["z"] for a in heads])

    print(f"\n{name}:")
    print(f"  PO4 beads: {len(heads)}")
    print(f"  Mean z:    {z.mean():.4f} nm")
    print(f"  SD z:      {z.std():.4f} nm")
    print(f"  Min–max z: {z.min():.4f}–{z.max():.4f} nm")

atoms0, box0 = structures["0 ps"]
atoms5, box5 = structures["5 ps"]

def headgroup_map(atoms):
    return {
        (a["resid"], a["resname"], a["atomname"]):
            np.array([a["x"], a["y"], a["z"]])
        for a in atoms
        if a["resname"] == "OPPG" and a["atomname"] == "PO4"
    }

h0 = headgroup_map(atoms0)
h5 = headgroup_map(atoms5)
common = sorted(set(h0) & set(h5))

if len(common) != len(h0) or len(common) != len(h5):
    print("\nWARNING: Headgroup identifiers differ; skipping displacement comparison.")
else:
    delta = np.array([h5[k] - h0[k] for k in common])
    # Minimum-image displacement in the periodic x/y directions.
    for axis in (0, 1):
        delta[:, axis] -= box0[axis] * np.round(delta[:, axis] / box0[axis])

    distance = np.linalg.norm(delta, axis=1)
    print("\nHeadgroup displacement, 0 to 5 ps:")
    print(f"  Matched PO4 beads: {len(common)}")
    print(f"  Mean displacement: {distance.mean():.4f} nm")
    print(f"  Median:            {np.median(distance):.4f} nm")
    print(f"  Maximum:           {distance.max():.4f} nm")
    print(f"  Mean |delta z|:    {np.abs(delta[:, 2]).mean():.4f} nm")
