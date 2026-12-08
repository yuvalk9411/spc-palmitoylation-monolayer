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

TAIL_TERMINALS = {"C4A", "C4B"}

for label, path in FILES.items():
    atoms, box = read_gro(path)
    lipids = {}

    for a in atoms:
        if a["resname"] != "OPPG":
            continue
        key = a["resid"]
        lipids.setdefault(key, {})[a["atomname"]] = a

    extensions = []
    tail_a = []
    tail_b = []
    missing = []

    for resid, lipid in lipids.items():
        if "PO4" not in lipid or not TAIL_TERMINALS.issubset(lipid):
            missing.append(resid)
            continue

        po4_z = lipid["PO4"]["z"]
        dz_a = lipid["C4A"]["z"] - po4_z
        dz_b = lipid["C4B"]["z"] - po4_z

        # The box is periodic in z. Use the nearest-image displacement.
        dz_a -= box[2] * np.round(dz_a / box[2])
        dz_b -= box[2] * np.round(dz_b / box[2])

        tail_a.append(dz_a)
        tail_b.append(dz_b)
        extensions.append((dz_a + dz_b) / 2)

    print(f"\n{label}:")
    print(f"  OPPG residues: {len(lipids)}")
    print(f"  Complete lipids analyzed: {len(extensions)}")
    print(f"  Missing required beads: {len(missing)}")

    for name, values in [
        ("C4A minus PO4 z", tail_a),
        ("C4B minus PO4 z", tail_b),
        ("Mean terminal z minus PO4 z", extensions),
    ]:
        values = np.array(values)
        if len(values) == 0:
            print(f"  {name}: no data")
            continue
        print(
            f"  {name}: mean={values.mean():.4f} nm, "
            f"SD={values.std():.4f} nm, "
            f"range={values.min():.4f} to {values.max():.4f} nm"
        )
