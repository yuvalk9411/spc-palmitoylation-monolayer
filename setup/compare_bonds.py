import numpy as np

FILES = {
    "0 ps": "monolayer/em_posres100.gro",
    "5 ps": "/tmp/monolayer_5ps.gro",
}

BONDS = [
    ("GL0", "PO4", 0.360),
    ("PO4", "GL1", 0.420),
    ("GL1", "GL2", 0.312),
    ("GL1", "C1A", 0.470),
    ("C1A", "C2A", 0.470),
    ("C2A", "C3A", 0.470),
    ("C3A", "C4A", 0.470),
    ("GL2", "C1B", 0.470),
    ("C1B", "D2B", 0.470),
    ("D2B", "C3B", 0.470),
    ("C3B", "C4B", 0.470),
]

def read_gro(path):
    with open(path) as f:
        lines = f.readlines()

    n = int(lines[1].strip())
    atoms = {}

    for line in lines[2:2+n]:
        resid = int(line[0:5])
        resname = line[5:10].strip()
        atomname = line[10:15].strip()
        xyz = np.array([
            float(line[20:28]),
            float(line[28:36]),
            float(line[36:44]),
        ])
        if resname == "OPPG":
            atoms.setdefault(resid, {})[atomname] = xyz

    box = np.array([float(v) for v in lines[2+n].split()[:3]])
    return atoms, box

for label, path in FILES.items():
    lipids, box = read_gro(path)
    print(f"\n{label}: {len(lipids)} OPPG lipids")

    for a, b, target in BONDS:
        lengths = []

        for lipid in lipids.values():
            if a not in lipid or b not in lipid:
                continue

            delta = lipid[b] - lipid[a]
            delta -= box * np.round(delta / box)
            lengths.append(np.linalg.norm(delta))

        lengths = np.array(lengths)

        if len(lengths) == 0:
            print(f"  {a}-{b}: no matching pairs")
            continue

        print(
            f"  {a:4s}-{b:4s} target={target:.3f} nm | "
            f"mean={lengths.mean():.4f} | "
            f"SD={lengths.std():.4f} | "
            f"range={lengths.min():.4f}-{lengths.max():.4f} nm | "
            f"N={len(lengths)}"
        )
