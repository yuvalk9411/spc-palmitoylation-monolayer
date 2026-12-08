import numpy as np

for label, path in (("built", "sim12_cysp/start.gro"), ("equilibrated 50 ns", "sim12_cysp/eqlong.gro")):
    L = open(path).read().splitlines()
    n = int(L[1])
    box = [float(x) for x in L[-1].split()[:3]]
    z = np.array([float(l[36:44]) for l in L[2:2 + n] if l[5:10].strip() == "W"]) % box[2]
    area = box[0] * box[1]
    h, _ = np.histogram(z, bins=int(round(box[2])), range=(0, box[2]))
    print(f"\n{label}: {len(z)} water beads; density (beads/nm^3) per 1 nm slice of z")
    for i, c in enumerate(h):
        d = c / area
        print(f"  z {i:2d}-{i + 1:2d} nm: {d:5.2f} {'#' * int(round(d * 2))}")
