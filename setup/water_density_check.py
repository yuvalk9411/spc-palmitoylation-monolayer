import numpy as np

def central(path, center, half, label):
    L = open(path).read().splitlines()
    n = int(L[1])
    box = [float(x) for x in L[-1].split()[:3]]
    z = np.array([float(l[36:44]) for l in L[2:2 + n] if l[5:10].strip() == "W"])
    dz = z - center
    dz -= box[2] * np.round(dz / box[2])
    inside = (np.abs(dz) < half).sum()
    d = inside / (box[0] * box[1] * 2 * half)
    print(f"{label:<34}{d:8.3f} beads/nm^3  (about {d * 72 / 602.2:.3f} g/cm^3 at 72 amu per bead)")
    return d

print(f"central water density (slab middle, within +/-1 nm):\n")
central("water_ref/nvt2.gro", 8.0, 1.0, "pure water slab, 20 ns")
for tag in ("cysp", "cys", "none"):
    central(f"sim12_{tag}/eqlong.gro", 0.0, 1.0, f"{tag} film system, 50 ns")
