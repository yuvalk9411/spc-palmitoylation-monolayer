import numpy as np
import MDAnalysis as mda

def cmean(z, L):
    a = np.angle(np.exp(2j * np.pi * z / L).mean())
    return (a * L / (2 * np.pi)) % L

HALF = 1.5
print("water beads in a 3 nm thick slice at the centre of the vacuum")
u = mda.Universe("water_ref/nvt2.gro")
L = u.dimensions[:3] / 10.0
zw = u.atoms.positions[u.atoms.resnames == "W"][:, 2] / 10.0
zc = (cmean(zw, L[2]) + L[2] / 2) % L[2]
dz = ((zw - zc + L[2] / 2) % L[2]) - L[2] / 2
n = int((np.abs(dz) < HALF).sum())
vol = L[0] * L[1] * 2 * HALF
print(f"pure water slab (final frame, 20 ns run): {n} beads, {n / vol:.3f} per nm^3 ({len(zw)} water beads in total)")

for tag in ("cysp", "cys", "none"):
    u = mda.Universe(f"sim12_{tag}/eq4.gro", f"sim12_{tag}/eqlong.xtc")
    nm, rn = u.atoms.names, u.atoms.resnames
    water = np.where(rn == "W")[0]
    po4 = np.where(np.isin(rn, ["DPPC", "POPG"]) & (nm == "PO4"))[0]
    cs = []
    for ts in u.trajectory[200::20]:
        P = u.atoms.positions / 10.0
        L = ts.dimensions[:3] / 10.0
        mid = P[po4, 2].mean()
        zlo = cmean(P[po4][P[po4, 2] <= mid][:, 2], L[2])
        zup = cmean(P[po4][P[po4, 2] > mid][:, 2], L[2])
        Dv = (zup - zlo) % L[2]
        zc = zlo + Dv / 2
        dz = ((P[water, 2] - zc + L[2] / 2) % L[2]) - L[2] / 2
        cs.append(int((np.abs(dz) < HALF).sum()))
    vol = L[0] * L[1] * 2 * HALF
    print(f"{tag} film, fixed area, 10-50 ns: mean {np.mean(cs):.1f} beads (range {min(cs)}-{max(cs)}), {np.mean(cs) / vol:.3f} per nm^3")
