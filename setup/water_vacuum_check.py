import os
import numpy as np
import MDAnalysis as mda
from scipy.spatial import cKDTree

HEADS = ("PO4", "ROH")
CELL, VOID_R = 0.5, 1.0

def cmean(z, L):
    a = np.angle(np.exp(2j * np.pi * z / L).mean())
    return (a * L / (2 * np.pi)) % L

def run(label, gro, xtc, frames):
    u = mda.Universe(gro, xtc)
    nm, rn = u.atoms.names, u.atoms.resnames
    water = np.where(rn == "W")[0]
    lip = np.isin(rn, ["DPPC", "POPG", "CHOL"])
    heads = np.where(lip & np.isin(nm, HEADS))[0]
    po4 = np.where(np.isin(rn, ["DPPC", "POPG"]) & (nm == "PO4"))[0]
    prot = np.where(~lip & ~np.isin(rn, ["W", "NA", "CL"]))[0]
    rec = {"tail": [], "vac": [], "nW": len(water), "hmax": [], "vh": [], "ch": [], "nvoid": []}
    for fi in frames:
        ts = u.trajectory[fi]
        P = u.atoms.positions / 10.0
        L = ts.dimensions[:3] / 10.0
        mid = P[po4, 2].mean()
        zlo = cmean(P[po4][P[po4, 2] <= mid][:, 2], L[2])
        zup = cmean(P[po4][P[po4, 2] > mid][:, 2], L[2])
        Dv = (zup - zlo) % L[2]
        zw = P[water, 2]
        uu = (zw - zlo) % L[2]
        tail = ((uu > 0.3) & (uu < 2.0)) | ((uu > Dv - 2.0) & (uu < Dv - 0.3))
        vac = (uu >= 2.0) & (uu <= Dv - 2.0)
        rec["tail"].append(int(tail.sum())); rec["vac"].append(int(vac.sum()))
        nx, ny = int(round(L[0] / CELL)), int(round(L[1] / CELL))
        cx = (np.arange(nx) + 0.5) * L[0] / nx
        cy = (np.arange(ny) + 0.5) * L[1] / ny
        grid = np.array(np.meshgrid(cx, cy, indexing="ij")).reshape(2, -1).T
        for leaf in ("lower", "upper"):
            zp = zlo if leaf == "lower" else zup
            sel_h = P[heads][(P[heads, 2] <= mid) if leaf == "lower" else (P[heads, 2] > mid)][:, :2]
            sel_p = P[prot][(P[prot, 2] <= mid) if leaf == "lower" else (P[prot, 2] > mid)][:, :2] if len(prot) else np.zeros((0, 2))
            pts = np.vstack([sel_h, sel_p]) % L[:2]
            d, _ = cKDTree(pts, boxsize=L[:2]).query(grid)
            void = (d > VOID_R).reshape(nx, ny)
            dz = ((zw - zp + L[2] / 2) % L[2]) - L[2] / 2
            h = dz if leaf == "lower" else -dz
            m = (h > -2.5) & (h < 3.5)
            ix = np.floor(P[water][m, 0] / L[0] * nx).astype(int) % nx
            iy = np.floor(P[water][m, 1] / L[1] * ny).astype(int) % ny
            top = np.full((nx, ny), -np.inf)
            np.maximum.at(top, (ix, iy), h[m])
            ok = np.isfinite(top)
            rec["hmax"].append(float(top[ok].max()))
            if (void & ok).sum():
                rec["vh"].append(float(top[void & ok].mean()))
            if ((~void) & ok).sum():
                rec["ch"].append(float(top[(~void) & ok].mean()))
            rec["nvoid"].append(int(void.sum()))
    f = lambda v: f"{np.mean(v):.2f} (max {np.max(v):.0f})" if v else "n/a"
    print(f"\n=== {label}: {len(frames)} frames, {rec['nW']} water beads ===")
    print(f"water beads in the lipid tail layers per frame: {f(rec['tail'])}")
    print(f"water beads in the middle of the vacuum per frame: {f(rec['vac'])}  ({100 * np.mean(rec['vac']) / rec['nW']:.3f}% of all water)")
    print(f"void cells per leaflet (0.5 nm cells, >1 nm from any headgroup/protein bead): mean {np.mean(rec['nvoid']):.1f}")
    print(f"highest water bead above the headgroup plane, toward the vacuum: max {max(rec['hmax']):.2f} nm over all frames")
    if rec["vh"] and rec["ch"]:
        print(f"top of the water in void cells vs covered cells (nm above the plane): {np.mean(rec['vh']):.2f} vs {np.mean(rec['ch']):.2f}  (difference {np.mean(rec['vh']) - np.mean(rec['ch']):+.2f} nm)")
    else:
        print("no void cells in these frames (nothing to compare)")

for tag in ("cysp", "cys", "none"):
    xtc = f"sim12_{tag}/eqlong.xtc"
    if os.path.exists(xtc):
        n = len(mda.Universe(f"sim12_{tag}/eq4.gro", xtc).trajectory)
        run(f"{tag}, fixed-area run, 10-50 ns", f"sim12_{tag}/eq4.gro", xtc, list(range(200, n, 20)))
x = "sim12_cysp/ladder_r1/s1.xtc"
if os.path.exists(x):
    run("cysp, ladder step 1, first 30 ns (voids closing)", "sim12_cysp/ladder_r1/s1.gro", x, list(range(0, 301, 10)))
