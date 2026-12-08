import os, sys, re, math
import numpy as np
import MDAnalysis as mda
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

if len(sys.argv) < 2:
    sys.exit("usage: python3 analyze_eq.py cysp|cys [stage=eq4] [skip_ns=1.0]")
TAG = sys.argv[1]
STAGE = sys.argv[2] if len(sys.argv) > 2 else "eq4"
SKIP_NS = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
OUT = f"sim12_{TAG}"
GRO, XTC = f"{OUT}/eq4.gro", f"{OUT}/{STAGE}.xtc"
if TAG == "none":
    sys.exit("the protein-free system has no protein to analyze")
if not os.path.exists(XTC):
    sys.exit(f"{XTC} not found")

res_of, name_of, sec = [], [], None
for line in open(f"proteins/{TAG}/molecule_0.itp", errors="replace"):
    s = line.split(";")[0].strip()
    if not s or s.startswith("#"):
        continue
    m = re.match(r"^\[\s*(\w+)\s*\]", s)
    if m:
        sec = m.group(1).lower(); continue
    t = s.split()
    if sec == "atoms" and len(t) >= 5:
        res_of.append(int(t[2])); name_of.append(t[4])
N = len(res_of)
loc = {(r, n): i for i, (r, n) in enumerate(zip(res_of, name_of))}
nprot = 0
for l in open(f"{OUT}/system.top"):
    t = l.split()
    if len(t) == 2 and t[0] == "molecule_0":
        nprot = int(t[1])

u = mda.Universe(GRO, XTC)
nm, rn = u.atoms.names, u.atoms.resnames
start = u.atoms.n_atoms - nprot * N
if list(nm[start:start + N]) != name_of:
    sys.exit("protein bead names in the gro do not match the topology order - paste this message")
po4 = np.where(np.isin(rn, ["DPPC", "POPG"]) & (nm == "PO4"))[0]

bb_h = [loc[(r, "BB")] for r in range(9, 35)]
bb_n = [loc[(r, "BB")] for r in range(1, 9)]
chg = [loc[(11, "SC2")], loc[(12, "SC2")]]
have_pal = (5, "C4") in loc and (6, "C4") in loc
c4 = [loc[(5, "C4")], loc[(6, "C4")]] if have_pal else []
ref_i = loc[(17, "BB")]
l1 = loc[(1, "BB")]

u.trajectory[0]
P0 = u.atoms.positions / 10.0
mid = P0[po4, 2].mean()
up_mask = P0[po4, 2] > mid
leaves = []
for c in range(nprot):
    z = P0[start + c * N: start + (c + 1) * N][bb_h, 2].mean()
    leaves.append("upper" if z > mid else "lower")

names = ["helix depth (nm)", "Lys11/Arg12 depth (nm)", "Leu1 depth (nm)", "palmitoyl C4 depth (nm)",
         "roll of charges (deg)", "roll of palmitoyl (deg)", "helix tilt (deg)", "helix RMSD (nm)", "N-term 1-8 RMSD (nm)"]
data = {n: [[] for _ in range(nprot)] for n in names}
times = []
H0 = [None] * nprot
N0 = [None] * nprot

def unit(v):
    return v / np.linalg.norm(v)

for ts in u.trajectory:
    box = ts.dimensions[:3] / 10.0
    P = u.atoms.positions / 10.0
    times.append(ts.time / 1000.0)
    zpo = P[po4, 2]
    plane = {}
    for leaf, msk in (("upper", up_mask), ("lower", ~up_mask)):
        a = np.angle(np.exp(2j * np.pi * zpo[msk] / box[2]).mean())
        plane[leaf] = (a * box[2] / (2 * np.pi)) % box[2]
    for c in range(nprot):
        leaf = leaves[c]
        X = P[start + c * N: start + (c + 1) * N].copy()
        ref = X[ref_i]
        d = X - ref
        d -= box * np.round(d / box)
        X = ref + d
        def depth(z):
            dz = z - plane[leaf]
            dz -= box[2] * np.round(dz / box[2])
            return -dz if leaf == "upper" else dz
        Xh = X[bb_h]
        cen = Xh.mean(0)
        A = unit(Xh[-4:].mean(0) - Xh[:4].mean(0))
        perp = lambda v: unit(v - (v @ A) * A)
        nvec = np.array([0, 0, -1.0]) if leaf == "upper" else np.array([0, 0, 1.0])
        data[names[0]][c].append(depth(cen[2]))
        data[names[1]][c].append(depth(X[chg][:, 2].mean()))
        data[names[2]][c].append(depth(X[l1][2]))
        data[names[3]][c].append(depth(X[c4][:, 2].mean()) if have_pal else np.nan)
        qd = perp(X[chg].mean(0) - cen)
        data[names[4]][c].append(math.degrees(math.acos(np.clip(qd @ nvec, -1, 1))))
        if have_pal:
            pd_ = perp(X[c4].mean(0) - cen)
            data[names[5]][c].append(math.degrees(math.acos(np.clip(pd_ @ nvec, -1, 1))))
        else:
            data[names[5]][c].append(np.nan)
        data[names[6]][c].append(math.degrees(math.asin(min(1.0, abs(A[2])))))
        Hc, Nt = Xh - cen, X[bb_n] - cen
        if H0[c] is None:
            H0[c], N0[c] = Hc, Nt
        U, S, Vt = np.linalg.svd(Hc.T @ H0[c])
        R = U @ np.diag([1, 1, np.sign(np.linalg.det(U @ Vt))]) @ Vt
        data[names[7]][c].append(math.sqrt(((Hc @ R - H0[c]) ** 2).sum(1).mean()))
        data[names[8]][c].append(math.sqrt(((Nt @ R - N0[c]) ** 2).sum(1).mean()))

T = np.array(times)
for n in names:
    data[n] = np.array(data[n])
sel = T >= SKIP_NS
print(f"{TAG}: {len(T)} frames, {T[0]:.2f} to {T[-1]:.2f} ns; statistics use {sel.sum()} frames after {SKIP_NS} ns; leaflets: {leaves}")
if sel.sum() < 10:
    sys.exit("too few frames after the skip time - lower skip_ns")

def sem_blocks(v):
    b = [x.mean() for x in np.array_split(v, 5)]
    return np.std(b, ddof=1) / math.sqrt(5)

print(f"\n{'quantity':<26}" + "".join(f"{'copy ' + str(c + 1):>15}" for c in range(nprot)) + f"{'across copies':>20}{'drift (2nd-1st half)':>22}")
for n in names:
    if np.isnan(data[n]).all():
        continue
    v = data[n][:, sel]
    means = v.mean(1)
    sems = [sem_blocks(v[c]) for c in range(nprot)]
    half = v.shape[1] // 2
    drift = (v[:, half:].mean(1) - v[:, :half].mean(1)).mean()
    acr = f"{means.mean():.2f} +/- {means.std(ddof=1) / math.sqrt(nprot):.2f}"
    print(f"{n:<26}" + "".join(f"{means[c]:>8.2f}+/-{sems[c]:<5.2f}" for c in range(nprot)) + f"{acr:>20}{drift:>+22.2f}")
print("\nfirst frame values:")
for n in (names[0], names[1], names[3], names[4], names[5], names[6]):
    if not np.isnan(data[n]).all():
        print(f"  {n:<26}" + "  ".join(f"{data[n][c][0]:7.2f}" for c in range(nprot)))

tag = f"{TAG}_{STAGE}"
with open(f"analysis_{tag}.csv", "w") as f:
    f.write("time_ns," + ",".join(f"{n.split(' (')[0].replace(' ', '_')}_c{c + 1}" for n in names for c in range(nprot)) + "\n")
    for i, t in enumerate(T):
        f.write(f"{t:.3f}," + ",".join(f"{data[n][c][i]:.4f}" for n in names for c in range(nprot)) + "\n")
fig, axes = plt.subplots(3, 3, figsize=(15, 10), sharex=True)
for ax, n in zip(axes.flat, names):
    if np.isnan(data[n]).all():
        ax.set_visible(False); continue
    for c in range(nprot):
        ax.plot(T, data[n][c], lw=0.9, label=f"copy {c + 1} ({leaves[c]})")
    ax.axvline(SKIP_NS, color="grey", ls=":")
    ax.set_title(n, fontsize=10)
axes.flat[0].legend(fontsize=7)
for ax in axes[-1]:
    ax.set_xlabel("time (ns)")
fig.suptitle(f"{TAG} ({STAGE}): protein behavior in the monolayer", fontsize=12)
fig.tight_layout()
fig.savefig(f"analysis_{tag}.png", dpi=130)
print(f"\nsaved analysis_{tag}.png and analysis_{tag}.csv")
