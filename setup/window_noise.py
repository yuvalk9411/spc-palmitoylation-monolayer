import re, math
import numpy as np
import MDAnalysis as mda

T = 50.0     # ns, the averaging window used in the ladder
def unit(v): return v / np.linalg.norm(v)
def tau_int(x, dt):
    x = x - x.mean(); n = len(x)
    f = np.fft.rfft(x, 2 * n); ac = np.fft.irfft(f * np.conj(f))[:n]; ac /= ac[0]
    s, k = 0.5, 1
    while k < n // 4 and ac[k] > 0:
        s += ac[k]; k += 1
    return s * dt

res = {}
for tag in ("cysp", "cys"):
    res_of, name_of, sec = [], [], None
    for line in open(f"proteins/{tag}/molecule_0.itp", errors="replace"):
        s = line.split(";")[0].strip()
        if not s or s.startswith("#"): continue
        m = re.match(r"^\[\s*(\w+)\s*\]", s)
        if m: sec = m.group(1).lower(); continue
        t = s.split()
        if sec == "atoms" and len(t) >= 5: res_of.append(int(t[2])); name_of.append(t[4])
    N = len(res_of); loc = {(r, n): i for i, (r, n) in enumerate(zip(res_of, name_of))}
    nprot = 0
    for l in open(f"sim12_{tag}/system.top"):
        t = l.split()
        if len(t) == 2 and t[0] == "molecule_0": nprot = int(t[1])
    bb = [loc[(r, "BB")] for r in range(9, 35)]
    c4 = [loc[(5, "C4")], loc[(6, "C4")]] if (5, "C4") in loc else []
    u = mda.Universe(f"sim12_{tag}/eq4.gro", f"sim12_{tag}/eqlong.xtc")
    nm, rn = u.atoms.names, u.atoms.resnames
    tail = np.where(np.isin(rn, ["DPPC", "POPG"]) & np.isin(nm, ["C4A", "C4B"]))[0]
    start = u.atoms.n_atoms - nprot * N
    S = {k: [[] for _ in range(nprot)] for k in ("helix depth", "palmitoyl depth", "tilt")}
    leaves, times = None, []
    for ts in u.trajectory:
        if ts.time < 10000: continue
        times.append(ts.time / 1000.0)
        box = ts.dimensions[:3] / 10.0; P = u.atoms.positions / 10.0; zt = P[tail, 2]
        if leaves is None:
            mid = zt.mean(); tm = zt > mid
            leaves = ["upper" if P[start + c * N: start + (c + 1) * N][bb, 2].mean() > mid else "lower" for c in range(nprot)]
        plane = {}
        for leaf, msk in (("upper", tm), ("lower", ~tm)):
            a = np.angle(np.exp(2j * np.pi * zt[msk] / box[2]).mean()); plane[leaf] = (a * box[2] / (2 * np.pi)) % box[2]
        for c in range(nprot):
            leaf = leaves[c]; X = P[start + c * N: start + (c + 1) * N].copy()
            d = X - X[bb[0]]; d -= box * np.round(d / box); X = X[bb[0]] + d
            def depth(z):
                dz = z - plane[leaf]; dz -= box[2] * np.round(dz / box[2]); return dz if leaf == "upper" else -dz
            Xh = X[bb]; A = unit(Xh[-4:].mean(0) - Xh[:4].mean(0))
            S["helix depth"][c].append(depth(Xh[:, 2].mean()))
            S["tilt"][c].append(math.degrees(math.asin(min(1.0, abs(A[2])))))
            if c4: S["palmitoyl depth"][c].append(depth(X[c4][:, 2].mean()))
    dt = np.mean(np.diff(times))
    res[tag] = {}
    for k, v in S.items():
        if not v[0]: continue
        box_mean = np.array(v).mean(0)
        tau = tau_int(box_mean, dt); sd = box_mean.std(ddof=1)
        res[tag][k] = (sd, tau, sd * math.sqrt(2 * tau / T))
        print(f"{tag:5} {k:<16} box-mean frame-to-frame SD {sd:.3f}, correlation time {tau:.2f} ns -> noise (1 SE) of a {T:.0f} ns window mean: {res[tag][k][2]:.3f}")

se = lambda t, k: res[t][k][2]
d_cys, d_cysp = math.sqrt(2) * se("cys", "helix depth"), math.sqrt(2) * se("cysp", "helix depth")
dd = math.sqrt(d_cys ** 2 + d_cysp ** 2)
print(f"\nhelix depth: noise of one system's change (step 4 minus step 1) = {d_cys:.3f} (cys), {d_cysp:.3f} (cysp) nm")
print(f"helix depth: noise of the cys-minus-cysp double difference in one replica (1 SE) = {dd:.3f} nm; 0.25 nm threshold = {0.25 / dd:.1f} x this noise")
td = math.sqrt(se("cys", "tilt") ** 2 + se("cysp", "tilt") ** 2)
print(f"tilt: noise of the cys-minus-cysp difference of 50 ns window means (1 SE) = {td:.2f} deg; 1 deg margin = {1 / td:.1f} x this noise")
print("(single-run, pilot-state estimates; assumes the pilot's noise applies to the ladder windows)")
