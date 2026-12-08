import re, math
import numpy as np
import MDAnalysis as mda

def unit(v):
    return v / np.linalg.norm(v)

def tau_int(x, dt):
    x = x - x.mean()
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    ac = np.fft.irfft(f * np.conj(f))[:n]
    ac /= ac[0]
    s, k = 0.5, 1
    while k < n // 4 and ac[k] > 0:
        s += ac[k]; k += 1
    return s * dt, k * dt

for tag in ("cysp", "cys"):
    res_of, name_of, sec = [], [], None
    for line in open(f"proteins/{tag}/molecule_0.itp", errors="replace"):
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
    for l in open(f"sim12_{tag}/system.top"):
        t = l.split()
        if len(t) == 2 and t[0] == "molecule_0":
            nprot = int(t[1])
    bb = [loc[(r, "BB")] for r in range(9, 35)]
    c4 = [loc[(5, "C4")], loc[(6, "C4")]] if (5, "C4") in loc else []
    u = mda.Universe(f"sim12_{tag}/eq4.gro", f"sim12_{tag}/eqlong.xtc")
    nm, rn = u.atoms.names, u.atoms.resnames
    tail = np.where(np.isin(rn, ["DPPC", "POPG"]) & np.isin(nm, ["C4A", "C4B"]))[0]
    start = u.atoms.n_atoms - nprot * N
    series = {k: [[] for _ in range(nprot)] for k in ("helix depth", "palmitoyl depth", "tilt")}
    leaves, times = None, []
    for ts in u.trajectory:
        if ts.time < 10000:
            continue
        times.append(ts.time / 1000.0)
        box = ts.dimensions[:3] / 10.0
        P = u.atoms.positions / 10.0
        zt = P[tail, 2]
        if leaves is None:
            mid = zt.mean()
            tmask = zt > mid
            leaves = ["upper" if P[start + c * N: start + (c + 1) * N][bb, 2].mean() > mid else "lower" for c in range(nprot)]
        plane = {}
        for leaf, msk in (("upper", tmask), ("lower", ~tmask)):
            a = np.angle(np.exp(2j * np.pi * zt[msk] / box[2]).mean())
            plane[leaf] = (a * box[2] / (2 * np.pi)) % box[2]
        for c in range(nprot):
            leaf = leaves[c]
            X = P[start + c * N: start + (c + 1) * N].copy()
            d = X - X[bb[0]]
            d -= box * np.round(d / box)
            X = X[bb[0]] + d
            def depth(z):
                dz = z - plane[leaf]
                dz -= box[2] * np.round(dz / box[2])
                return dz if leaf == "upper" else -dz
            Xh = X[bb]
            A = unit(Xh[-4:].mean(0) - Xh[:4].mean(0))
            series["helix depth"][c].append(depth(Xh[:, 2].mean()))
            series["tilt"][c].append(math.degrees(math.asin(min(1.0, abs(A[2])))))
            if c4:
                series["palmitoyl depth"][c].append(depth(X[c4][:, 2].mean()))
    dt = np.mean(np.diff(times))
    T = times[-1] - times[0]
    print(f"\n=== {tag}: {len(times)} frames, spacing {dt * 1000:.0f} ps, window {T:.0f} ns ===")
    print(f"{'quantity':<18}{'correlation time (ns)':>24}{'independent samples per 50 ns':>32}")
    for k, v in series.items():
        if not v[0]:
            continue
        taus = [tau_int(np.array(s), dt)[0] for s in v]
        tm = float(np.mean(taus))
        print(f"{k:<18}{tm:>24.2f}{50 / (2 * tm):>32.0f}   (per-protein range {min(taus):.2f}-{max(taus):.2f} ns)")
