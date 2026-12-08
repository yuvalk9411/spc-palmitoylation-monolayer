#!/usr/bin/env python3
"""
Known-answer test for the local depth / tilt math in depth_tilt.py (v2).
Builds synthetic patches (flat planes of tail-end and PO4 beads, a straight 26-bead helix)
with KNOWN depth, PO4 depth, tilt and film lean, and checks that the same functions used in
the real analysis (local_fit, helix_geom) give them back. No trajectories are read.
"""
import sys
import numpy as np
from depth_tilt import local_fit, helix_geom, R_MAIN, MIN_BEADS

BOX = np.array([120.0, 120.0, 300.0])          # Angstrom, like the real box
R_A = R_MAIN * 10.0                            # 2.5 nm patch
TOL_NM, TOL_DEG = 1e-6, 1e-4                   # exact cases
NTOL_NM, NTOL_DEG = 0.05, 2.0                  # noisy case


class FakeAtoms:                               # stands in for an MDAnalysis AtomGroup
    def __init__(self, pos):
        self.positions = pos


def basis(normal):
    n = normal / np.linalg.norm(normal)
    a = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0])
    e1 = a - np.dot(a, n) * n
    e1 /= np.linalg.norm(e1)
    return n, e1, np.cross(n, e1)


def plane(p0, n, e1, e2, spacing, half=44.0, noise=0.0, rng=None):
    g = np.arange(-half, half + 1e-9, spacing)
    pts = np.array([p0 + u * e1 + w * e2 for u in g for w in g])
    return pts + rng.normal(0, noise, pts.shape) if noise else pts


def run(name, c, n_water, axis, depth_A=15.0, thick_A=20.0, noise=0.0, shift=None,
        spacing=4.0, expect_none=False, seed=0):
    """n_water points from the tail ends toward the headgroups / water."""
    rng = np.random.default_rng(seed)
    c = np.array(c, float)
    n, e1, e2 = basis(np.array(n_water, float))
    axis = np.array(axis, float) / np.linalg.norm(axis)
    tail0 = c - depth_A * n
    T = plane(tail0, n, e1, e2, spacing, noise=noise, rng=rng)
    P = plane(tail0 + thick_A * n, n, e1, e2, spacing, noise=noise, rng=rng)
    H = c + np.outer((np.arange(26) - 12.5) * 1.5, axis)
    if shift is not None:                      # move and wrap into the box: tests periodic handling
        T, P, H = [(x + np.array(shift)) % BOX for x in (T, P, H)]
    cc, v = helix_geom(FakeAtoms(H), BOX)
    res = local_fit(cc, v, P, T, BOX, R_A)
    if expect_none:
        ok = res is None
        print(f"{'PASS' if ok else 'FAIL'}  {name:46s} expected: no fit (< {MIN_BEADS} beads); got: "
              f"{'no fit' if res is None else 'a fit'}")
        return ok
    exp = (depth_A / 10, thick_A / 10, np.degrees(np.arccos(min(1, abs(np.dot(axis, n))))),
           np.degrees(np.arccos(abs(n[2]))))
    if res is None:
        print(f"FAIL  {name:46s} fit returned nothing")
        return False
    tn, td = (NTOL_NM, NTOL_DEG) if noise else (TOL_NM, TOL_DEG)
    errs = [abs(res[0] - exp[0]), abs(res[1] - exp[1]), abs(res[2] - exp[2]), abs(res[3] - exp[3])]
    ok = errs[0] <= tn and errs[1] <= tn and errs[2] <= td and errs[3] <= td
    print(f"{'PASS' if ok else 'FAIL'}  {name:46s} depth {res[0]:+.3f} (exp {exp[0]:+.3f})  "
          f"PO4 {res[1]:.3f} ({exp[1]:.3f})  tilt {res[2]:6.2f} ({exp[2]:6.2f})  "
          f"lean {res[3]:5.2f} ({exp[3]:5.2f})")
    return ok


s10, c10 = np.sin(np.radians(10)), np.cos(np.radians(10))
s30, c30 = np.sin(np.radians(30)), np.cos(np.radians(30))
C = [60, 60, 150]
tests = [
    ("1 flat film, helix lying flat",               dict(c=C, n_water=[0, 0, 1], axis=[1, 0, 0])),
    ("2 flat film, helix upright",                  dict(c=C, n_water=[0, 0, 1], axis=[0, 0, 1])),
    ("3 flat film, helix 30 deg from normal",       dict(c=C, n_water=[0, 0, 1], axis=[s30, 0, c30])),
    ("4 film leaning 10 deg, helix flat in film",   dict(c=C, n_water=[s10, 0, c10], axis=[c10, 0, -s10])),
    ("5 film leaning 10 deg, helix along z",        dict(c=C, n_water=[s10, 0, c10], axis=[0, 0, 1])),
    ("6 lower monolayer (headgroups point down)",   dict(c=C, n_water=[0, 0, -1], axis=[1, 0, 0])),
    ("7 helix below the tail ends (depth -0.5 nm)", dict(c=C, n_water=[0, 0, 1], axis=[1, 0, 0], depth_A=-5.0)),
    ("8 patch across the x/y box edges",            dict(c=C, n_water=[0, 0, 1], axis=[1, 0, 0], shift=[55, 55, 0])),
    ("9 patch across the z box edge",               dict(c=C, n_water=[0, 0, 1], axis=[1, 0, 0], shift=[0, 0, 150])),
    ("10 thermal noise (1 A) on all lipid beads",   dict(c=C, n_water=[0, 0, 1], axis=[1, 0, 0], noise=1.0)),
    ("11 too few beads -> fit must be skipped",     dict(c=C, n_water=[0, 0, 1], axis=[1, 0, 0], spacing=20.0,
                                                         expect_none=True)),
]
print(f"Patch radius {R_MAIN} nm; exact tolerance {TOL_NM} nm / {TOL_DEG} deg; "
      f"noisy tolerance {NTOL_NM} nm / {NTOL_DEG} deg\n")
results = [run(name, **kw) for name, kw in tests]
print(f"\n{sum(results)} of {len(results)} passed -> {'ALL PASS' if all(results) else 'SOME FAILED'}")
sys.exit(0 if all(results) else 1)
