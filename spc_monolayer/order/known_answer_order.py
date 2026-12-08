#!/usr/bin/env python3
"""Known-answer test for order() in tail_order.py: synthetic bonds with exactly known S = 0.5(3cos^2 - 1)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.expanduser("~/gromacs_projects/monolayer_benchmark/analysis/order"))
import tail_order as t

BOX = np.array([100.0, 100.0, 100.0, 90.0, 90.0, 90.0])   # Angstrom, like MDAnalysis
L = 4.7                                                     # bond length (A), value doesn't matter

def bonds(vectors, start=None):
    v = np.asarray(vectors, float)
    a = np.tile([50.0, 50.0, 50.0], (len(v), 1)) if start is None else np.asarray(start, float)
    pos = np.vstack([a, a + v])
    n = len(v)
    return pos, np.arange(n), np.arange(n, 2 * n)

def unit(theta_deg, phi_deg=0.0):
    th, ph = np.radians(theta_deg), np.radians(phi_deg)
    return L * np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])

def S(theta_deg):
    return 0.5 * (3 * np.cos(np.radians(theta_deg)) ** 2 - 1)

rng = np.random.default_rng(1)
rand = rng.normal(size=(20000, 3)); rand = L * rand / np.linalg.norm(rand, axis=1)[:, None]
magic = np.degrees(np.arccos(1 / np.sqrt(3)))

# bond across the x boundary: atom a at x = 99 A, atom b wrapped to x = 1 A, true vector (2, 0, 2) -> 45 deg
pbc_pos = np.array([[99.0, 50.0, 50.0], [1.0, 50.0, 52.0]])

cases = [
    ("along +z",              bonds([unit(0)] * 10),                              1.0,      1e-6),
    ("along -z",              bonds([unit(180)] * 10),                            1.0,      1e-6),
    ("flat (90 deg)",         bonds([unit(90, p) for p in range(0, 360, 36)]),   -0.5,      1e-6),
    ("magic angle 54.74",     bonds([unit(magic, p) for p in range(0, 360, 36)]), 0.0,      1e-6),
    ("30 deg",                bonds([unit(30, p) for p in range(0, 360, 36)]),    S(30),    1e-6),
    ("half 0 / half 90",      bonds([unit(0)] * 5 + [unit(90)] * 5),              0.25,     1e-6),
    ("random directions",     bonds(rand),                                        0.0,      0.02),
    ("crosses box edge (45)", (pbc_pos, np.array([0]), np.array([1])),            S(45),    1e-6),
]

ok_all = True
print(f"{'case':24s} {'expected':>9s} {'got':>9s}  result")
for name, (pos, ia, ib), expect, tol in cases:
    try:
        got = float(np.mean(np.asarray(t.order(pos, ia, ib, BOX), float)))
        ok = abs(got - expect) <= tol
    except Exception as e:
        got, ok = float("nan"), False
        print("   error:", e)
    ok_all &= ok
    print(f"{name:24s} {expect:9.4f} {got:9.4f}  {'PASS' if ok else 'FAIL'}")
print("\nALL PASS" if ok_all else "\nSOME FAILED - paste this output to Claude")
