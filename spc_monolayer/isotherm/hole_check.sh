#!/bin/bash
# Hole check without VMD: snapshots from each stage -> empty 1x1 nm squares per monolayer + top-view pictures.
REP=${1:-ladder_r1}
D=~/gromacs_projects/monolayer_benchmark/sim30_none/$REP
OUT=~/gromacs_projects/monolayer_benchmark/analysis/isotherm/holes_$REP
mkdir -p "$OUT"
cd "$D" || { echo "No folder $D"; exit 1; }

for st in s1 s2 s3 s4 s5 s6 s7 s8; do
  [ -f $st.xtc ] || { echo "(no $st.xtc)"; continue; }
  printf "W\nSystem\n" | gmx trjconv -s $st.tpr -f $st.xtc -o "$OUT/${st}_frame.gro" \
      -b 50000 -dt 10000 -sep -pbc mol -center > "$OUT/${st}_trjconv.log" 2>&1 \
      || { echo "!! trjconv failed on $st - last lines:"; tail -5 "$OUT/${st}_trjconv.log"; exit 1; }
done

cat > "$OUT/holes.py" << 'PY'
import glob, os, sys
OUT = sys.argv[1]
LIPIDS = {"DPPC", "POPG", "CHOL"}
CELL = 1.0   # grid square size, nm

def read_gro(path):
    lines = open(path).read().splitlines()
    n = int(lines[1])
    beads = []
    for l in lines[2:2 + n]:
        res = l[5:10].strip()
        x, y, z = float(l[20:28]), float(l[28:36]), float(l[36:44])
        beads.append((res, x, y, z))
    bx, by, bz = [float(v) for v in lines[2 + n].split()[:3]]
    return beads, bx, by, bz

def empty_squares(pts, bx, by):
    nx, ny = int(bx // CELL), int(by // CELL)
    filled = set()
    for x, y in pts:
        filled.add((int((x % bx) / bx * nx), int((y % by) / by * ny)))
    return nx * ny - len(filled), nx * ny

print(f"{'stage':5} {'frame':>5} {'upper_empty':>11} {'lower_empty':>11} {'squares':>7}")
pics = {}
for st in [f"s{i}" for i in range(1, 9)]:
    files = sorted(glob.glob(os.path.join(OUT, f"{st}_frame*.gro")),
                   key=lambda p: int(p.split("frame")[-1].split(".")[0]))
    for i, f in enumerate(files):
        beads, bx, by, bz = read_gro(f)
        lip = [b for b in beads if b[0] in LIPIDS]
        up = [(x, y) for r, x, y, z in lip if z > bz / 2]
        lo = [(x, y) for r, x, y, z in lip if z <= bz / 2]
        eu, tot = empty_squares(up, bx, by)
        el, _ = empty_squares(lo, bx, by)
        print(f"{st:5} {i:5d} {eu:11d} {el:11d} {tot:7d}")
        if i == len(files) - 1:
            pics[st] = (lip, bx, by, bz)

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    print("\n(matplotlib not installed - no pictures, numbers above are the check)")
    sys.exit()

colors = {"DPPC": "#4C72B0", "POPG": "#DD8452", "CHOL": "#55A868"}
fig, ax = plt.subplots(2, 2, figsize=(10, 10))
for col, st in enumerate(["s1", "s8"]):
    if st not in pics: continue
    lip, bx, by, bz = pics[st]
    for row, (name, upper) in enumerate([("upper", True), ("lower", False)]):
        a = ax[row][col]
        for res, c in colors.items():
            pts = [(x % bx, y % by) for r, x, y, z in lip if r == res and (z > bz / 2) == upper]
            if pts:
                a.scatter(*zip(*pts), s=4, c=c, label=res)
        a.set_xlim(0, bx); a.set_ylim(0, by); a.set_aspect("equal")
        a.set_title(f"{st} (last frame), {name} monolayer, box {bx:.2f} nm")
        a.set_xlabel("x (nm)"); a.set_ylabel("y (nm)")
ax[0][0].legend(loc="upper right", markerscale=3)
plt.tight_layout()
png = os.path.join(OUT, "topview_s1_vs_s8.png")
plt.savefig(png, dpi=150)
print(f"\nPicture saved: {png}")
PY

python3 "$OUT/holes.py" "$OUT" | tee "$OUT/holes_summary.txt"
