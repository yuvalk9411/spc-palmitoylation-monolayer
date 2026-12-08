import os, glob, re, subprocess

os.makedirs("view", exist_ok=True)
LIPIDS = {"DPPC", "POPG", "CHOL"}

def nprot_n(tag):
    npr = 0
    for l in open(f"sim12_{tag}/system.top"):
        t = l.split()
        if len(t) == 2 and t[0] == "molecule_0":
            npr = int(t[1])
    n, sec = 0, None
    if npr:
        for line in open(f"proteins/{tag}/molecule_0.itp", errors="replace"):
            s = line.split(";")[0].strip()
            m = re.match(r"^\[\s*(\w+)\s*\]", s)
            if m:
                sec = m.group(1).lower(); continue
            if sec == "atoms" and s and not s.startswith("#"):
                n += 1
    return npr, n

def whole(gro, tpr, out):
    if os.path.exists(out):
        os.remove(out)
    subprocess.run(["gmx", "trjconv", "-s", tpr, "-f", gro, "-pbc", "mol", "-o", out], input="0\n", capture_output=True, text=True)
    return os.path.exists(out)

def gro_to_pdb(src, dst, tag):
    npr, N = nprot_n(tag)
    L = open(src).read().splitlines()
    n = int(L[1])
    box = [float(x) for x in L[-1].split()[:3]]
    out = [f"CRYST1{box[0] * 10:9.3f}{box[1] * 10:9.3f}{box[2] * 10:9.3f}  90.00  90.00  90.00 P 1           1"]
    pstart = n - npr * N
    serial = lip = pro = other = 0
    names = set()
    for idx, l in enumerate(L[2:2 + n]):
        rn, an = l[5:10].strip(), l[10:15].strip()
        if rn == "W":
            continue
        if idx >= pstart:
            chain = "P"; pro += 1
        elif rn in LIPIDS:
            chain = "L"; lip += 1
        else:
            other += 1; names.add(rn)
            continue
        x, y, z = float(l[20:28]) * 10, float(l[28:36]) * 10, float(l[36:44]) * 10
        serial += 1
        out.append(f"ATOM  {serial % 100000:5d} {an:<4s} {rn:<4s}{chain}{int(l[0:5]) % 10000:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {'C':>2s}")
    out.append("END")
    open(dst, "w").write("\n".join(out) + "\n")
    return lip, pro, other, names

for tag in ("cysp", "cys", "none"):
    D = f"sim12_{tag}"
    stages = [("built", f"{D}/start.gro", f"{D}/em.tpr"), ("minimized", f"{D}/em2.gro", f"{D}/em2.tpr"),
              ("equilibrated_50ns", f"{D}/eqlong.gro", f"{D}/eqlong.tpr")]
    for p in sorted(glob.glob(f"{D}/ladder_r1/s[0-9].gro")):
        k = os.path.basename(p)[1:-4]
        stages.append((f"ladder_r1_step{k}", p, f"{D}/ladder_r1/s{k}.tpr"))
    for label, gro, tpr in stages:
        if not (os.path.exists(gro) and os.path.exists(tpr)):
            continue
        tmp = f"view/_tmp_{tag}_{label}.gro"
        ok = whole(gro, tpr, tmp)
        lip, pro, other, names = gro_to_pdb(tmp if ok else gro, f"view/{tag}_{label}.pdb", tag)
        print(f"view/{tag}_{label}.pdb: {lip} lipid beads (chain L), {pro} protein beads (chain P), {other} ion beads left out {sorted(names)}; whole molecules: {'yes' if ok else 'NO'}")
        if os.path.exists(tmp):
            os.remove(tmp)
