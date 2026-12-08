import os, re, collections, subprocess

ROOT = os.path.abspath(".")
SP = os.path.join(ROOT, "spc_monolayer")
M2 = "/home/USER/miniconda3/envs/martinize2/bin/martinize2"
FFDIR = os.path.join(SP, "lipidation_parameters/force_fields")
MAPDIR = os.path.join(SP, "lipidation_parameters/mappings")
SRC = os.path.join(SP, "validation/model11_cysp_name_test/model11_normalized.pdb")
SS = "C" * 8 + "H" * 26 + "C"          # residues 1-8 coil, 9-34 helix, 35 coil (from 1SPF paper)
KEEP = {"N", "CA", "C", "O", "CB", "SG", "H", "HA", "HB2", "HB3"}

def parse_itp(path):
    sec, atoms, ang, dih = None, [], [], []
    for line in open(path, errors="replace"):
        s = line.split(";")[0].strip()
        if not s or s.startswith("#"):
            continue
        m = re.match(r"^\[\s*(\w+)\s*\]", s)
        if m:
            sec = m.group(1).lower(); continue
        t = s.split()
        if sec == "atoms" and len(t) >= 5:
            atoms.append({"nr": int(t[0]), "type": t[1], "res": int(t[2]), "rn": t[3], "an": t[4],
                          "q": float(t[6]) if len(t) > 6 else 0.0})
        elif sec == "angles" and len(t) >= 6:
            ang.append(([int(x) for x in t[:3]], t[3:6]))
        elif sec == "dihedrals" and len(t) >= 7:
            dih.append(([int(x) for x in t[:4]], t[4:7]))
    return atoms, ang, dih

def summarize(path):
    atoms, ang, dih = parse_itp(path)
    bb = {a["nr"]: a["res"] for a in atoms if a["an"] == "BB"}
    inr = lambda idx: all(i in bb and 12 <= bb[i] <= 30 for i in idx)
    A = collections.Counter(tuple(p) for idx, p in ang if inr(idx))
    D = collections.Counter(tuple(p) for idx, p in dih if inr(idx))
    print(f"  beads {len(atoms)}, net charge {sum(a['q'] for a in atoms):+.1f}")
    print(f"  backbone-only ANGLES, residues 12-30 (funct, angle, force): {dict(A) or 'none'}")
    print(f"  backbone-only DIHEDRALS, residues 12-30 (funct, angle, force): {dict(D) or 'none'}")
    return atoms

print("== existing topologies: do they contain helix terms? ==")
for p in ("spc_monolayer/molecule_0.itp", "spc_monolayer/validation/full_structure/manualSS_run/molecule_0.itp"):
    print(p)
    summarize(p)

def build(tag, pdb):
    d = os.path.join(ROOT, "proteins", tag)
    os.makedirs(d, exist_ok=True)
    cmd = [M2, "-f", pdb, "-x", f"{d}/{tag}_CG.pdb", "-o", f"{d}/{tag}.top", "-ff", "martini3001",
           "-from", "charmm", "-ff-dir", FFDIR, "-map-dir", MAPDIR, "-ss", SS, "-maxwarn", "5"]
    r = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=900)
    ok = os.path.exists(os.path.join(d, "molecule_0.itp"))
    print(f"\n== martinize2 {tag}: {'ok' if ok else 'FAILED'} (exit {r.returncode}) ==")
    if not ok:
        print("\n".join((r.stdout + r.stderr).strip().splitlines()[-15:]))
        raise SystemExit("paste the lines above")
    return os.path.join(d, "molecule_0.itp")

itp_p = build("cysp", SRC)
summarize(itp_p)

# plain-cysteine input: remove palmitoyl atoms, rename CYSP -> CYS
os.makedirs("proteins/cys", exist_ok=True)
plain = os.path.abspath("proteins/cys/model11_plainCYS.pdb")
out = []
for l in open(SRC, errors="replace"):
    if l.startswith(("ATOM", "HETATM")) and "CYSP" in l:
        if l.split()[2] not in KEEP:
            continue
        i = l.find("CYSP")
        l = l[:i] + (" CYS" if i == 16 else "CYS ") + l[i + 4:]
    out.append(l)
open(plain, "w").writelines(out)
itp_c = build("cys", plain)
summarize(itp_c)

print("\n== do the two new topologies agree outside residues 5 and 6? ==")
key = lambda path: [(a["type"], a["res"], a["rn"], a["an"], a["q"]) for a in parse_itp(path)[0] if a["res"] not in (5, 6)]
print("identical:", key(itp_p) == key(itp_c))
print("residues 5/6 beads in CYS version:", [(a["res"], a["rn"], a["an"], a["type"]) for a in parse_itp(itp_c)[0] if a["res"] in (5, 6)])
