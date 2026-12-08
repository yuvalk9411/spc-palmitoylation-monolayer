import os, re, glob, zipfile

B = "spc_monolayer/lipidation_parameters"
print("== archive README (all of it) ==")
print(open(f"{B}/README-mapping.txt", errors="replace").read())

if not glob.glob("/tmp/cysp_orig/**/cysp.itp", recursive=True):
    zipfile.ZipFile(f"{B}/parameters.zip").extractall("/tmp/cysp_orig")
itp = glob.glob("/tmp/cysp_orig/**/palmitoyl/cysp.itp", recursive=True)[0]
print(f"\n== comment lines at the top of the archive's {os.path.basename(itp)} ==")
print("\n".join(l.rstrip() for l in open(itp, errors="replace").read().splitlines()[:15] if l.startswith(";")))

def parse_map(path):
    sec, d = None, {}
    for l in open(path, errors="replace"):
        s = l.split(";")[0].strip()
        if not s:
            continue
        m = re.match(r"^\[\s*(\w+)\s*\]", s)
        if m:
            sec = m.group(1).lower(); d[sec] = []; continue
        d.setdefault(sec, []).append(s)
    return d

mp = parse_map(f"{B}/mappings/cysp.charmm36.map")
print("\n== your mapping file: sections and how many lines each has ==")
for k, v in mp.items():
    print(f"[ {k} ]: {len(v)} lines", "-> " + " | ".join(v[:3]) if k in ("molecule", "from", "to") else "")
print("\n== [ atoms ]: which all-atom atoms go into which bead ==")
beads = {}
for l in mp.get("atoms", []):
    t = l.split()
    for b in t[2:]:
        beads.setdefault(b, []).append(t[1])
for b, a in beads.items():
    print(f"bead {b}: {len(a)} atoms: {' '.join(a)}")
for k in mp:
    if k not in ("molecule", "from", "to", "atoms"):
        print(f"\n== [ {k} ] section (first 12 lines) ==")
        print("\n".join(mp[k][:12]))

print("\n== residues 5 and 6 in your two protein topologies ==")
for tag in ("cysp", "cys"):
    sec = None
    print(f"-- {tag}:")
    for line in open(f"proteins/{tag}/molecule_0.itp", errors="replace"):
        s = line.split(";")[0].strip()
        m = re.match(r"^\[\s*(\w+)\s*\]", s)
        if m:
            sec = m.group(1).lower(); continue
        t = s.split()
        if sec == "atoms" and len(t) >= 5 and t[2] in ("5", "6"):
            print(f"   residue {t[2]} {t[3]} bead {t[4]}: type {t[1]}")
print("\n== the command recorded in the topology header ==")
print(open("proteins/cysp/molecule_0.itp", errors="replace").read().splitlines()[0][:400])
print(open("proteins/cysp/molecule_0.itp", errors="replace").read().splitlines()[1][:600])
