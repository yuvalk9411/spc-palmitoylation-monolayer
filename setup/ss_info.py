import os, subprocess, shutil

print("== spc_monolayer/martinize2_cysp.py (first 140 lines) ==")
print("\n".join(open("spc_monolayer/martinize2_cysp.py", errors="replace").read().splitlines()[:140]))

print("\n== AI_CODE_DEVELOPMENT_LOG.md lines 95-150 ==")
L = open("spc_monolayer/AI_CODE_DEVELOPMENT_LOG.md", errors="replace").read().splitlines()
print("\n".join(l[:200] for l in L[94:150]))

print("\n== DSSP on 1SPF model 11 ==")
os.makedirs("proteins", exist_ok=True)
txt = open("spc_monolayer/structures/1SPF.pdb", errors="replace").read().splitlines()
start = next(i for i, l in enumerate(txt) if l.startswith("MODEL") and l.split()[1] == "11")
end = next(i for i in range(start, len(txt)) if txt[i].startswith("ENDMDL"))
body = [l for l in txt[start + 1:end] if l.startswith("ATOM")]
pdb = "proteins/model11_only.pdb"
with open(pdb, "w") as f:
    f.write("HEADER    TEST\nCRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1           1\n")
    f.write("\n".join(body) + "\nEND\n")

out = "proteins/model11.dssp"
tried = [["mkdssp", pdb, out], ["mkdssp", "--output-format", "dssp", pdb, out], ["mkdssp", "-i", pdb, "-o", out]]
done = False
for cmd in tried:
    if os.path.exists(out):
        os.remove(out)
    r = subprocess.run(cmd, capture_output=True, text=True)
    if os.path.exists(out) and os.path.getsize(out) > 0:
        print("worked with:", " ".join(cmd[:-2]) or cmd[0])
        done = True
        break
    print("failed:", " ".join(cmd), "->", (r.stderr or r.stdout).strip()[-150:])
if done:
    lines = open(out, errors="replace").read().splitlines()
    k = next(i for i, l in enumerate(lines) if l.startswith("  #  RESIDUE"))
    ss, aa = "", ""
    for l in lines[k + 1:]:
        if len(l) > 16 and l[13] != "!":
            aa += l[13]
            ss += l[16] if l[16] != " " else "C"
    print("residues:", len(aa))
    print("sequence :", aa)
    print("DSSP     :", ss)
    print("position :", "".join(str(i % 10) for i in range(1, len(ss) + 1)))
    print("manualSS :", "CCCSSSCSHHHHHHHHHHHHHHHHHHHHHHHHHCC  (from the model 1 build)")
