import os, re, difflib

R = "m3_lipids"

print("== Repository root ==")
print(sorted(os.listdir(R)))
for f in sorted(os.listdir(R)):
    if f.lower().startswith("readme"):
        print(f"\n--- {f} (first 45 lines) ---")
        print("\n".join(open(os.path.join(R, f), errors="replace").read().splitlines()[:45]))

sterols = os.path.join(R, "ITPs", "martini_v3.0.0_sterols_v1.itp")
L = open(sterols, errors="replace").read().splitlines()
print(f"\n== {sterols}: header comments and #include/#define lines ==")
for l in L[:60]:
    if l.startswith(";") or l.startswith("#"):
        print(l[:110])

print("\n== CHOL molecule block ==")
start = None
for i, l in enumerate(L):
    if re.match(r"^\s*\[\s*moleculetype\s*\]", l):
        nxt = [x for x in L[i+1:i+6] if x.strip() and not x.strip().startswith(";")]
        if nxt and nxt[0].split()[0] == "CHOL":
            start = i
            break
if start is None:
    print("CHOL block not found")
else:
    end = len(L)
    for j in range(start + 1, len(L)):
        if re.match(r"^\s*\[\s*moleculetype\s*\]", L[j]):
            end = j
            break
    block = L[start:end]
    print(f"({len(block)} lines; showing up to 90)")
    print("\n".join(block[:90]))

print("\n== Repo main force-field file vs yours ==")
a = open("top/martini_v3.0.0.itp", errors="replace").read().splitlines()
b = open(os.path.join(R, "ITPs", "martini_v3.0.0.itp"), errors="replace").read().splitlines()
d = [x for x in difflib.unified_diff(a, b, lineterm="", n=0) if x[:1] in "+-" and not x.startswith(("+++", "---"))]
print(f"differing lines: {len(d)}")
for x in d[:15]:
    print("  ", x[:120])

print("\n== insane's first cholesterol (coordinates, nm) ==")
g = open("build/bilayer_test.gro").read().splitlines()[2:-1]
first = None
for l in g:
    if l[5:10].strip() == "CHOL":
        if first is None:
            first = l[0:5]
        if l[0:5] == first:
            print(l[10:15].strip().ljust(4), l[20:44])
