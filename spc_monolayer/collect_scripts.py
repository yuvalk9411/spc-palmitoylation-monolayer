#!/usr/bin/env python3
"""Collect the project's scripts into a research-notebook appendix.
  python3 collect_scripts.py --list    # what would be included, page estimate; writes nothing
  python3 collect_scripts.py           # HTML: index of all scripts + full code of CORE scripts (★)
  python3 collect_scripts.py --all     # HTML with full code of every current script
  python3 collect_scripts.py --zip     # also write scripts_all.zip (all own scripts, incl. old versions)
Edit CORE below to choose which scripts are printed in full.
"""
import os, re, sys, html, time, zipfile

ROOT = os.path.expanduser("~/gromacs_projects")
OUTDIR = os.path.expanduser("~/gromacs_projects/monolayer_benchmark/notebook")
EXTS = (".py", ".sh", ".pml")
SKIP_DIRS = {".git", "__pycache__", ".ipynb_checkpoints", "notebook"}
NOT_MINE = ["membrane-protein-main", "m3_lipids", "martini-forcefields"]   # third-party code
OLD = re.compile(r"_before_|_backup|_v1_lines|_\d{8}\.(py|sh|pml)$")

A = "monolayer_benchmark/analysis/"
CORE = [  # printed in full; paths relative to ~/gromacs_projects
    "monolayer_benchmark/spc_monolayer/structures/extracted_models/transfer_palmitoyl_fixed.py",
    "monolayer_benchmark/spc_monolayer/martinize2_cysp.py",
    A + "check_stage_continuity.py",
    A + "isotherm/isotherm_none_sim30.py", A + "isotherm/isotherm_sim30_blocks.py",
    A + "isotherm/holes_ladder_r1/holes.py", A + "isotherm/pore_known_answer.py",
    A + "depth/fit_count.py", A + "depth/depth_tilt.py", A + "depth/known_answer_depth.py",
    A + "depth/palm_depth.py",
    A + "hypothesis/hypothesis_test.py", A + "hypothesis/robustness_radius.py",
    A + "exclusions/apply_exclusions.py",
    A + "contacts/popg_contacts.py", A + "contacts/spot_check_contacts.py",
    A + "order/tail_order.py", A + "order/known_answer_order.py",
    A + "hysteresis/hysteresis.py",
    A + "buckling/roughness.py", A + "buckling/roughness_far.py",
    A + "poster/check_order_vs_apl.py",
    A + "poster/fig_isotherm_validation.py", A + "poster/fig_main_result.py",
    A + "poster/fig_film_behavior.py", A + "poster/fig_other_results.py",
]

args = sys.argv[1:]
excl = NOT_MINE + [args[i + 1] for i, a in enumerate(args) if a == "--exclude" and i + 1 < len(args)]

cur, old = [], []
for d, subs, names in os.walk(ROOT):
    subs[:] = sorted(s for s in subs
                     if s not in SKIP_DIRS and not any(e in os.path.join(d, s) for e in excl))
    for n in sorted(names):
        p = os.path.join(d, n)
        if n.endswith(EXTS) and os.path.getsize(p) < 300_000:
            (old if OLD.search(n) else cur).append(p)

rel = lambda p: os.path.relpath(p, ROOT)
def info(p):
    with open(p, errors="replace") as f:
        L = f.read().splitlines()
    return L, time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(p)))

core_set = set(CORE)
missing = [c for c in CORE if c not in {rel(p) for p in cur}]
printed = cur if "--all" in args else [p for p in cur if rel(p) in core_set]
n_print = sum(len(info(p)[0]) for p in printed)

if "--list" in args:
    print(f"Own scripts: {len(cur)} current + {len(old)} old versions (excluded: {', '.join(excl)})")
    print(f"Printed in full: {len(printed)} scripts, {n_print} lines (~{n_print // 60 + len(printed)} pages at 8 pt)")
    for p in printed: print("   ★", rel(p))
    if missing: print("\nCORE entries not found (check the paths):\n   " + "\n   ".join(missing))
    sys.exit()

os.makedirs(OUTDIR, exist_ok=True)
out = os.path.join(OUTDIR, "scripts_appendix.html")
h = ['<!DOCTYPE html><html><head><meta charset="utf-8"><title>Scripts appendix</title><style>',
     'body{font-family:Arial,sans-serif;font-size:10pt;margin:0.6in}',
     'table{border-collapse:collapse;font-size:8pt}td,th{border:1px solid #999;padding:1px 5px;text-align:left}',
     'h2{page-break-before:always;font-size:11pt;margin-bottom:2px}.meta{color:#555;font-size:8.5pt}',
     'pre{font-family:Consolas,monospace;font-size:8pt;white-space:pre-wrap;line-height:1.25}',
     '</style></head><body><h1>Appendix: analysis and setup scripts</h1>',
     f'<p>Compiled {time.strftime("%Y-%m-%d")}. Dates are each file\'s last-modified time. '
     'Scripts were written with an AI assistant (Claude, Anthropic) to the student\'s specifications; '
     'see the AI use log. ★ = printed in full below (scripts that produced or validated reported results). '
     'All scripts, including earlier versions, are in the digital appendix (scripts_all.zip). '
     'Third-party code (Martini repositories) is not included.</p>',
     '<table><tr><th>★</th><th>Script</th><th>Last modified</th><th>Lines</th></tr>']
for p in cur:
    L, t = info(p)
    star = "★" if p in printed else ""
    h.append(f'<tr><td>{star}</td><td>{html.escape(rel(p))}</td><td>{t}</td><td>{len(L)}</td></tr>')
for p in old:
    L, t = info(p)
    h.append(f'<tr><td></td><td>{html.escape(rel(p))} (earlier version)</td><td>{t}</td><td>{len(L)}</td></tr>')
h.append('</table>')
for i, p in enumerate(printed, 1):
    L, t = info(p)
    h.append(f'<h2>{i}. {html.escape(rel(p))}</h2><div class="meta">Last modified {t} · {len(L)} lines</div><pre>')
    h.extend(f'{k:4d}  {html.escape(x)}' for k, x in enumerate(L, 1))
    h.append('</pre>')
h.append('</body></html>')
with open(out, "w") as f:
    f.write("\n".join(h))
print(f"Wrote {out}: index of {len(cur) + len(old)} scripts, {len(printed)} printed in full (~{n_print // 60 + len(printed)} pages)")

if "--zip" in args:
    z = os.path.join(OUTDIR, "scripts_all.zip")
    with zipfile.ZipFile(z, "w", zipfile.ZIP_DEFLATED) as zf:
        for p in cur + old:
            zf.write(p, rel(p))
    print(f"Wrote {z} ({len(cur) + len(old)} files)")
