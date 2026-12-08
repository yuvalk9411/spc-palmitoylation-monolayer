#!/usr/bin/env python3
"""Replot POPG share of SP-C phospholipid contacts vs area per lipid (compression stages)
from popg_contacts_per_replica.csv. No re-analysis.
Replicas are offset slightly along x (X_OFFSET) so identical points don't hide each other;
say so in the figure caption. The CSV keeps the true values."""
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

D = os.path.expanduser("~/gromacs_projects/monolayer_benchmark/analysis/contacts")
# ---- settings ----
PLOT_STAGES = ["s1", "s2", "s3", "s4"]
X_OFFSET = 0.0015                       # nm^2 between replicas (r1 -, r2 0, r3 +); 0 = no offset
REP_SHIFT = {"ladder_r1": -1, "ladder_r2": 0, "ladder_r3": 1}
SYSTEMS = {"sim30_cys":    ("Non-palmitoylated SP-C", "#2a78d6", "o"),
           "sim30_cyspnd": ("Palmitoylated SP-C",     "#eb6834", "^")}
OUTNAME = "popg_contacts_compression_v2"
# ------------------
rows = [r for r in csv.DictReader(open(os.path.join(D, "popg_contacts_per_replica.csv")))
        if r["stage"] in PLOT_STAGES]

plt.rcParams.update({"font.size": 12, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(figsize=(8.5, 5))
handles = []
for sysname, (label, color, marker) in SYSTEMS.items():
    s = [r for r in rows if r["system"] == sysname]
    x = [float(r["APL_all_nm2"]) + REP_SHIFT[r["replica"]] * X_OFFSET for r in s]
    y = [float(r["POPG_pct"]) for r in s]
    ax.scatter(x, y, s=70, color=color, marker=marker, edgecolor="white", linewidth=1.5, zorder=3)
    handles.append(Line2D([], [], color=color, marker=marker, linestyle="none", markersize=9,
                          markeredgecolor="white", label=label))
share = np.mean([float(r["POPG_share_of_PL_pct"]) for r in rows])
ax.axhline(share, color="#8a8a85", linestyle="--", linewidth=1.5, zorder=1)
handles.append(Line2D([], [], color="#8a8a85", linestyle="--", linewidth=1.5,
                      label=f"Random mixing (~{share:.0f}%)"))
for stg in PLOT_STAGES:
    s = [r for r in rows if r["stage"] == stg]
    if s:
        ax.annotate(stg, (np.mean([float(r["APL_all_nm2"]) for r in s]), max(float(r["POPG_pct"]) for r in s)),
                    textcoords="offset points", xytext=(0, 10), ha="center", color="#5f5e58", fontsize=11)
ax.set_xlabel("Area per lipid (nm²)")
ax.set_ylabel("POPG share of SP-C\nphospholipid contacts (%)")
ax.grid(True, color="#e6e5e0", linewidth=0.8, zorder=0)
ax.set_ylim(bottom=min(share - 3, ax.get_ylim()[0]))
ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1), frameon=True,
          edgecolor="#c3c2b7", fancybox=False, borderpad=0.8)
fig.tight_layout()
for ext in ("png", "svg"):
    fig.savefig(os.path.join(D, f"{OUTNAME}.{ext}"), dpi=300, bbox_inches="tight")
print(f"Saved {D}/{OUTNAME}.png and .svg  (replica x-offset = {X_OFFSET} nm²)")
