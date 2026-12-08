import os, sys, re, subprocess, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPS = [int(x) for x in sys.argv[1:]] or [1]
TAGS = ["cysp", "cys", "none"]
LADDER = [30, 20, 10, 0, 10, 20, 30, 40]
GAMMA_W = 27.1          # Martini 3 water slab reference (mN/m per interface)
NAMES = ["Box-X", "Box-Y", "Box-Z", "Pres-XX", "Pres-YY", "Pres-ZZ", "T-Membrane", "T-Solvent"]

def read_xvg(path):
    hdr, rows = [], []
    for l in open(path):
        if l.startswith("@ s"):
            hdr.append(l.split('"')[1])
        elif not l.startswith(("#", "@")) and l.strip():
            rows.append([float(x) for x in l.split()])
    return hdr, np.array(rows)

def nlipids(tag):
    cnt = {}
    for l in open(f"sim12_{tag}/system.top"):
        t = l.split()
        if len(t) == 2 and t[1].isdigit():
            cnt[t[0]] = cnt.get(t[0], 0) + int(t[1])
    return sum(cnt.get(k, 0) for k in ("DPPC", "POPG", "CHOL"))

def sem(v):
    b = [x.mean() for x in np.array_split(v, 5)]
    return np.std(b, ddof=1) / math.sqrt(5)

results = {}
for tag in TAGS:
    for rep in REPS:
        D = f"sim12_{tag}/ladder_r{rep}"
        if not os.path.isdir(D):
            continue
        nl = nlipids(tag)
        rows = []
        for k, g in enumerate(LADDER, 1):
            name = f"{D}/s{k}"
            if not os.path.exists(name + ".gro"):
                break
            xvg = name + "_an.xvg"
            if os.path.exists(xvg):
                os.remove(xvg)
            subprocess.run(["gmx", "energy", "-f", name + ".edr", "-o", xvg],
                           input="\n".join(NAMES) + "\n\n", capture_output=True, text=True)
            hdr, A = read_xvg(xvg)
            col = lambda n: A[:, hdr.index(n) + 1]
            t = (A[:, 0] - A[0, 0]) / 1000.0
            apl = col("Box-X") * col("Box-Y") / (nl / 2)
            PL = (col("Pres-XX") + col("Pres-YY")) / 2
            gam = (col("Box-Z") / 2) * (col("Pres-ZZ") - PL) * 0.1
            tmax = t.max()
            late = t >= tmax / 2
            w1, w2 = (t >= tmax * 0.5) & (t < tmax * 0.75), t >= tmax * 0.75
            rows.append(dict(k=k, nominal=g, apl=apl[late].mean(), apl_se=sem(apl[late]), gam=gam[late].mean(), gam_se=sem(gam[late]),
                             pi=GAMMA_W - gam[late].mean(), PL=PL[late].mean(), PN=col("Pres-ZZ")[late].mean(),
                             T=(col("T-Membrane")[late].mean() + col("T-Solvent")[late].mean()) / 2,
                             drift=apl[w2].mean() - apl[w1].mean(), t=t, apl_t=apl, gam_t=gam, tmax=tmax))
        results[(tag, rep)] = rows

for (tag, rep), rows in results.items():
    print(f"\n=== {tag}, replica {rep}: {len(rows)} of {len(LADDER)} steps finished; {nlipids(tag) // 2} lipids per leaflet ===")
    print(f"{'step':>4}{'nominal':>9}{'P_L bar':>9}{'P_N bar':>9}{'area/lipid nm2':>20}{'tension mN/m':>18}{'pi mN/m':>9}{'T K':>7}{'drift nm2':>11}")
    for r in rows:
        print(f"{r['k']:>4}{r['nominal']:>9}{r['PL']:>9.1f}{r['PN']:>9.1f}{r['apl']:>12.4f} +/- {r['apl_se']:.4f}{r['gam']:>10.1f} +/- {r['gam_se']:.1f}"
              f"{r['pi']:>9.1f}{r['T']:>7.1f}{r['drift']:>+11.4f}")
print("\nnotes: values are means over the second half of each step (block errors, 5 blocks); 'area/lipid' is box area per lipid per leaflet including the protein footprint;")
print("drift = mean area/lipid in the last quarter of the step minus the third quarter (compare with the errors above: a drift larger than about 2 errors means the step was not converged); pi = 27.1 - tension.")

if results:
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    colors = {"cysp": "tab:red", "cys": "tab:blue", "none": "tab:gray"}
    for (tag, rep), rows in results.items():
        if not rows:
            continue
        x = [r["apl"] for r in rows]; y = [r["gam"] for r in rows]
        axes[0].errorbar(x, y, xerr=[r["apl_se"] for r in rows], yerr=[r["gam_se"] for r in rows],
                         marker="o", ls="-", color=colors[tag], alpha=0.8, label=f"{tag} rep {rep}")
        for r in rows:
            axes[0].annotate(str(r["k"]), (r["apl"], r["gam"]), fontsize=8, xytext=(3, 3), textcoords="offset points")
        tt, aa, off = [], [], 0.0
        for r in rows:
            tt.append(r["t"] + off); aa.append(r["apl_t"]); off += r["tmax"]
        axes[1].plot(np.concatenate(tt), np.concatenate(aa), color=colors[tag], lw=0.8, alpha=0.8, label=f"{tag} rep {rep}")
    axes[0].axhline(GAMMA_W, color="k", ls=":", lw=1)
    axes[0].text(axes[0].get_xlim()[0], GAMMA_W + 0.5, "clean water surface (27.1)", fontsize=8)
    axes[0].set_xlabel("box area per lipid (nm$^2$)"); axes[0].set_ylabel("surface tension per interface (mN/m)")
    axes[0].set_title("isotherm (numbers = ladder step)"); axes[0].legend(fontsize=8)
    axes[1].set_xlabel("time over the ladder (ns)"); axes[1].set_ylabel("box area per lipid (nm$^2$)")
    axes[1].set_title("area per lipid versus time"); axes[1].legend(fontsize=8)
    fig.tight_layout()
    out = "analysis_ladder_" + "_".join(str(r) for r in REPS) + ".png"
    fig.savefig(out, dpi=130)
    with open(out.replace(".png", ".csv"), "w") as f:
        f.write("system,replica,step,nominal_mNm,area_per_lipid_nm2,area_se,tension_mNm,tension_se,pi_mNm,PL_bar,PN_bar,T_K,drift_nm2\n")
        for (tag, rep), rows in results.items():
            for r in rows:
                f.write(f"{tag},{rep},{r['k']},{r['nominal']},{r['apl']:.5f},{r['apl_se']:.5f},{r['gam']:.3f},{r['gam_se']:.3f},{r['pi']:.3f},{r['PL']:.2f},{r['PN']:.2f},{r['T']:.2f},{r['drift']:.5f}\n")
    print(f"\nsaved {out} and {out.replace('.png', '.csv')}")
