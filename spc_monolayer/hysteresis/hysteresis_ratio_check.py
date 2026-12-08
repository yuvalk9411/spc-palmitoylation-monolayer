"""Read-only: size of each hysteresis difference (expansion - compression) relative to its
uncertainty, for the 18 comparisons (3 systems x 3 tensions x 2 measures).
ratio_rep = |mean| / (SD / sqrt(n))  (replica-to-replica spread)
ratio_blk = |mean| / mean block SE   (within-run noise)
No formal test: ratios well under 2 mean the difference is smaller than its uncertainty."""
import os
import numpy as np
import pandas as pd
pd.set_option("display.width", 200)
p = os.path.expanduser("~/gromacs_projects/monolayer_benchmark/analysis/hysteresis/hysteresis_summary.csv")
d = pd.read_csv(p)
rows = []
for _, r in d.iterrows():
    for m, unit in [("dAPL", "nm2"), ("dS", "")]:
        mean, sd, blk, n = r[f"{m}_mean"], r[f"{m}_SD"], r[f"{m}_blockSE_mean"], int(r.n)
        se_rep = sd / np.sqrt(n) if n > 1 and sd > 0 else np.nan
        rows.append(dict(system=r.system.replace("sim30_", "").replace("cyspnd", "cysp"),
                         target=int(r.target_mN_m), measure=m, n=n, mean=mean,
                         ratio_rep=abs(mean) / se_rep if se_rep == se_rep else np.nan,
                         ratio_blk=abs(mean) / blk if blk > 0 else np.nan))
t = pd.DataFrame(rows)
print(t.to_string(index=False, float_format=lambda v: f"{v:.4f}" if abs(v) < 0.1 else f"{v:.2f}"))
print(f"\nlargest ratio vs replica SE: {t.ratio_rep.max():.2f}   largest ratio vs block SE: {t.ratio_blk.max():.2f}")
print(f"comparisons with either ratio >= 2: {int(((t.ratio_rep >= 2) | (t.ratio_blk >= 2)).sum())} of {len(t)}")
