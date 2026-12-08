from pathlib import Path
import matplotlib.pyplot as plt

input_file = Path("monolayer/nvt_posres100_diagnostic.xvg")
output_file = Path("monolayer/nvt_posres100_diagnostic.png")

# Read GROMACS XVG data, ignoring its metadata and comments.
data = []
with input_file.open() as f:
    for line in f:
        line = line.strip()

        if not line or line.startswith(("#", "@", "&")):
            continue

        values = [float(v) for v in line.split()]
        if len(values) >= 6:
            data.append(values[:6])

if not data:
    raise ValueError(f"No usable energy data found in {input_file}")

time = [row[0] for row in data]

plots = [
    (1, "Position-restraint energy", "Energy (kJ/mol)"),
    (2, "Potential energy", "Energy (kJ/mol)"),
    (3, "Temperature", "Temperature (K)"),
    (4, "Pressure", "Pressure (bar)"),
    (5, "Surface-tension-related term", "Value (bar nm)"),
]

fig, axes = plt.subplots(
    nrows=5, ncols=1, figsize=(11, 13), sharex=True
)

for ax, (column, title, ylabel) in zip(axes, plots):
    values = [row[column] for row in data]

    ax.plot(time, values, marker="o", markersize=3)
    ax.set_title(title, loc="left")
    ax.set_ylabel(ylabel)
    ax.grid(True, alpha=0.3)

axes[-1].set_xlabel("Simulation time (ps)")
fig.suptitle("SP-C Monolayer Benchmark: NVT Energy Diagnostics")
fig.tight_layout()

fig.savefig(output_file, dpi=180, bbox_inches="tight")
print(f"Saved plot to: {output_file.resolve()}")
print(f"Frames plotted: {len(data)}")
print(f"Time range: {time[0]:.1f}–{time[-1]:.1f} ps")

plt.show()
