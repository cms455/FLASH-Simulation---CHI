#!/usr/bin/env python3
"""Plot diagnostics from FLASH edep.dat and edep.log files."""

import numpy as np
import matplotlib.pyplot as plt
import re
import os

outdir = os.path.dirname(os.path.abspath(__file__))

# ---- Parse edep.dat ----
dat_file = os.path.join(outdir, "edep.dat")
data = np.loadtxt(dat_file, skiprows=1)
time_ns = data[:, 0] * 1e9  # convert s to ns
mass = data[:, 1]
xmom = data[:, 2]
ymom = data[:, 3]
E_total = data[:, 4]
E_kinetic = data[:, 5]
E_internal = data[:, 6]

# ---- Parse edep.log for step info ----
log_file = os.path.join(outdir, "edep.log")
steps, log_times, log_dts = [], [], []
blocks = []
block_times = []

with open(log_file, "r") as f:
    for line in f:
        # Match step lines: step: n=XX t=XX dt=XX
        m = re.search(r"step:\s+n=(\d+)\s+t=([\d.E+-]+)\s+dt=([\d.E+-]+)", line)
        if m:
            steps.append(int(m.group(1)))
            log_times.append(float(m.group(2)))
            log_dts.append(float(m.group(3)))
        # Match block count lines
        m2 = re.search(r"tot blks requested:\s+(\d+)", line)
        if m2:
            blocks.append(int(m2.group(1)))
            # Use the last logged time
            if log_times:
                block_times.append(log_times[-1])

log_times_ns = np.array(log_times) * 1e9
log_dts = np.array(log_dts)

# ---- Create figure with subplots ----
fig, axes = plt.subplots(2, 2, figsize=(14, 10))
fig.suptitle("FLASH Energy Deposit Ring — Run Diagnostics", fontsize=14, fontweight="bold")

# 1. Mass conservation
ax = axes[0, 0]
mass_rel = (mass - mass[0]) / mass[0] * 100
ax.plot(time_ns, mass_rel, "b-", linewidth=0.8)
ax.set_xlabel("Time (ns)")
ax.set_ylabel("Relative Mass Change (%)")
ax.set_title("Mass Conservation")
ax.grid(True, alpha=0.3)
ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, 3))

# 2. Momentum
ax = axes[0, 1]
mom_mag = np.sqrt(xmom**2 + ymom**2)
ax.plot(time_ns, xmom, "r-", linewidth=0.8, label="x-momentum", alpha=0.7)
ax.plot(time_ns, ymom, "b-", linewidth=0.8, label="y-momentum", alpha=0.7)
ax.plot(time_ns, mom_mag, "k--", linewidth=0.8, label="|momentum|", alpha=0.7)
ax.set_xlabel("Time (ns)")
ax.set_ylabel("Momentum (g·cm/s)")
ax.set_title("Momentum (should be ~0 by symmetry)")
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)
ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, 3))

# 3. Timestep evolution
ax = axes[1, 0]
ax.plot(log_times_ns, log_dts * 1e12, "g-", linewidth=0.5)
ax.set_xlabel("Time (ns)")
ax.set_ylabel("dt (ps)")
ax.set_title("Timestep Evolution")
ax.grid(True, alpha=0.3)
ax.set_ylim(bottom=0)

# 4. Block count evolution
ax = axes[1, 1]
if blocks:
    block_times_ns = np.array(block_times) * 1e9
    ax.plot(block_times_ns, blocks, "m-o", markersize=3, linewidth=1)
    ax.set_xlabel("Time (ns)")
    ax.set_ylabel("Total Blocks")
    ax.set_title("AMR Block Count")
    ax.grid(True, alpha=0.3)
else:
    ax.text(0.5, 0.5, "No block data found", ha="center", va="center", transform=ax.transAxes)
    ax.set_title("AMR Block Count")

plt.tight_layout()
plt.savefig(os.path.join(outdir, "plots", "run_diagnostics.png"), dpi=150, bbox_inches="tight")
plt.close()

print(f"Saved run_diagnostics.png")
print(f"Data range: t = {time_ns[0]:.2f} to {time_ns[-1]:.2f} ns")
print(f"Steps: {steps[0] if steps else '?'} to {steps[-1] if steps else '?'}")
print(f"Mass conservation: {mass_rel[-1]:.2e} %")
print(f"Final momentum magnitude: {mom_mag[-1]:.2e} g*cm/s")
if blocks:
    print(f"Block count: {blocks[0]} to {blocks[-1]}")
