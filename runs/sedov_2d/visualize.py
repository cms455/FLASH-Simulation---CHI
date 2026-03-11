#!/usr/bin/env python3
"""
Visualize FLASH Sedov explosion output (AMR-aware, h5py + matplotlib).

Usage:
    python visualize.py                              # Plot final checkpoint
    python visualize.py checkpoints/sedov_hdf5_chk_0005   # Specific file
    python visualize.py --all                        # All checkpoints
    python visualize.py --evolution                  # Time evolution panel
"""

import sys
import os
import glob
import numpy as np
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.collections import PatchCollection
import matplotlib.colors as mcolors


def find_checkpoint_files():
    """Find checkpoint files in current dir or checkpoints/ subdir."""
    files = sorted(glob.glob("sedov_hdf5_chk_*"))
    if not files:
        files = sorted(glob.glob("checkpoints/sedov_hdf5_chk_*"))
    return files


def find_plotfiles():
    """Find plot files in current dir or plotfiles/ subdir."""
    files = sorted(glob.glob("sedov_hdf5_plt_cnt_*"))
    if not files:
        files = sorted(glob.glob("plotfiles/sedov_hdf5_plt_cnt_*"))
    return files


def read_flash_2d(filepath, field="dens"):
    """Read a FLASH AMR file and return block data for leaf blocks."""
    with h5py.File(filepath, "r") as f:
        node_type = f["node type"][:]
        bounding_box = f["bounding box"][:]  # (nblocks, 3, 2)
        refine_level = f["refine level"][:]
        data = f[field][:]  # (nblocks, nzb, nyb, nxb)

        # Get simulation time
        sim_time = 0.0
        scalars = f["real scalars"][:]
        for name, val in scalars:
            if b"time" in name.strip():
                sim_time = val
                break

    # Only leaf blocks (node_type == 1)
    leaf_mask = node_type == 1
    return {
        "data": data[leaf_mask, 0, :, :],  # (nleaf, nyb, nxb)
        "bbox": bounding_box[leaf_mask],    # (nleaf, 3, 2)
        "level": refine_level[leaf_mask],
        "time": sim_time,
    }


def render_amr_field(ax, block_info, cmap="inferno", vmin=None, vmax=None,
                     log_scale=True, show_grid=False):
    """Render AMR block data onto a matplotlib axes using imshow per block."""
    data = block_info["data"]
    bbox = block_info["bbox"]

    all_vals = data.flatten()
    if log_scale:
        all_vals = all_vals[all_vals > 0]
        if vmin is None:
            vmin = np.log10(all_vals.min())
        if vmax is None:
            vmax = np.log10(all_vals.max())
    else:
        if vmin is None:
            vmin = all_vals.min()
        if vmax is None:
            vmax = all_vals.max()

    colormap = plt.get_cmap(cmap)
    norm = plt.Normalize(vmin=vmin, vmax=vmax)

    for i in range(len(data)):
        xlo, xhi = bbox[i, 0, 0], bbox[i, 0, 1]
        ylo, yhi = bbox[i, 1, 0], bbox[i, 1, 1]
        block = data[i]  # (nyb, nxb)

        if log_scale:
            block = np.log10(np.clip(block, 10**vmin, None))

        ax.imshow(block, extent=[xlo, xhi, ylo, yhi],
                  origin="lower", cmap=cmap, vmin=vmin, vmax=vmax,
                  interpolation="nearest", aspect="equal")

        if show_grid:
            rect = Rectangle((xlo, ylo), xhi - xlo, yhi - ylo,
                              linewidth=0.3, edgecolor="gray",
                              facecolor="none", alpha=0.5)
            ax.add_patch(rect)

    # Create a ScalarMappable for the colorbar
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    return sm, vmin, vmax


def plot_single_file(filepath, output_dir="plots"):
    """Create a 2x2 panel plot for a single FLASH output file."""
    os.makedirs(output_dir, exist_ok=True)
    basename = os.path.basename(filepath)

    fields = {
        "dens": {"label": "Density", "cmap": "inferno", "log": True,
                 "unit": "g/cm³"},
        "pres": {"label": "Pressure", "cmap": "magma", "log": True,
                 "unit": "dyn/cm²"},
        "temp": {"label": "Temperature", "cmap": "hot", "log": True,
                 "unit": "K"},
        "velx": {"label": "Velocity (x)", "cmap": "RdBu_r", "log": False,
                 "unit": "cm/s"},
    }

    # Check which fields exist
    with h5py.File(filepath, "r") as f:
        available = [k for k in fields if k in f]

    if len(available) < 4:
        available = available[:len(available)]
    else:
        available = available[:4]

    fig, axes = plt.subplots(2, 2, figsize=(14, 12))
    axes = axes.flatten()

    sim_time = None
    for idx, field_name in enumerate(available):
        ax = axes[idx]
        info = read_flash_2d(filepath, field_name)
        if sim_time is None:
            sim_time = info["time"]

        cfg = fields[field_name]
        sm, _, _ = render_amr_field(ax, info, cmap=cfg["cmap"],
                                     log_scale=cfg["log"], show_grid=True)

        cb = fig.colorbar(sm, ax=ax, shrink=0.85, pad=0.02)
        prefix = "log₁₀ " if cfg["log"] else ""
        cb.set_label(f"{prefix}{cfg['label']} [{cfg['unit']}]", fontsize=10)

        ax.set_title(f"{cfg['label']}", fontsize=13, fontweight="bold")
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)

    # Hide unused axes
    for idx in range(len(available), 4):
        axes[idx].set_visible(False)

    fig.suptitle(f"Sedov Explosion — {basename}\nt = {sim_time:.6f} s",
                 fontsize=15, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.95])

    outfile = os.path.join(output_dir, f"{basename}_panel.png")
    fig.savefig(outfile, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outfile}")
    return outfile


def plot_density_only(filepath, output_dir="plots"):
    """Create a single high-res density plot with AMR grid overlay."""
    os.makedirs(output_dir, exist_ok=True)
    basename = os.path.basename(filepath)

    info = read_flash_2d(filepath, "dens")

    fig, ax = plt.subplots(1, 1, figsize=(10, 9))
    sm, _, _ = render_amr_field(ax, info, cmap="inferno",
                                 log_scale=True, show_grid=True)

    cb = fig.colorbar(sm, ax=ax, shrink=0.9, pad=0.02)
    cb.set_label("log₁₀ Density [g/cm³]", fontsize=12)

    ax.set_title(f"Sedov Explosion — Density\nt = {info['time']:.6f} s",
                 fontsize=14, fontweight="bold")
    ax.set_xlabel("x", fontsize=12)
    ax.set_ylabel("y", fontsize=12)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")

    outfile = os.path.join(output_dir, f"{basename}_density.png")
    fig.savefig(outfile, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outfile}")
    return outfile


def plot_evolution(output_dir="plots"):
    """Create a time-evolution panel showing density at multiple times."""
    files = find_checkpoint_files()
    if not files:
        print("No checkpoint files found for evolution plot.")
        return

    # Pick evenly spaced snapshots (up to 6)
    n = min(6, len(files))
    indices = np.linspace(0, len(files) - 1, n, dtype=int)
    selected = [files[i] for i in indices]

    ncols = 3
    nrows = (n + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(5 * ncols, 4.5 * nrows))
    if nrows == 1:
        axes = axes.reshape(1, -1)
    axes = axes.flatten()

    # Get global density range
    global_min, global_max = np.inf, -np.inf
    for fp in selected:
        info = read_flash_2d(fp, "dens")
        d = info["data"].flatten()
        d = d[d > 0]
        global_min = min(global_min, np.log10(d.min()))
        global_max = max(global_max, np.log10(d.max()))

    for idx, fp in enumerate(selected):
        ax = axes[idx]
        info = read_flash_2d(fp, "dens")
        sm, _, _ = render_amr_field(ax, info, cmap="inferno",
                                     log_scale=True, show_grid=False,
                                     vmin=global_min, vmax=global_max)
        ax.set_title(f"t = {info['time']:.5f} s", fontsize=11, fontweight="bold")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        ax.set_xlabel("x")
        ax.set_ylabel("y")

    for idx in range(len(selected), len(axes)):
        axes[idx].set_visible(False)

    fig.suptitle("Sedov Explosion — Density Evolution",
                 fontsize=15, fontweight="bold", y=1.01)

    # Single colorbar
    cbar_ax = fig.add_axes([0.92, 0.15, 0.02, 0.7])
    norm = plt.Normalize(vmin=global_min, vmax=global_max)
    sm = plt.cm.ScalarMappable(cmap="inferno", norm=norm)
    sm.set_array([])
    fig.colorbar(sm, cax=cbar_ax, label="log₁₀ Density [g/cm³]")

    fig.tight_layout(rect=[0, 0, 0.91, 0.97])

    outfile = os.path.join(output_dir, "sedov_density_evolution.png")
    fig.savefig(outfile, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outfile}")
    return outfile


def plot_radial_profile(filepath, output_dir="plots"):
    """Plot radial profiles of density, pressure, temperature vs analytical."""
    os.makedirs(output_dir, exist_ok=True)
    basename = os.path.basename(filepath)

    fields = ["dens", "pres", "temp"]
    labels = ["Density", "Pressure", "Temperature"]
    colors = ["#e63946", "#457b9d", "#e9c46a"]

    fig, axes = plt.subplots(1, 3, figsize=(18, 5))

    for idx, (field, label, color) in enumerate(zip(fields, labels, colors)):
        info = read_flash_2d(filepath, field)
        data = info["data"]
        bbox = info["bbox"]

        # Compute radial distance from center (0.5, 0.5) for each cell
        radii = []
        values = []
        nyb, nxb = data.shape[1], data.shape[2]

        for i in range(len(data)):
            xlo, xhi = bbox[i, 0, 0], bbox[i, 0, 1]
            ylo, yhi = bbox[i, 1, 0], bbox[i, 1, 1]
            dx = (xhi - xlo) / nxb
            dy = (yhi - ylo) / nyb

            for jj in range(nyb):
                for ii in range(nxb):
                    cx = xlo + (ii + 0.5) * dx
                    cy = ylo + (jj + 0.5) * dy
                    r = np.sqrt((cx - 0.5)**2 + (cy - 0.5)**2)
                    radii.append(r)
                    values.append(data[i, jj, ii])

        radii = np.array(radii)
        values = np.array(values)

        ax = axes[idx]
        # Subsample for scatter (too many points otherwise)
        step = max(1, len(radii) // 5000)
        ax.scatter(radii[::step], values[::step], s=0.3, alpha=0.4,
                   color=color, rasterized=True)

        # Bin-averaged profile
        rbins = np.linspace(0, 0.5 * np.sqrt(2), 100)
        rmid = 0.5 * (rbins[:-1] + rbins[1:])
        bin_idx = np.digitize(radii, rbins)
        bin_avg = np.array([values[bin_idx == j].mean()
                            if np.any(bin_idx == j) else np.nan
                            for j in range(1, len(rbins))])

        ax.plot(rmid, bin_avg, color="black", linewidth=2, label="Bin average")

        ax.set_xlabel("Radius from center", fontsize=11)
        ax.set_ylabel(label, fontsize=11)
        ax.set_title(f"{label} vs Radius", fontsize=12, fontweight="bold")
        ax.set_yscale("log")
        ax.legend(fontsize=9)
        ax.grid(True, alpha=0.3)

    fig.suptitle(f"Sedov Radial Profiles — t = {info['time']:.6f} s",
                 fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])

    outfile = os.path.join(output_dir, f"{basename}_radial_profiles.png")
    fig.savefig(outfile, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outfile}")
    return outfile


def plot_amr_levels(filepath, output_dir="plots"):
    """Visualize AMR refinement levels."""
    os.makedirs(output_dir, exist_ok=True)
    basename = os.path.basename(filepath)

    with h5py.File(filepath, "r") as f:
        node_type = f["node type"][:]
        bbox = f["bounding box"][:]
        levels = f["refine level"][:]
        scalars = f["real scalars"][:]
        sim_time = 0.0
        for name, val in scalars:
            if b"time" in name.strip():
                sim_time = val
                break

    leaf_mask = node_type == 1
    bbox = bbox[leaf_mask]
    levels = levels[leaf_mask]

    fig, ax = plt.subplots(1, 1, figsize=(10, 9))

    max_level = levels.max()
    min_level = levels.min()
    cmap = plt.get_cmap("viridis", max_level - min_level + 1)

    for i in range(len(levels)):
        xlo, xhi = bbox[i, 0, 0], bbox[i, 0, 1]
        ylo, yhi = bbox[i, 1, 0], bbox[i, 1, 1]
        color = cmap((levels[i] - min_level) / max(1, max_level - min_level))
        rect = Rectangle((xlo, ylo), xhi - xlo, yhi - ylo,
                          facecolor=color, edgecolor="black",
                          linewidth=0.3, alpha=0.85)
        ax.add_patch(rect)

    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.set_xlabel("x", fontsize=12)
    ax.set_ylabel("y", fontsize=12)
    ax.set_title(f"AMR Refinement Levels — t = {sim_time:.6f} s\n"
                 f"Leaf blocks: {len(levels)}, Max level: {max_level}",
                 fontsize=13, fontweight="bold")

    norm = mcolors.Normalize(vmin=min_level - 0.5, vmax=max_level + 0.5)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cb = fig.colorbar(sm, ax=ax, ticks=range(min_level, max_level + 1),
                      shrink=0.9)
    cb.set_label("Refinement Level", fontsize=12)

    outfile = os.path.join(output_dir, f"{basename}_amr_levels.png")
    fig.savefig(outfile, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outfile}")
    return outfile


def main():
    mode = "single"
    files = []

    if len(sys.argv) > 1:
        if sys.argv[1] == "--all":
            mode = "all"
        elif sys.argv[1] == "--evolution":
            mode = "evolution"
        else:
            files = [sys.argv[1]]
            mode = "single"

    if mode == "evolution":
        print("Generating time evolution plot...")
        plot_evolution()
        # Also do radial profile of final state
        chk_files = find_checkpoint_files()
        if chk_files:
            print("Generating radial profiles of final state...")
            plot_radial_profile(chk_files[-1])
        return

    if not files:
        files = find_checkpoint_files()

    if not files:
        print("No output files found. Run the simulation first.")
        return

    if mode == "single" and len(files) > 1:
        files = [files[-1]]

    for fp in files:
        basename = os.path.basename(fp)
        print(f"\nProcessing {basename}...")
        plot_single_file(fp)
        plot_density_only(fp)
        plot_radial_profile(fp)
        plot_amr_levels(fp)

    # Always generate evolution if processing all
    if mode == "all":
        print("\nGenerating time evolution plot...")
        plot_evolution()

    print(f"\nAll plots saved to plots/ directory.")


if __name__ == "__main__":
    main()
