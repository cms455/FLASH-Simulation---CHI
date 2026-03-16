#!/usr/bin/env python3
"""
Visualize FLASH Single Laser Ring Shock output (AMR-aware, h5py + matplotlib).
2D cylindrical (r-z) geometry: x=r, y=z.

Generates:
  1. 2D field plots (pressure, density, temperature) for each checkpoint
  2. Radial profiles (P, rho, T vs r at z=midplane)
  3. Time evolution panels
  4. AMR refinement level maps

Usage:
    python visualize.py                              # Plot final checkpoint
    python visualize.py checkpoints/lrs_hdf5_chk_0005    # Specific file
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
import matplotlib.colors as mcolors


# Domain parameters (Cartesian x-y, 350 um x 350 um)
XMAX = 3.5e-2    # cm (350 um)
YMAX = 3.5e-2    # cm (350 um)
XCENTER = 1.75e-2  # cm (175 um)
YCENTER = 1.75e-2  # cm (175 um)


def find_checkpoint_files():
    """Find checkpoint files in current dir or checkpoints/ subdir."""
    files = sorted(glob.glob("lrs_hdf5_chk_*"))
    if not files:
        files = sorted(glob.glob("checkpoints/lrs_hdf5_chk_*"))
    return files


def find_plotfiles():
    """Find plot files in current dir or plotfiles/ subdir."""
    files = sorted(glob.glob("lrs_hdf5_plt_cnt_*"))
    if not files:
        files = sorted(glob.glob("plotfiles/lrs_hdf5_plt_cnt_*"))
    return files


def read_flash_2d(filepath, field="dens"):
    """Read a FLASH AMR file and return block data for leaf blocks."""
    with h5py.File(filepath, "r") as f:
        node_type = f["node type"][:]
        bounding_box = f["bounding box"][:]
        refine_level = f["refine level"][:]
        data = f[field][:]

        sim_time = 0.0
        scalars = f["real scalars"][:]
        for name, val in scalars:
            if b"time" in name.strip():
                sim_time = val
                break

    leaf_mask = node_type == 1
    return {
        "data": data[leaf_mask, 0, :, :],
        "bbox": bounding_box[leaf_mask],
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
        block = data[i]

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

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    return sm, vmin, vmax


def to_microns(x_cm):
    """Convert cm to micrometers."""
    return x_cm * 1.0e4


def to_ns(t_s):
    """Convert seconds to nanoseconds."""
    return t_s * 1.0e9


def plot_single_file(filepath, output_dir="plots"):
    """Create a 1x3 panel plot showing pressure, density, temperature."""
    os.makedirs(output_dir, exist_ok=True)
    basename = os.path.basename(filepath)

    fields = {
        "pres": {"label": "Pressure", "cmap": "magma", "log": False,
                 "unit": "GPa", "scale": 1.0e-10},
        "dens": {"label": "Density", "cmap": "inferno", "log": False,
                 "unit": "g/cm³", "scale": 1.0},
        "temp": {"label": "Temperature", "cmap": "hot", "log": True,
                 "unit": "K", "scale": 1.0},
    }

    # Check which fields exist
    with h5py.File(filepath, "r") as f:
        available = [k for k in fields if k in f]

    fig, axes = plt.subplots(1, len(available), figsize=(6 * len(available), 5.5))
    if len(available) == 1:
        axes = [axes]

    sim_time = None
    # Domain bounds in cm (Cartesian x-y)
    xmin_cm, xmax_cm = 0.0, XMAX
    ymin_cm, ymax_cm = 0.0, YMAX

    for idx, field_name in enumerate(available):
        ax = axes[idx]
        info = read_flash_2d(filepath, field_name)
        if sim_time is None:
            sim_time = info["time"]

        cfg = fields[field_name]
        if cfg.get("scale", 1.0) != 1.0:
            info["data"] = info["data"] * cfg["scale"]
        info["bbox"] = info["bbox"] * 1e4  # cm to um
        sm, _, _ = render_amr_field(ax, info, cmap=cfg["cmap"],
                                     log_scale=cfg["log"], show_grid=False)

        cb = fig.colorbar(sm, ax=ax, shrink=0.85, pad=0.02)
        prefix = "log10 " if cfg["log"] else ""
        cb.set_label(f"{prefix}{cfg['label']} [{cfg['unit']}]", fontsize=10)

        ax.set_title(f"{cfg['label']}", fontsize=13, fontweight="bold")
        ax.set_xlabel("x [um]")
        ax.set_ylabel("y [um]")
        ax.set_xlim(xmin_cm * 1e4, xmax_cm * 1e4)
        ax.set_ylim(ymin_cm * 1e4, ymax_cm * 1e4)

    t_ns = to_ns(sim_time) if sim_time else 0
    fig.suptitle(f"Laser Ring Shock in Water -- {basename}\nt = {t_ns:.3f} ns",
                 fontsize=14, fontweight="bold", y=1.02)
    fig.tight_layout(rect=[0, 0, 1, 0.95])

    outfile = os.path.join(output_dir, f"{basename}_panel.png")
    fig.savefig(outfile, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outfile}")
    return outfile


def plot_radial_profile(filepath, output_dir="plots"):
    """Plot radial profiles of pressure, density, temperature from center."""
    os.makedirs(output_dir, exist_ok=True)
    basename = os.path.basename(filepath)

    fields = ["pres", "dens", "temp"]
    labels = ["Pressure [GPa]", "Density [g/cm3]", "Temperature [K]"]
    scales = [1.0e-10, 1.0, 1.0]
    log_scales = [False, False, True]
    colors = ["#e63946", "#457b9d", "#e9c46a"]

    fig, axes = plt.subplots(1, 3, figsize=(18, 5))
    sim_time = None

    for idx, (field, label, color, scale, use_log) in enumerate(zip(fields, labels, colors, scales, log_scales)):
        info = read_flash_2d(filepath, field)
        if sim_time is None:
            sim_time = info["time"]
        data = info["data"]
        bbox = info["bbox"]

        radii = []
        values = []
        nyb, nxb = data.shape[1], data.shape[2]

        for i in range(len(data)):
            xlo, xhi = bbox[i, 0, 0], bbox[i, 0, 1]
            ylo, yhi = bbox[i, 1, 0], bbox[i, 1, 1]
            dx = (xhi - xlo) / nxb
            dy = (yhi - ylo) / nyb

            for jj in range(nyb):
                cy = ylo + (jj + 0.5) * dy
                for ii in range(nxb):
                    cx = xlo + (ii + 0.5) * dx
                    r = np.sqrt((cx - XCENTER)**2 + (cy - YCENTER)**2)
                    radii.append(r)
                    values.append(data[i, jj, ii])

        radii = np.array(radii)
        values = np.array(values) * scale

        # Convert radius to microns
        radii_um = to_microns(radii)

        ax = axes[idx]
        # Subsample for scatter
        step = max(1, len(radii) // 8000)
        ax.scatter(radii_um[::step], values[::step], s=0.2, alpha=0.3,
                   color=color, rasterized=True)

        # Bin-averaged profile
        r_max_um = to_microns(XMAX / 2)
        rbins = np.linspace(0, r_max_um, 200)
        rmid = 0.5 * (rbins[:-1] + rbins[1:])
        bin_idx = np.digitize(radii_um, rbins)
        bin_avg = np.array([values[bin_idx == j].mean()
                            if np.any(bin_idx == j) else np.nan
                            for j in range(1, len(rbins))])

        ax.plot(rmid, bin_avg, color="black", linewidth=1.5, label="Bin average")

        ax.set_xlabel("Radius from center [um]", fontsize=11)
        ax.set_ylabel(label, fontsize=11)
        ax.set_title(label.split("[")[0].strip() + " vs Radius",
                     fontsize=12, fontweight="bold")
        if use_log:
            ax.set_yscale("log")
        ax.set_xlim(0, to_microns(XMAX / 2))
        ax.legend(fontsize=9)
        ax.grid(True, alpha=0.3)

    t_ns = to_ns(sim_time) if sim_time else 0
    fig.suptitle(f"Laser Ring Shock Radial Profiles -- t = {t_ns:.3f} ns",
                 fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])

    outfile = os.path.join(output_dir, f"{basename}_radial_profiles.png")
    fig.savefig(outfile, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {outfile}")
    return outfile


def plot_evolution(output_dir="plots"):
    """Create time-evolution panels for pressure, density, and temperature."""
    files = find_checkpoint_files()
    if not files:
        print("No checkpoint files found for evolution plot.")
        return

    n = min(8, len(files))
    indices = np.linspace(0, len(files) - 1, n, dtype=int)
    selected = [files[i] for i in indices]

    evol_configs = [
        ("pres", "magma", "Pressure", "GPa", 1.0e-10, False),
        ("dens", "inferno", "Density", "g/cm³", 1.0, False),
        ("temp", "hot", "Temperature", "K", 1.0, True),
    ]
    for field, cmap, label, unit, scale, use_log in evol_configs:
        # Check if field exists in first file
        with h5py.File(selected[0], "r") as f:
            if field not in f:
                continue

        ncols = 4
        nrows = (n + ncols - 1) // ncols
        fig, axes = plt.subplots(nrows, ncols, figsize=(5 * ncols, 4.5 * nrows))
        if nrows == 1:
            axes = axes.reshape(1, -1)
        axes = axes.flatten()

        # Get global range (with unit scaling)
        global_min, global_max = np.inf, -np.inf
        for fp in selected:
            info = read_flash_2d(fp, field)
            d = info["data"].flatten() * scale
            if use_log:
                d = d[d > 0]
                if len(d) > 0:
                    global_min = min(global_min, np.log10(d.min()))
                    global_max = max(global_max, np.log10(d.max()))
            else:
                if len(d) > 0:
                    global_min = min(global_min, d.min())
                    global_max = max(global_max, d.max())

        for idx, fp in enumerate(selected):
            ax = axes[idx]
            info = read_flash_2d(fp, field)
            if scale != 1.0:
                info["data"] = info["data"] * scale
            info["bbox"] = info["bbox"] * 1e4  # cm to um
            sm, _, _ = render_amr_field(ax, info, cmap=cmap,
                                         log_scale=use_log, show_grid=False,
                                         vmin=global_min, vmax=global_max)
            t_ns = to_ns(info["time"])
            ax.set_title(f"t = {t_ns:.3f} ns", fontsize=11, fontweight="bold")
            ax.set_xlim(0, XMAX * 1e4)
            ax.set_ylim(0, YMAX * 1e4)
            ax.set_aspect("equal")
            ax.set_xlabel("x [um]")
            ax.set_ylabel("y [um]")

        for idx in range(len(selected), len(axes)):
            axes[idx].set_visible(False)

        fig.suptitle(f"Laser Ring Shock -- {label} Evolution",
                     fontsize=15, fontweight="bold", y=1.01)

        cbar_ax = fig.add_axes([0.92, 0.15, 0.02, 0.7])
        norm = plt.Normalize(vmin=global_min, vmax=global_max)
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        cbar_label = f"log10 {label} [{unit}]" if use_log else f"{label} [{unit}]"
        fig.colorbar(sm, cax=cbar_ax, label=cbar_label)

        fig.tight_layout(rect=[0, 0, 0.91, 0.97])

        fname = f"lrs_{field}_evolution.png"
        outfile = os.path.join(output_dir, fname)
        fig.savefig(outfile, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  Saved: {outfile}")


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

    bbox = bbox * 1e4  # cm to um
    for i in range(len(levels)):
        xlo, xhi = bbox[i, 0, 0], bbox[i, 0, 1]
        ylo, yhi = bbox[i, 1, 0], bbox[i, 1, 1]
        color = cmap((levels[i] - min_level) / max(1, max_level - min_level))
        rect = Rectangle((xlo, ylo), xhi - xlo, yhi - ylo,
                          facecolor=color, edgecolor="black",
                          linewidth=0.3, alpha=0.85)
        ax.add_patch(rect)

    ax.set_xlim(0, XMAX * 1e4)
    ax.set_ylim(0, YMAX * 1e4)
    ax.set_aspect("equal")
    ax.set_xlabel("x [um]", fontsize=12)
    ax.set_ylabel("y [um]", fontsize=12)
    t_ns = to_ns(sim_time)
    ax.set_title(f"AMR Refinement Levels -- t = {t_ns:.3f} ns\n"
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
        print("Generating time evolution plots...")
        plot_evolution()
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
        plot_radial_profile(fp)
        plot_amr_levels(fp)

    if mode == "all":
        print("\nGenerating time evolution plots...")
        plot_evolution()

    print(f"\nAll plots saved to plots/ directory.")


if __name__ == "__main__":
    main()
