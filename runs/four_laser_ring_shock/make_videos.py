#!/usr/bin/env python3
"""Generate MP4 videos of pressure, density, and temperature evolution from FLASH checkpoints."""

import os
import glob
import numpy as np
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import imageio.v3 as iio
from io import BytesIO

XMAX = 3.5e-2    # cm (350 um)
YMAX = 3.5e-2    # cm (350 um)
XCENTER = 1.75e-2  # cm (175 um)
YCENTER = 1.75e-2  # cm (175 um)


def find_checkpoint_files():
    files = sorted(glob.glob("lrs_hdf5_chk_*"))
    if not files:
        files = sorted(glob.glob("checkpoints/lrs_hdf5_chk_*"))
    return files


def read_flash_2d(filepath, field="dens"):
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


def render_amr_field(ax, block_info, cmap="inferno", vmin=None, vmax=None, log_scale=False):
    data = block_info["data"]
    bbox = block_info["bbox"]
    for i in range(len(data)):
        xlo, xhi = bbox[i, 0, 0], bbox[i, 0, 1]
        ylo, yhi = bbox[i, 1, 0], bbox[i, 1, 1]
        block = data[i]
        if log_scale:
            block = np.log10(np.clip(block, 10**vmin, None))
        ax.imshow(block, extent=[xlo, xhi, ylo, yhi],
                  origin="lower", cmap=cmap, vmin=vmin, vmax=vmax,
                  interpolation="nearest", aspect="equal")
    norm = plt.Normalize(vmin=vmin, vmax=vmax)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    return sm


def compute_global_range(files, field, scale=1.0, log_scale=False):
    global_min, global_max = np.inf, -np.inf
    for fp in files:
        info = read_flash_2d(fp, field)
        d = info["data"].flatten() * scale
        if log_scale:
            d = d[d > 0]
            if len(d) > 0:
                global_min = min(global_min, np.log10(d.min()))
                global_max = max(global_max, np.log10(d.max()))
        else:
            if len(d) > 0:
                global_min = min(global_min, d.min())
                global_max = max(global_max, d.max())
    return global_min, global_max


def render_frame(filepath, field, cmap, label, unit, vmin, vmax,
                 scale=1.0, log_scale=False, dpi=120):
    info = read_flash_2d(filepath, field)
    if scale != 1.0:
        info["data"] = info["data"] * scale
    t_ns = info["time"] * 1e9

    fig, ax = plt.subplots(1, 1, figsize=(7, 6))
    info["bbox"] = info["bbox"] * 1e4  # cm to um
    sm = render_amr_field(ax, info, cmap=cmap, vmin=vmin, vmax=vmax, log_scale=log_scale)
    cb = fig.colorbar(sm, ax=ax, shrink=0.85, pad=0.02)
    prefix = "log10 " if log_scale else ""
    cb.set_label(f"{prefix}{label} [{unit}]", fontsize=11)

    ax.set_xlim(0, XMAX * 1e4)
    ax.set_ylim(0, YMAX * 1e4)
    ax.set_aspect("equal")
    ax.set_xlabel("x [um]", fontsize=11)
    ax.set_ylabel("y [um]", fontsize=11)
    ax.set_title(f"{label}  —  t = {t_ns:.1f} ns", fontsize=13, fontweight="bold")
    fig.tight_layout()

    buf = BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    buf.seek(0)
    frame = iio.imread(buf)
    return frame


def make_video(files, field, cmap, label, unit, output_path,
               scale=1.0, log_scale=False, fps=5):
    print(f"Computing global range for {field}...")
    vmin, vmax = compute_global_range(files, field, scale=scale, log_scale=log_scale)
    if log_scale:
        print(f"  Range: 10^{vmin:.2f} to 10^{vmax:.2f}")
    else:
        print(f"  Range: {vmin:.4g} to {vmax:.4g}")

    print(f"Rendering {len(files)} frames for {label}...")
    frames = []
    for i, fp in enumerate(files):
        frame = render_frame(fp, field, cmap, label, unit, vmin, vmax,
                             scale=scale, log_scale=log_scale)
        frames.append(frame)
        if (i + 1) % 10 == 0 or i == len(files) - 1:
            print(f"  Frame {i+1}/{len(files)}")

    frames = [f[:, :, :3] if f.shape[2] == 4 else f for f in frames]
    max_h = max(f.shape[0] for f in frames)
    max_w = max(f.shape[1] for f in frames)
    max_h = max_h + (max_h % 2)
    max_w = max_w + (max_w % 2)
    padded = []
    for f in frames:
        p = np.full((max_h, max_w, 3), 255, dtype=np.uint8)
        p[:f.shape[0], :f.shape[1], :] = f
        padded.append(p)

    print(f"Writing video to {output_path}...")
    iio.imwrite(output_path, padded, fps=fps, codec="libx264", plugin="pyav")
    print(f"  Done: {output_path}")


def extract_radial_profile(filepath, field, scale=1.0):
    info = read_flash_2d(filepath, field)
    data = info["data"]
    bbox = info["bbox"]
    nyb, nxb = data.shape[1], data.shape[2]

    radii = []
    values = []
    for i in range(len(data)):
        xlo, xhi = bbox[i, 0, 0], bbox[i, 0, 1]
        ylo, yhi = bbox[i, 1, 0], bbox[i, 1, 1]
        dx = (xhi - xlo) / nxb
        dy = (yhi - ylo) / nyb
        for jj in range(nyb):
            for ii in range(nxb):
                cx = xlo + (ii + 0.5) * dx
                cy = ylo + (jj + 0.5) * dy
                r = np.sqrt((cx - XCENTER)**2 + (cy - YCENTER)**2)
                radii.append(r)
                values.append(data[i, jj, ii])

    radii_um = np.array(radii) * 1e4  # cm to um
    values = np.array(values) * scale

    rbins = np.linspace(0, 100, 200)  # 0 to 100 um
    rmid = 0.5 * (rbins[:-1] + rbins[1:])
    bin_idx = np.digitize(radii_um, rbins)
    bin_avg = np.array([values[bin_idx == j].mean()
                        if np.any(bin_idx == j) else np.nan
                        for j in range(1, len(rbins))])

    return rmid, bin_avg, info["time"]


def compute_radial_range(files, field, scale=1.0, log_scale=False):
    global_min, global_max = np.inf, -np.inf
    for fp in files:
        _, vals, _ = extract_radial_profile(fp, field, scale=scale)
        valid = vals[np.isfinite(vals)]
        if log_scale:
            valid = valid[valid > 0]
        if len(valid) > 0:
            global_min = min(global_min, valid.min())
            global_max = max(global_max, valid.max())
    return global_min, global_max


def render_radial_frame(filepath, field, color, label, unit, ymin, ymax,
                        scale=1.0, log_scale=False, dpi=120):
    rmid, bin_avg, sim_time = extract_radial_profile(filepath, field, scale=scale)
    t_ns = sim_time * 1e9

    fig, ax = plt.subplots(1, 1, figsize=(8, 5))
    ax.plot(rmid, bin_avg, color=color, linewidth=1.5)
    ax.set_xlabel("Radius from center [um]", fontsize=12)
    ax.set_ylabel(f"{label} [{unit}]", fontsize=12)
    ax.set_title(f"{label} vs Radius  —  t = {t_ns:.1f} ns", fontsize=13, fontweight="bold")
    if log_scale:
        ax.set_yscale("log")
    ax.set_xlim(0, 100)
    ax.set_ylim(ymin, ymax)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()

    buf = BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    buf.seek(0)
    frame = iio.imread(buf)
    return frame


def make_radial_video(files, field, color, label, unit, output_path,
                      scale=1.0, log_scale=False, fps=5):
    print(f"Computing radial range for {field}...")
    ymin, ymax = compute_radial_range(files, field, scale=scale, log_scale=log_scale)
    if log_scale:
        ymin *= 0.5
        ymax *= 2.0
    else:
        margin = (ymax - ymin) * 0.05
        ymin = max(0, ymin - margin)
        ymax = ymax + margin
    print(f"  Range: {ymin:.4g} to {ymax:.4g}")

    print(f"Rendering {len(files)} radial frames for {label}...")
    frames = []
    for i, fp in enumerate(files):
        frame = render_radial_frame(fp, field, color, label, unit, ymin, ymax,
                                    scale=scale, log_scale=log_scale)
        frames.append(frame)
        if (i + 1) % 10 == 0 or i == len(files) - 1:
            print(f"  Frame {i+1}/{len(files)}")

    frames = [f[:, :, :3] if f.shape[2] == 4 else f for f in frames]
    max_h = max(f.shape[0] for f in frames)
    max_w = max(f.shape[1] for f in frames)
    max_h = max_h + (max_h % 2)
    max_w = max_w + (max_w % 2)
    padded = []
    for f in frames:
        p = np.full((max_h, max_w, 3), 255, dtype=np.uint8)
        p[:f.shape[0], :f.shape[1], :] = f
        padded.append(p)

    print(f"Writing video to {output_path}...")
    iio.imwrite(output_path, padded, fps=fps, codec="libx264", plugin="pyav")
    print(f"  Done: {output_path}")


def main():
    import sys
    files = find_checkpoint_files()
    if not files:
        print("No checkpoint files found!")
        return

    # Optional: limit to first N checkpoints via command line arg
    if len(sys.argv) > 1:
        max_chk = int(sys.argv[1])
        files = files[:max_chk + 1]

    print(f"Using {len(files)} checkpoint files.")
    output_dir = "plots"
    os.makedirs(output_dir, exist_ok=True)

    # 2D field videos (linear for pres/dens, linear for temp too per user request)
    configs_2d = [
        ("pres", "magma",   "Pressure",    "GPa", 1.0e-10, False),
        ("dens", "inferno", "Density",     "g/cm³", 1.0,   False),
        ("temp", "hot",     "Temperature", "K",   1.0,     False),
    ]

    for field, cmap, label, unit, scale, log in configs_2d:
        outfile = os.path.join(output_dir, f"lrs_{field}_evolution.mp4")
        make_video(files, field, cmap, label, unit, outfile,
                   scale=scale, log_scale=log, fps=5)

    # Radial profile videos
    configs_radial = [
        ("pres", "#e63946", "Pressure",    "GPa", 1.0e-10, False),
        ("dens", "#457b9d", "Density",     "g/cm³", 1.0,   False),
        ("temp", "#e9c46a", "Temperature", "K",   1.0,     False),
    ]

    for field, color, label, unit, scale, log in configs_radial:
        outfile = os.path.join(output_dir, f"lrs_{field}_radial.mp4")
        make_radial_video(files, field, color, label, unit, outfile,
                          scale=scale, log_scale=log, fps=5)

    print("\nAll videos saved to plots/")


if __name__ == "__main__":
    main()
