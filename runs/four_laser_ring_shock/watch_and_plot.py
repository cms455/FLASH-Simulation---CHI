#!/usr/bin/env python3
"""
Watch for new FLASH checkpoint files and generate visualizations as they arrive.
Polls every 10 seconds for new files.
"""
import os
import sys
import time
import glob
import subprocess

WATCH_DIR = os.path.dirname(os.path.abspath(__file__))
VISUALIZE_SCRIPT = os.path.join(WATCH_DIR, "visualize.py")


def get_checkpoint_files():
    files = set(glob.glob(os.path.join(WATCH_DIR, "lrs_hdf5_chk_*")))
    files |= set(glob.glob(os.path.join(WATCH_DIR, "checkpoints", "lrs_hdf5_chk_*")))
    return files


def get_plot_files():
    files = set(glob.glob(os.path.join(WATCH_DIR, "lrs_hdf5_plt_cnt_*")))
    files |= set(glob.glob(os.path.join(WATCH_DIR, "plotfiles", "lrs_hdf5_plt_cnt_*")))
    return files


def main():
    print("Watching for new FLASH output files...")
    print(f"  Directory: {WATCH_DIR}")
    print(f"  Poll interval: 10 seconds")
    print(f"  Press Ctrl+C to stop\n")

    known_chk = get_checkpoint_files()
    known_plt = get_plot_files()
    print(f"Starting with {len(known_chk)} checkpoints, {len(known_plt)} plot files\n")

    new_chk_since_evolution = False

    while True:
        time.sleep(10)

        current_chk = get_checkpoint_files()
        current_plt = get_plot_files()

        new_chk = current_chk - known_chk
        new_plt = current_plt - known_plt

        for f in sorted(new_plt):
            basename = os.path.basename(f)
            print(f"[{time.strftime('%H:%M:%S')}] New plot file: {basename}")

        for f in sorted(new_chk):
            basename = os.path.basename(f)
            print(f"[{time.strftime('%H:%M:%S')}] New checkpoint: {basename} - generating visualizations...")
            try:
                result = subprocess.run(
                    [sys.executable, VISUALIZE_SCRIPT, f],
                    cwd=WATCH_DIR,
                    capture_output=True, text=True, timeout=120
                )
                print(result.stdout)
                if result.stderr:
                    for line in result.stderr.split('\n'):
                        if line and 'UserWarning' not in line and 'tight_layout' not in line:
                            print(f"  WARN: {line}")
                new_chk_since_evolution = True
            except Exception as e:
                print(f"  ERROR: {e}")

        # Regenerate evolution plots every 3 new checkpoints
        if new_chk_since_evolution and len(current_chk) % 3 == 0:
            print(f"[{time.strftime('%H:%M:%S')}] Regenerating evolution plots...")
            try:
                result = subprocess.run(
                    [sys.executable, VISUALIZE_SCRIPT, "--evolution"],
                    cwd=WATCH_DIR,
                    capture_output=True, text=True, timeout=180
                )
                print(result.stdout)
                new_chk_since_evolution = False
            except Exception as e:
                print(f"  ERROR: {e}")

        known_chk = current_chk
        known_plt = current_plt

        # Check if simulation is done
        log_path = os.path.join(WATCH_DIR, "lrs.log")
        if os.path.exists(log_path):
            with open(log_path, 'r') as lf:
                lines = lf.readlines()
                tail = lines[-5:] if len(lines) >= 5 else lines
                for line in tail:
                    if "FLASH run complete" in line or "reached max SimTime" in line:
                        print(f"\n[{time.strftime('%H:%M:%S')}] Simulation complete! Generating final plots...")
                        subprocess.run(
                            [sys.executable, VISUALIZE_SCRIPT, "--all"],
                            cwd=WATCH_DIR, timeout=300
                        )
                        subprocess.run(
                            [sys.executable, VISUALIZE_SCRIPT, "--evolution"],
                            cwd=WATCH_DIR, timeout=300
                        )
                        print("Done! All visualizations generated.")
                        return


if __name__ == "__main__":
    main()
