#!/bin/bash
# Organize FLASH Converging Shock output files into structured directories
# Run this after the simulation completes

RUNDIR="$(cd "$(dirname "$0")" && pwd)"
cd "$RUNDIR"

echo "Organizing FLASH output files..."

# Create output subdirectories
mkdir -p checkpoints plotfiles logs

# Move checkpoint files
mv cshock_hdf5_chk_* checkpoints/ 2>/dev/null && \
    echo "  Moved $(ls checkpoints/cshock_hdf5_chk_* 2>/dev/null | wc -l) checkpoint files" || \
    echo "  No checkpoint files to move"

# Move plot files
mv cshock_hdf5_plt_* plotfiles/ 2>/dev/null && \
    echo "  Moved $(ls plotfiles/cshock_hdf5_plt_* 2>/dev/null | wc -l) plotfiles" || \
    echo "  No plot files to move"
mv cshock_forced_hdf5_plt_* plotfiles/ 2>/dev/null

# Move log and summary files
mv cshock.log logs/ 2>/dev/null && echo "  Moved cshock.log"
mv cshock.dat logs/ 2>/dev/null && echo "  Moved cshock.dat"
mv LargestSummary.out logs/ 2>/dev/null && echo "  Moved LargestSummary.out"
mv amr_runtime_parameters.dump logs/ 2>/dev/null && echo "  Moved amr_runtime_parameters.dump"
mv amr.log logs/ 2>/dev/null && echo "  Moved amr.log"

echo ""
echo "Output structure:"
echo "  checkpoints/  - Full state snapshots for restart"
echo "  plotfiles/     - Lightweight plot data (dens, pres, temp)"
echo "  logs/          - Simulation logs and diagnostics"
echo ""
echo "Done! Summary:"
echo "  Checkpoints: $(ls checkpoints/cshock_hdf5_chk_* 2>/dev/null | wc -l)"
echo "  Plotfiles:   $(ls plotfiles/cshock_hdf5_plt_* 2>/dev/null | wc -l)"
echo "  Log files:   $(ls logs/ 2>/dev/null | wc -l)"
