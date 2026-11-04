#!/bin/bash
#SBATCH --job-name=rpa-pilot
#SBATCH --partition=xeon24el9
#SBATCH --ntasks=24
#SBATCH --nodes=1
#SBATCH --time=08:00:00
#SBATCH --output=/home/energy/bepab/logs/rpa-pilot-%j.out
# One pilot cell, all stages:  sbatch pipeline/rpa_pilot/pilot.sh <cell> [cell ...]
# cells: diamond64 vacancy63 split65 graphite graphite_d10
source /etc/profile            # before set -u: debuginfod.sh references an unset variable
set -euo pipefail
module load GPAW/26.7.0-foss-2025b-ASE-3.29.0
export PYTHONNOUSERSITE=1
cd /home/energy/bepab/OFDFT
S=pipeline/rpa_pilot/cell_rpa.py
for cell in "$@"; do
    echo "=== $cell  $(date)"
    case $cell in
        vacancy63|split65)
            echo "--- relax"
            OMP_NUM_THREADS=1 mpiexec -n "$SLURM_NTASKS" gpaw python $S -- --cell "$cell" --stage relax ;;
    esac
    echo "--- gs (serial, threaded BLAS)"
    OMP_NUM_THREADS=$SLURM_NTASKS mpiexec -n 1 gpaw python $S -- --cell "$cell" --stage gs
    echo "--- rpa"
    OMP_NUM_THREADS=1 mpiexec -n "$SLURM_NTASKS" gpaw python $S -- --cell "$cell" --stage rpa
    echo "=== $cell done  $(date)"
done
