#!/bin/bash
#SBATCH --job-name=rpa-pilot
#SBATCH --partition=xeon24el9
#SBATCH --ntasks=24
#SBATCH --nodes=1
#SBATCH --time=08:00:00
#SBATCH --output=/home/energy/bepab/logs/rpa-pilot-%j.out
# One pilot cell, all stages:  sbatch pipeline/rpa_pilot/pilot.sh <cell> [cell ...]
# cells: diamond64 vacancy63 split65 graphite graphite_d10
# STAGES="relax gs diag rpa" (default) selects stages, e.g. STAGES=rpa to rerun
# only the RPA on an existing .gpw; ECUT overrides the response cutoff list.
source /etc/profile            # before set -u: debuginfod.sh references an unset variable
set -euo pipefail
module load GPAW/26.7.0-foss-2025b-ASE-3.29.0
export PYTHONNOUSERSITE=1
cd /home/energy/bepab/OFDFT
S=pipeline/rpa_pilot/cell_rpa.py
STAGES=${STAGES:-"relax gs diag rpa"}
ECUT=${ECUT:+--ecut $ECUT}
for cell in "$@"; do
    echo "=== $cell  $(date)"
    for stage in $STAGES; do
        case $stage in
            relax)
                case $cell in vacancy63|split65) ;; *) continue ;; esac
                echo "--- relax"
                OMP_NUM_THREADS=1 mpiexec -n "$SLURM_NTASKS" gpaw python $S -- --cell "$cell" --stage relax ;;
            gs)
                echo "--- gs"
                OMP_NUM_THREADS=1 mpiexec -n "$SLURM_NTASKS" gpaw python $S -- --cell "$cell" --stage gs ;;
            diag)
                echo "--- diag (serial, threaded BLAS)"
                OMP_NUM_THREADS=$SLURM_NTASKS mpiexec -n 1 gpaw python $S -- --cell "$cell" --stage diag $ECUT ;;
            rpa)
                echo "--- rpa"
                OMP_NUM_THREADS=1 mpiexec -n "$SLURM_NTASKS" gpaw python $S -- --cell "$cell" --stage rpa $ECUT ;;
        esac
    done
    echo "=== $cell done  $(date)"
done
