#!/bin/bash
#SBATCH --job-name=rpa-diamond-conv
#SBATCH --partition=xeon24el9
#SBATCH --ntasks=24
#SBATCH --nodes=1
#SBATCH --time=12:00:00
#SBATCH --output=/home/energy/bepab/logs/rpa-diamond-conv-%j.out
# RPA k-point convergence on 2-atom diamond: k = 4, 6, 8, 10, each with the
# full ecut extrapolation. Results go to results/rpa_pilot/diamond_k<k>.json.
source /etc/profile            # before set -u: debuginfod.sh references an unset variable
set -euo pipefail
module load GPAW/26.7.0-foss-2025b-ASE-3.29.0
cd /home/energy/bepab/OFDFT
for k in 4 6 8 10; do
    echo "=== k=$k  $(date)"
    mpiexec -n "$SLURM_NTASKS" gpaw python pipeline/rpa_pilot/diamond_conv.py -- --k "$k"
done
echo "=== done $(date)"
