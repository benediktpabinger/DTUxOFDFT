#!/bin/bash
#SBATCH --job-name=vasp-rpa
#SBATCH --partition=xeon24el9
#SBATCH --ntasks=24
#SBATCH --nodes=1
#SBATCH --time=12:00:00
#SBATCH --mem=245G
#SBATCH --output=/home/energy/bepab/logs/vasp-rpa-%j.out
# Usage: ENCUTGW=200 sbatch vasp_rpa_job.sh <cell> [cell ...]
source /etc/profile            # before set -u: debuginfod.sh references an unset variable
set -euo pipefail
module use /home/modules/energy/modules/all
module load ASE/3.29.0-gfbf-2025b
module load VASP/6.6.1-intel-2025b
export PYTHONNOUSERSITE=1
export VASP_COMMAND="srun --ntasks=$SLURM_NTASKS vasp_std"
cd /home/energy/bepab/OFDFT
for cell in "$@"; do
    echo "=== $cell  $(date)"
    python3 pipeline/lot_compare/run_vasp_rpa.py --cell "$cell" --encutgw "${ENCUTGW:-200}" ${ALGO:+--algo $ALGO}
    echo "=== $cell done  $(date)"
done
