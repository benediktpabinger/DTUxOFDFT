#!/bin/bash
#SBATCH --job-name=lot-vasp
#SBATCH --partition=xeon24el9
#SBATCH --ntasks=24
#SBATCH --nodes=1
#SBATCH --time=06:00:00
#SBATCH --output=/home/energy/bepab/logs/lot-vasp-%j.out
# Usage: sbatch vasp_job.sh "<cell>:<xc>[:relax]" ...   e.g. "vacancy63:r2scan_rvv10" "vacancy215:pbe:relax"
source /etc/profile            # before set -u: debuginfod.sh references an unset variable
set -euo pipefail
module use /home/modules/energy/modules/all
module load ASE/3.29.0-gfbf-2025b
module load VASP/6.6.1-intel-2025b
export PYTHONNOUSERSITE=1
export VASP_COMMAND="srun --ntasks=$SLURM_NTASKS vasp_std"
cd /home/energy/bepab/OFDFT
for task in "$@"; do
    IFS=: read -r cell xc mode <<< "$task"
    echo "=== $cell $xc ${mode:-sp}  $(date)"
    python3 pipeline/lot_compare/run_vasp.py --cell "$cell" --xc "$xc" ${mode:+--relax}
    rm -f data/vasp/$cell/$xc/{WAVECAR,CHG,CHGCAR,vasprun.xml}   # keep the file count down
    echo "=== $cell $xc done  $(date)"
done
