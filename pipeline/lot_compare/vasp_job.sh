#!/bin/bash
#SBATCH --job-name=lot-vasp
#SBATCH --partition=xeon24el9
#SBATCH --ntasks=24
#SBATCH --nodes=1
#SBATCH --time=06:00:00
#SBATCH --output=/home/energy/bepab/logs/lot-vasp-%j.out
# Usage: sbatch vasp_job.sh "<cell>:<xc>[:flags]" ...  e.g. "vacancy63:r2scan_rvv10" "vacancy215:pbe:--relax"
# flags are passed to run_vasp.py verbatim (--relax, --kmult 2, --spin; separate several with spaces)
source /etc/profile            # before set -u: debuginfod.sh references an unset variable
set -euo pipefail
module use /home/modules/energy/modules/all
module load ASE/3.29.0-gfbf-2025b
export VASP_MODULE=${VASP_MODULE:-VASP/6.6.1-intel-2025b}   # libMBD build (epyc96el9 only so far):
module load $VASP_MODULE                                     # VASP_MODULE=VASP/6.6.1-foss-2025b-libmbd sbatch -p epyc96el9 --ntasks 96 ...
export PYTHONNOUSERSITE=1
# Intel MPI starts under srun; the foss (Open MPI) build does not (srun finds no PMIx and starts
# every rank as its own serial VASP, all writing the same files), so it goes through mpiexec
case $VASP_MODULE in
    *foss*) export VASP_COMMAND="mpiexec -n $SLURM_NTASKS vasp_std" ;;
    *)      export VASP_COMMAND="srun --ntasks=$SLURM_NTASKS vasp_std" ;;
esac
cd /home/energy/bepab/OFDFT
# sbatch allows at most 10 script arguments: "@file" reads the tasks from a file, one per line
if [ "${1:0:1}" = "@" ]; then mapfile -t TASKS < "${1:1}"; else TASKS=("$@"); fi
for task in "${TASKS[@]}"; do
    IFS=: read -r cell xc flags <<< "$task"
    [ "${flags:-}" = relax ] && flags=--relax         # old form "cell:xc:relax" still works
    echo "=== $cell $xc ${flags:-sp}  $(date)"
    if [ -z "${flags:-}" ] && [ -f "results/lot_compare/${cell}_${xc}.json" ]; then
        echo "=== $cell $xc already done, skipping"; continue
    fi
    python3 pipeline/lot_compare/run_vasp.py --cell "$cell" --xc "$xc" $flags
    echo "=== $cell $xc done  $(date)"
done
