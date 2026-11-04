#!/bin/bash
#SBATCH --job-name=rpa-diamond-test
#SBATCH --partition=xeon24el9_test
#SBATCH --ntasks=24
#SBATCH --nodes=1
#SBATCH --time=00:10:00
#SBATCH --output=/home/energy/bepab/logs/rpa-diamond-test-%j.out
# Smoke test on the test partition: checks that the GPAW module exists on the
# compute-node module tree and that EXX + RPA run end to end (k=4, two cutoffs).
source /etc/profile            # before set -u: debuginfod.sh references an unset variable
set -euo pipefail
module load GPAW/26.7.0-foss-2025b-ASE-3.29.0
module list 2>&1 | grep -i gpaw
export PYTHONNOUSERSITE=1      # keep ~/.local/.../ase from shadowing the module's ASE
cd /home/energy/bepab/OFDFT
S=pipeline/rpa_pilot/diamond_conv.py
mpiexec -n 1 gpaw python $S -- --stage gs --k 4 --tag _test
mpiexec -n "$SLURM_NTASKS" gpaw python $S -- --stage rpa --k 4 --ecut 100 150 200 --tag _test
echo "=== test done $(date)"
