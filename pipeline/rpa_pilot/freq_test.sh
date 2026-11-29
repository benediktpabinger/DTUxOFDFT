#!/bin/bash
#SBATCH --job-name=rpa-freq
#SBATCH --partition=xeon24el9
#SBATCH --ntasks=24
#SBATCH --nodes=1
#SBATCH --time=04:00:00
#SBATCH --mem=245G
#SBATCH --output=/home/energy/bepab/logs/rpa-freq-%j.out
# Frequency-integration check: the diamond and graphite references again with NFREQ points
# (default 24) instead of GPAW's 16, same k-mesh and cutoffs; outputs in results/rpa_pilot/freq<NFREQ>/.
#   sbatch pipeline/rpa_pilot/freq_test.sh diamond2_k10 graphite_d3.355
source /etc/profile
set -euo pipefail
module load GPAW/26.7.0-foss-2025b-ASE-3.29.0
export PYTHONNOUSERSITE=1 OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,sm
cd /home/energy/bepab/OFDFT
NFREQ=${NFREQ:-24}
OUT=results/rpa_pilot/freq$NFREQ
ECUT="200 250 300 350 400 450"
S=pipeline/rpa_pilot/cell_rpa.py
for cell in "$@"; do
    echo "=== $cell  $(date)"
    OMP_NUM_THREADS=1 mpiexec -n 24 gpaw python $S -- --cell $cell --stage gs --out $OUT
    OMP_NUM_THREADS=1 mpiexec -n 4 gpaw python $S -- --cell $cell --stage diag --ecut $ECUT --out $OUT
    OMP_NUM_THREADS=1 mpiexec -n 24 gpaw python $S -- --cell $cell --stage rpa --ecut $ECUT --nfreq $NFREQ --out $OUT
done
echo "=== done $(date)"
