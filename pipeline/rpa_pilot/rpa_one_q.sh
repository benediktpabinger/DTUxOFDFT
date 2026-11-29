#!/bin/bash
#SBATCH --job-name=rpa-one-q
#SBATCH --partition=xeon24el9_512
#SBATCH --ntasks=24
#SBATCH --nodes=1
#SBATCH --time=08:00:00
#SBATCH --output=/home/energy/bepab/logs/rpa-one-q-%j.out
# Selected q-points of an RPA run that hit its time limit (rpa_one_q.py), on the existing .gpw:
#   sbatch rpa_one_q.sh <cell> "<ecut list>" <q index> [q index ...]
# NRANKS/RPA_THREADS as in pilot.sh (12 ranks x 2 threads for the 27-atom k3 cells).
source /etc/profile
set -euo pipefail
module load GPAW/26.7.0-foss-2025b-ASE-3.29.0
export PYTHONNOUSERSITE=1 OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,sm
cd /home/energy/bepab/OFDFT
cell=$1; ecut=$2; shift 2
# q indices may be given as ranges "a-b" (sbatch allows at most 10 script arguments)
Q=(); for a in "$@"; do if [[ $a =~ ^([0-9]+)-([0-9]+)$ ]]; then Q+=($(seq "${BASH_REMATCH[1]}" "${BASH_REMATCH[2]}")); else Q+=("$a"); fi; done
set -- "${Q[@]}"
NRANKS=${NRANKS:-$SLURM_NTASKS}; RPA_THREADS=${RPA_THREADS:-1}
OMP_NUM_THREADS=$RPA_THREADS OPENBLAS_NUM_THREADS=$RPA_THREADS \
    mpiexec -n "$NRANKS" -x OMP_NUM_THREADS -x OPENBLAS_NUM_THREADS \
    gpaw python pipeline/rpa_pilot/rpa_one_q.py -- --cell "$cell" --ecut $ecut --q "$@"
