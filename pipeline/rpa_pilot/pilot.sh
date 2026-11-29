#!/bin/bash
#SBATCH --job-name=rpa-pilot
#SBATCH --partition=xeon24el9
#SBATCH --ntasks=24
#SBATCH --nodes=1
#SBATCH --time=08:00:00
#SBATCH --mem=245G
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
NRANKS=${NRANKS:-$SLURM_NTASKS}   # RPA ranks; memory per node scales with ranks per node (each rank
MPIEXEC_FLAGS=${MPIEXEC_FLAGS:-}  # holds all bands of its k-points), e.g. MPIEXEC_FLAGS="--map-by ppr:16:node"
RPA_THREADS=${RPA_THREADS:-1}     # BLAS threads per RPA rank, so few ranks per node still use all cores
NBLOCKS=${NBLOCKS:+--nblocks $NBLOCKS}   # chi0 split over G blocks (copies the wave functions per block: 4 ran out of memory)
if [ "${SLURM_NNODES:-1}" = 1 ]; then    # one node: shared memory instead of PSM2, whose 4 GB message limit
    export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,sm   # the 4.4 GB q=0 Allreduce of a 27-atom cell at 200 eV exceeds
fi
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
                echo "--- diag (band-parallel)"
                OMP_NUM_THREADS=1 mpiexec -n "${DIAG_RANKS:-$SLURM_NTASKS}" gpaw python $S -- --cell "$cell" --stage diag $ECUT ;;
            exx)
                echo "--- exx (cached in <cell>_gs.json for combine_rpa_q.py)"
                OMP_NUM_THREADS=1 mpiexec -n "$NRANKS" $MPIEXEC_FLAGS gpaw python $S -- --cell "$cell" --stage exx ;;
            rpa)
                echo "--- rpa"
                OMP_NUM_THREADS=$RPA_THREADS OPENBLAS_NUM_THREADS=$RPA_THREADS \
                    mpiexec -n "$NRANKS" $MPIEXEC_FLAGS -x OMP_NUM_THREADS -x OPENBLAS_NUM_THREADS \
                    gpaw python $S -- --cell "$cell" --stage rpa $ECUT $NBLOCKS ;;
        esac
    done
    echo "=== $cell done  $(date)"
done
