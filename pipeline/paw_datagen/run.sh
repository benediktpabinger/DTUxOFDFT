#!/bin/bash
#SBATCH --job-name=paw_datagen
#SBATCH --partition=epyc96el9
#SBATCH --nodes=1
#SBATCH --ntasks=96
#SBATCH --time=24:00:00
#SBATCH --output=/home/energy/bepab/logs/paw_datagen_%j.out
# OF labels (r2SCAN+rVV10) with Marc's mldft PAW datagen and the patched VASP 6.5.1 (build.sh).
#   sbatch run.sh <selection file> [n_pert, default 10] [workers, default 6] [ranks per worker, default 4] [pass: 1, 2 or both]
# Pass 1: ground states + their labels. Pass 2: n_pert self-consistent perturbations + full labels (only cells with a
# saved ground state are queued, so start it after pass 1 has finished).
# Several nodes: submit as an array (--array=0-7); the tasks share the file queue in the out_dir, task 0 coordinates.
# Resubmitting resumes: finished steps are skipped.
source /etc/profile
module purge
module use /home/modules/energy/modules/all
module load foss/2025b
SEL=$(realpath $1); NPERT=${2:-10}; W=${3:-6}; NP=${4:-4}; PASS=${5:-both}
ROOT=$HOME/opt/paw_datagen
V=$ROOT/vasp.6.5.1
DATA=$HOME/OFDFT/data/paw_datagen/gap20_fit500
export TMPDIR=$(mktemp -d -p $([ -d /scratch/$USER ] && echo /scratch/$USER || echo /tmp) paw_XXXXXX)
trap 'rm -rf $TMPDIR' EXIT
export OMP_NUM_THREADS=1
COMMON=(
  preset=gap20_vasp_r2scan_rvv10
  dataset.dataset_root=$DATA
  machine.mpi_omp.binary=$V/bin/vasp_std_omp
  machine.potcar_dir=/home/energy/modules/software/VASP/vasp-potpaw-64/potpaw_PBE
  label.core=$V/oflabels/core_vasp_v2.json
  label.basis=$V/oflabels/bases/vf2.npz
  selection=$SEL
  num_processes=$W pyscf_threads=$NP mem_mb=$((4000 * NP))
  "machine.mpi_omp.launcher=[mpirun,-np,\"$NP\",--bind-to,none]"   # quoted: an integer breaks Popen
  filequeue.retry_failed=true
  machine.mpi_omp.incar.NCORE=2 machine.mpi_omp.incar.KPAR=2
)
cd $ROOT/mldft
if [ $PASS != 2 ]; then
    echo "=== pass 1  $(date)"
    .venv/bin/python -m mldft.datagen.paw.datagen "${COMMON[@]}" n_pert=0
    echo "=== pass 1 exit $?  $(date)"
fi
if [ $PASS != 1 ] && [ $NPERT -gt 0 ]; then
    echo "=== pass 2  $(date)"
    .venv/bin/python -m mldft.datagen.paw.datagen "${COMMON[@]}" scf=false n_pert=$NPERT
    echo "=== pass 2 exit $?  $(date)"
fi
