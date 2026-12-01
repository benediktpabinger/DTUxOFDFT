#!/bin/bash
#SBATCH --job-name=paw_datagen
#SBATCH --partition=epyc96el9
#SBATCH --nodes=1
#SBATCH --ntasks=96
#SBATCH --time=24:00:00
#SBATCH --output=/home/energy/bepab/logs/paw_datagen_%j.out
# OF labels (r2SCAN+rVV10) with Marc's mldft PAW datagen and the patched VASP 6.5.1 (build.sh).
#   sbatch run.sh <selection file> <pass: 1 or 2> [n_pert, default 10] [workers, default 16] [ranks per worker, default 6]
# Pass 1: ground states + their labels. Pass 2: n_pert self-consistent perturbations + full labels (only cells with a
# saved ground state are queued, so start it after pass 1 has finished).
# Several nodes: submit as an array (--array=0-7); the tasks share the file queue in the out_dir, task 0 coordinates.
# Resubmitting resumes: finished steps are skipped.
#
# Two guards, after the admins killed nine jobs on 2026-11-30:
#   - Lock: the launcher (ranks per worker) lives in out_dir/settings_vasp.json and is rewritten by every job that
#     starts, so a job with other ranks changes the running ones (16 workers x 24 ranks on 96 cores). The job refuses to
#     start while another paw job runs with a different rank count, and when workers x ranks is not 73..96.
#   - Watchdog: once a minute; more VASP ranks than cores, or a 1-minute load above 110 % for 3 minutes or below 70 %
#     for 6 minutes (the queue has run dry), ends the job itself (SIGTERM: the datagen hands its tasks back).
#     Pass 2: below 70 % for 20 minutes or below 45 % for 6 minutes. Its PySCF steps do not fill their threads and
#     the 16 workers of a fresh node reach them together (load 50-65 % for 10-15 minutes), so the pass-1 rule stopped
#     14 of 15 nodes in the night of 2026-12-01.
#     On large cells that first PySCF step (whitening) takes over 25 minutes, so in pass 2 the 70 % rule only
#     counts after 45 minutes; the 45 % rule holds from minute 5.
source /etc/profile
module purge
module use /home/modules/energy/modules/all
module load foss/2025b
SEL=$(realpath $1); PASS=$2; NPERT=${3:-10}; W=${4:-16}; NP=${5:-6}
CORES=$SLURM_NTASKS
ROOT=$HOME/opt/paw_datagen
V=$ROOT/vasp.6.5.1
DATA=$HOME/OFDFT/data/paw_datagen/gap20_fit500
OUT=$DATA/paw/vasp_r2scan_rvv10_pw800_fd1mha

# --- lock
if [ "$PASS" != 1 ] && [ "$PASS" != 2 ]; then echo "REFUSED: pass must be 1 or 2"; exit 2; fi
if [ $((W * NP)) -gt $CORES ] || [ $((W * NP * 4)) -lt $((CORES * 3)) ]; then
    echo "REFUSED: $W workers x $NP ranks = $((W * NP)) on $CORES cores"; exit 2
fi
ME=${SLURM_ARRAY_JOB_ID:-$SLURM_JOB_ID}
OTHERS=$(squeue -u $USER -h -t R -o "%F %j" | awk -v me=$ME '$2 ~ /^paw/ && $1 != me' | wc -l)
if [ -f $OUT/settings_vasp.json ] && [ $OTHERS -gt 0 ]; then
    CUR=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['machine']['mpi_omp']['launcher'][2])" $OUT/settings_vasp.json)
    if [ "$CUR" != "$NP" ]; then
        echo "REFUSED: $OTHERS other paw job(s) run with $CUR ranks per worker, this one asks for $NP"; exit 2
    fi
fi

export TMPDIR=$(mktemp -d -p $([ -d /scratch/$USER ] && echo /scratch/$USER || echo /tmp) paw_XXXXXX)
trap 'rm -rf $TMPDIR' EXIT
export OMP_NUM_THREADS=1
ARGS=(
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
if [ $PASS = 1 ]; then ARGS+=(n_pert=0); else ARGS+=(scf=false n_pert=$NPERT); fi
cd $ROOT/mldft
echo "=== pass $PASS  $W workers x $NP ranks on $(hostname)  $(date)"
.venv/bin/python -m mldft.datagen.paw.datagen "${ARGS[@]}" &
PID=$!

# --- watchdog
(
    hi=0; lo=0; vlo=0; t=0
    [ $PASS = 2 ] && LOMIN=20 || LOMIN=6
    [ $PASS = 2 ] && GRACE=45 || GRACE=5     # minutes before the 70 % rule counts
    while kill -0 $PID 2>/dev/null; do
        sleep 60; t=$((t + 1))
        load=$(cut -d' ' -f1 /proc/loadavg); load=${load%.*}
        ranks=$(pgrep -c -u $USER -x vasp_std_omp)
        [ $((t % 5)) = 0 ] && echo "watchdog $(date +%H:%M) load $load ranks $ranks"
        if [ $ranks -gt $CORES ]; then why="$ranks VASP ranks on $CORES cores"
        else
            [ $load -gt $((CORES * 110 / 100)) ] && hi=$((hi + 1)) || hi=0
            [ $t -gt $GRACE ] && [ $load -lt $((CORES * 70 / 100)) ] && lo=$((lo + 1)) || lo=0
            [ $t -gt 5 ] && [ $load -lt $((CORES * 45 / 100)) ] && vlo=$((vlo + 1)) || vlo=0
            why=""
            [ $hi -ge 3 ] && why="load $load above 110 % for 3 minutes"
            [ $lo -ge $LOMIN ] && why="load $load below 70 % for $LOMIN minutes"
            [ $vlo -ge 6 ] && why="load $load below 45 % for 6 minutes"
        fi
        if [ -n "$why" ]; then
            echo "WATCHDOG STOP $(date +%H:%M): $why"
            kill -TERM $PID; sleep 45; pkill -KILL -u $USER -x vasp_std_omp
            break
        fi
    done
) &
wait $PID
echo "=== pass $PASS exit $?  $(date)"
