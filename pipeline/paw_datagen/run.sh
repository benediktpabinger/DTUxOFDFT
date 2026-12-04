#!/bin/bash
#SBATCH --job-name=paw_datagen
#SBATCH --partition=epyc96el9
#SBATCH --nodes=1
#SBATCH --ntasks=96
#SBATCH --time=24:00:00
#SBATCH --output=/home/energy/bepab/logs/paw_datagen_%j.out
# OF labels (r2SCAN+rVV10) with Marc's mldft PAW datagen and the patched VASP 6.5.1 (build.sh).
#   sbatch run.sh <selection file> <pass: 1 or 2> [n_pert, default 10] [workers, default 16] [ranks per worker, default 6]
#                 [top-up selection file] [top-up pass]
# Pass 1: ground states + their labels. Pass 2: n_pert self-consistent perturbations + full labels (only cells with a
# saved ground state are queued, so start it after pass 1 has finished).
# Several nodes: submit as an array (--array=0-7); the tasks share the file queue in the out_dir, task 0 coordinates.
# Resubmitting resumes: finished steps are skipped.
#
# Top-up: a datagen worker that finds its queue empty ends, so a node thins out at the end of a queue. With a top-up
# selection the job starts further datagen processes on it for the free worker slots (2 or more free for 4 minutes),
# so the node stays full while the top-up queue has work.
#
# Two guards, after the admins killed nine jobs on 2026-11-30:
#   - Lock: the launcher (ranks per worker) lives in out_dir/settings_vasp.json and is rewritten by every job that
#     starts, so a job with other ranks changes the running ones (16 workers x 24 ranks on 96 cores). The job refuses to
#     start while another paw job runs with a different rank count, and when workers x ranks is not 73..96.
#   - Watchdog: once a minute; more VASP ranks than cores, or a 1-minute load above 110 % for 3 minutes or below 70 %
#     for 6 minutes (the queue has run dry), ends the job itself (SIGTERM: the datagen hands its tasks back).
#     Pass 2 (also as top-up): below 70 % for 20 minutes or below 45 % for 6 minutes. Its PySCF steps do not fill their
#     threads and the 16 workers of a fresh node reach them together (load 50-65 % for 10-15 minutes), so the pass-1
#     rule stopped 14 of 15 nodes in the night of 2026-12-01.
#     On large cells that first PySCF step (whitening) takes over 25 minutes, so in pass 2 the 70 % rule only
#     counts after 45 minutes; the 45 % rule holds from minute 5.
source /etc/profile
module purge
module use /home/modules/energy/modules/all
module load foss/2025b
SEL=$(realpath $1); PASS=$2; NPERT=${3:-10}; W=${4:-16}; NP=${5:-6}
FILLSEL=${6:+$(realpath $6)}; FILLPASS=${7:-2}
# file queue of the top-up selection (datagen's naming), to top up only while it has waiting tasks
qdir() { [ $2 = 1 ] && echo $OUT/queues/gs_vf2_$(basename $1 .txt) || echo $OUT/queues/${TAG}_n${NPERT}_vf2_$(basename $1 .txt)_noscf; }
CORES=$SLURM_NTASKS
ROOT=$HOME/opt/paw_datagen
V=$ROOT/vasp.6.5.1
# Other batch (Marc's bundle of 2026-12-02, 54-64 atom cells): environment variables, e.g.
#   CODE=$HOME/opt/paw_datagen/bundle_20261202_0bea0e1dc/sciai-dft DATA=$HOME/OFDFT/data/paw_datagen/gap20_batch1000 \
#   NCORE=4 TAG=whiten_v4f4s1 P2EXTRA="samples.tag=whiten_v4f4s1 samples.n_soft=1" sbatch run.sh <sel> 2 5 8 12
# Each DATA has its own out_dir, so its own settings_vasp.json and rank count.
CODE=${CODE:-$ROOT/mldft}
DATA=${DATA:-$HOME/OFDFT/data/paw_datagen/gap20_fit500}
NCORE=${NCORE:-2}; KPAR=${KPAR:-2}; TAG=${TAG:-whiten_v4f4}; P2EXTRA=${P2EXTRA:-}
# SLOTS: worker slots of the node when the main selection gets fewer (W) and the top-up the rest from the start,
# e.g. W=6 on pass 1 and SLOTS=8: two slots run pass 2 beside it.
SLOTS=${SLOTS:-$W}
OUT=$DATA/paw/vasp_r2scan_rvv10_pw800_fd1mha

# --- lock
if [ "$PASS" != 1 ] && [ "$PASS" != 2 ]; then echo "REFUSED: pass must be 1 or 2"; exit 2; fi
# LABELONLY=1 (pass 2 on cells whose 11 samples exist, park_label_ready.py): only the label step is left, PySCF on
# about 2 cores for up to 40 minutes. 16 of them on a 96-core node load it to 35 % and the watchdog stops it, the
# step starts again, and so on. So they run packed, 2 threads each, e.g. 12 on a 24-core node; no VASP may start.
LABELONLY=${LABELONLY:-0}; THREADS=$NP
if [ $LABELONLY = 1 ]; then
    THREADS=2
    if [ $PASS != 2 ] || [ $((W * THREADS)) -gt $CORES ] || [ $((W * THREADS * 4)) -lt $((CORES * 3)) ]; then
        echo "REFUSED: label-only needs pass 2 and workers x 2 threads within 75..100 % of $CORES cores"; exit 2
    fi
elif [ $((SLOTS * NP)) -gt $CORES ] || [ $((SLOTS * NP * 4)) -lt $((CORES * 3)) ] || { [ $SLOTS -gt $W ] && [ -z "$FILLSEL" ]; }; then
    echo "REFUSED: $SLOTS slots ($W main) x $NP ranks = $((SLOTS * NP)) on $CORES cores"; exit 2
fi
if [ $((SLOTS * NP)) -gt $CORES ] || [ $SLOTS -lt $W ]; then echo "REFUSED: $SLOTS slots x $NP ranks on $CORES cores"; exit 2; fi
ME=${SLURM_ARRAY_JOB_ID:-$SLURM_JOB_ID}
OTHERS=$(squeue -u $USER -h -t R -o "%F %j" | awk -v me=$ME '$2 ~ /^paw/ && $1 != me' | wc -l)
# NOLOCK=1: the other running paw jobs are known to use another data directory (the check cannot tell)
if [ -f $OUT/settings_vasp.json ] && [ $OTHERS -gt 0 ] && [ "${NOLOCK:-0}" != 1 ]; then
    CUR=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['machine']['mpi_omp']['launcher'][2])" $OUT/settings_vasp.json)
    if [ "$CUR" != "$NP" ]; then
        echo "REFUSED: $OTHERS other paw job(s) run with $CUR ranks per worker, this one asks for $NP"; exit 2
    fi
fi

export TMPDIR=$(mktemp -d -p $([ -d /scratch/$USER ] && echo /scratch/$USER || echo /tmp) paw_XXXXXX)
trap 'rm -rf $TMPDIR' EXIT
# PYTHREADS: threads of the datagen's own Python steps that do not take pyscf_threads (vasp_side replay prepares
# the perturbations with PySCF on one thread otherwise: an hour on a 56-atom cell). VASP keeps the 1 of its settings.
export OMP_NUM_THREADS=${PYTHREADS:-1}
cd $CODE
PIDS=()
# A top-up may come from another batch (FILLCODE, FILLDATA, FILLNCORE, FILLTAG, FILLP2EXTRA): the last few structures
# of one batch cannot fill a node through their one-thread steps, pass 1 of the other batch does (2026-12-03).
start() {   # <selection> <pass> <workers> [fill]
    local code=$CODE data=$DATA ncore=$NCORE p2x=$P2EXTRA
    [ "$4" = fill ] && { code=${FILLCODE:-$CODE}; data=${FILLDATA:-$DATA}; ncore=${FILLNCORE:-$NCORE}; p2x=${FILLP2EXTRA:-$P2EXTRA}; }
    local args=(
      preset=gap20_vasp_r2scan_rvv10
      dataset.dataset_root=$data
      machine.mpi_omp.binary=$V/bin/vasp_std_omp
      machine.potcar_dir=/home/energy/modules/software/VASP/vasp-potpaw-64/potpaw_PBE
      label.core=$V/oflabels/core_vasp_v2.json
      label.basis=$V/oflabels/bases/vf2.npz
      selection=$1
      num_processes=$3 pyscf_threads=$THREADS mem_mb=$((LABELONLY == 1 ? 16000 : 4000 * NP))
      "machine.mpi_omp.launcher=[mpirun,-np,\"$NP\",--bind-to,none]"   # quoted: an integer breaks Popen
      filequeue.retry_failed=true
      machine.mpi_omp.incar.NCORE=$ncore machine.mpi_omp.incar.KPAR=$KPAR
    )
    if [ $2 = 1 ]; then args+=(n_pert=0); else args+=(scf=false n_pert=$NPERT $p2x); fi
    echo "=== start pass $2, $3 workers x $NP ranks, $(basename $1), on $(hostname)  $(date)"
    (cd $code && exec .venv/bin/python -m mldft.datagen.paw.datagen "${args[@]}") &
    PIDS+=($!)
}
start $SEL $PASS $W
[ -n "$FILLSEL" ] && FILLQ=$(OUT=${FILLDATA:-$DATA}/paw/vasp_r2scan_rvv10_pw800_fd1mha; TAG=${FILLTAG:-$TAG}; qdir $FILLSEL $FILLPASS)

# --- watchdog and top-up
alive() { local p; for p in "${PIDS[@]}"; do kill -0 $p 2>/dev/null && return 0; done; return 1; }
hi=0; lo=0; vlo=0; t=0; fl=0; nfill=0; tfill=-10; declare -A IDLE
# pass 2 on the large cells runs at 55-75 % with every worker busy (whitening and label steps on about 2 cores), so
# the 70 % rule stopped full, productive nodes about once an hour (night of 2026-12-02): 50 % for 30 minutes, or
# 35 % for 10 minutes, in pass 2 and with a top-up; pass 1 alone keeps 70 % for 6 minutes and 45 % for 6 minutes
# LONGPY=1: pass 1 on the 54-64 atom cells of batch 2, whose label step runs an hour partly on few cores (the
# pass-1 rule stopped the first test node at load 53 with seven of eight workers busy, 2026-12-02)
if [ $PASS = 2 ] || [ -n "$FILLSEL" ] || [ "${LONGPY:-0}" = 1 ]; then LOPCT=50; LOMIN=30; VLOPCT=35; VLOMIN=10; else LOPCT=70; LOMIN=6; VLOPCT=45; VLOMIN=6; fi
[ $PASS = 2 ] && GRACE=45 || GRACE=5     # minutes before the 70 % rule counts
while alive; do
    sleep 60; t=$((t + 1))
    load=$(cut -d' ' -f1 /proc/loadavg); load=${load%.*}
    ranks=$(pgrep -c -u $USER -x vasp_std_omp)
    busy=0; for p in "${PIDS[@]}"; do busy=$((busy + $(pgrep -c -P $p))); done     # one child step per busy worker
    # a top-up process without a running step for 3 minutes holds workers that may claim tasks later (102 ranks on
    # 96 cores on 2026-12-01): end it
    for p in "${PIDS[@]:1}"; do
        kill -0 $p 2>/dev/null || continue
        [ $(pgrep -c -P $p) = 0 ] && IDLE[$p]=$((${IDLE[$p]:-0} + 1)) || IDLE[$p]=0
        [ ${IDLE[$p]} -ge 3 ] && { echo "top-up process $p idle, ended"; kill -TERM $p; }
    done
    [ $((t % 5)) = 0 ] && echo "watchdog $(date +%H:%M) load $load ranks $ranks busy $busy"
    if [ -n "$FILLSEL" ] && [ $t -gt 5 ] && [ $nfill -lt 40 ]; then
        waiting=$(find $FILLQ/todo -type f 2>/dev/null | wc -l)
        [ -d $FILLQ ] || waiting=$((SLOTS - busy))      # no queue yet: the first top-up process creates it
        [ $((SLOTS - busy)) -ge 2 ] && [ $waiting -gt 0 ] && [ $((t - tfill)) -ge 6 ] && fl=$((fl + 1)) || fl=0
        if [ $fl -ge 4 ]; then
            nfill=$((nfill + 1)); fl=0; tfill=$t
            echo "top-up $(date +%H:%M): $busy of $SLOTS workers busy, $waiting waiting"
            n=$((SLOTS - busy)); [ $n -gt $waiting ] && n=$waiting
            start $FILLSEL $FILLPASS $n fill
        fi
    fi
    why=""
    if [ $LABELONLY = 1 ] && [ $ranks -gt 0 ]; then why="VASP started in a label-only job"
    elif [ $ranks -gt $CORES ]; then why="$ranks VASP ranks on $CORES cores"
    else
        [ $load -gt $((CORES * 110 / 100)) ] && hi=$((hi + 1)) || hi=0
        [ $t -gt $GRACE ] && [ $load -lt $((CORES * LOPCT / 100)) ] && lo=$((lo + 1)) || lo=0
        [ $t -gt 5 ] && [ $load -lt $((CORES * VLOPCT / 100)) ] && vlo=$((vlo + 1)) || vlo=0
        [ $hi -ge 3 ] && why="load $load above 110 % for 3 minutes"
        [ $lo -ge $LOMIN ] && why="load $load below $LOPCT % for $LOMIN minutes"
        [ $vlo -ge $VLOMIN ] && why="load $load below $VLOPCT % for $VLOMIN minutes"
    fi
    if [ -n "$why" ]; then
        echo "WATCHDOG STOP $(date +%H:%M): $why"
        kill -TERM "${PIDS[@]}" 2>/dev/null; sleep 45; pkill -KILL -u $USER -x vasp_std_omp
        break
    fi
done
wait
python3 $HOME/OFDFT/pipeline/paw_datagen/ledger.py > /dev/null     # one row per structure, rebuilt from disk
echo "=== end  $(date)"
