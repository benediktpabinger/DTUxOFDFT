#!/bin/bash
#SBATCH --job-name=paw_move
#SBATCH --partition=xeon24el9
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --time=08:00:00
#SBATCH --output=/home/energy/bepab/logs/paw_move_%j.out
# Moves a batch's out_dir from home to scratch3 (agreed with Benedikt 2026-12-05): parallel rsync, then file count and
# byte sum of both sides compared; only if equal is the home copy removed and replaced by a link, as for gap20_fit500.
# No paw job may run on the batch meanwhile. Then submits the jobs given in $AFTER (one command line per line).
#   sbatch move_batch.sh <batch folder name, e.g. gap20_batch1000>
B=$1
SRC=$HOME/OFDFT/data/paw_datagen/$B
DST=/home/scratch3/s242862/ofdft_paw_datagen/$B
[ -L $SRC ] && { echo "REFUSED: $SRC is already a link"; exit 2; }
[ -n "$(squeue -u $USER -h -t R,CG -o %j | grep -v paw_move | grep '^paw')" ] && { echo "REFUSED: paw jobs still running"; exit 2; }
mkdir -p $DST/paw/vasp_r2scan_rvv10_pw800_fd1mha/cells
C=paw/vasp_r2scan_rvv10_pw800_fd1mha/cells
echo "=== copy $(date +%H:%M)"
(cd $SRC/$C && ls) | xargs -P 16 -I{} rsync -a $SRC/$C/{} $DST/$C/ || { echo "RSYNC FAILED"; exit 1; }
rsync -a $SRC/ $DST/ || { echo "RSYNC FAILED"; exit 1; }
echo "=== check $(date +%H:%M)"
count() { (cd $1 && find . -type f -printf '%s\n' | awk '{n++; s+=$1} END{printf "%d files %.0f bytes\n", n, s}'); }
a=$(count $SRC); b=$(count $DST)
echo "home:     $a"; echo "scratch3: $b"
[ "$a" = "$b" ] || { echo "MISMATCH: home copy kept"; exit 1; }
echo "=== replace home copy by a link $(date +%H:%M)"
rm -rf $SRC && ln -s $DST $SRC && ls -ld $SRC
echo "=== submit $(date +%H:%M)"
cd $HOME/OFDFT/pipeline/paw_datagen
for v in $(env | grep -o '^SLURM_[A-Z_]*'); do unset $v; done   # this job's 24 tasks must not reach the new jobs
while read -r line; do [ -n "$line" ] && eval "$line"; done < ${AFTER:-/dev/null}
echo "=== end $(date +%H:%M)"
