#!/bin/bash
# Full output of a finished batch: one uncompressed tar + .sha256 + README on scratch3, sent to Marc and Tobias
# (FileSender) and parked on the DTU Energy O: drive (rclone, checked byte by byte). Deletes nothing.
#   bash ship_full.sh <batch key> <data dir> <tar name> <README file>
# e.g. bash ship_full.sh fit500 ~/OFDFT/data/paw_datagen/gap20_fit500 benni_batch1_full ~/.../README.txt
# Runs on the login node: tar and sha256 are disk-bound (a few CPU minutes), the upload about 4 s CPU per GB.
set -o pipefail
KEY=$1; SRC=$(realpath $2); NAME=$3; README=$4
S=/home/scratch3/s242862/ofdft_paw_datagen/shipments; mkdir -p $S
O='dtufiles:enrgk$/ENRGK/Sections/ASM - Atomic Scale Materials Modelling/bepab_niflheim_archive/ofdft_paw_datagen'
RES=$HOME/OFDFT/results/paw_datagen
T=$S/$NAME.tar
cd $(dirname $SRC)
echo "=== tar $(date +%H:%M:%S)"
# the job queues are bookkeeping of our cluster only
tar -cf $T --exclude='*/queues' $(basename $SRC) || { echo "TAR FAILED"; exit 1; }
n_src=$(find $(basename $SRC) -path '*/queues' -prune -o -type f -print | wc -l)
n_tar=$(tar -tf $T | grep -cv '/$')
echo "files: source $n_src, tar $n_tar"
[ "$n_src" = "$n_tar" ] || { echo "COUNT MISMATCH"; exit 1; }
echo "=== sha256 $(date +%H:%M:%S)"
(cd $S && sha256sum $NAME.tar > $NAME.sha256 && cat $NAME.sha256)
cp $README $S/${NAME}_README.txt
GB=$(du -s --block-size=1G $T | cut -f1)
echo "=== send $(date +%H:%M:%S)  $GB GB"
cd $S
$HOME/bin/fs_send.py --sender bepab@dtu.dk --to marc.ickler@iwr.uni-heidelberg.de \
    --to tobias.rieger@stud.uni-heidelberg.de $NAME.tar $NAME.sha256 ${NAME}_README.txt 2>&1 \
    | grep -E "transfer id|rror" | tee $S/$NAME.sent
ID=$(grep -o "transfer id: [0-9]*" $S/$NAME.sent | grep -o "[0-9]*$")
if [ -n "$ID" ]; then
    echo "$(date +%F),$KEY,full output ($GB GB),DeiC FileSender,Marc Ickler; Tobias Rieger,transfer $ID (expires $(date -d '+8 days' +%F)),$NAME.tar; .sha256; README,$GB,sent; confirmation pending" >> $RES/shipments.csv
else
    echo "SEND FAILED"
fi
echo "=== park on O: $(date +%H:%M:%S)"
rclone copy $S "$O" --include "$NAME.*" --include "${NAME}_README.txt" --transfers 4 --stats 120s --stats-one-line -v 2>&1 | grep -v "no hashes in common" | tail -3
echo "=== check on O: $(date +%H:%M:%S)"
if rclone check $S "$O" --include "$NAME.*" --include "${NAME}_README.txt" --download --checkers 4 2>&1 | tail -3; then
    echo "$(date +%F),$KEY,full output ($GB GB),O: ASM bepab_niflheim_archive/ofdft_paw_datagen,$NAME.tar + .sha256,checked byte by byte" >> $RES/parked.csv
    echo "PARKED OK"
else
    echo "CHECK FAILED"
fi
python3 $HOME/OFDFT/pipeline/paw_datagen/inventory.py > /dev/null
echo "=== DONE $(date +%H:%M:%S)"
