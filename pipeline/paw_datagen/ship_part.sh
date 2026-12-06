#!/bin/bash
# A part of batch 2: the structures complete now and not shipped before, as labels (export_labels.py) and full output
# (two uncompressed tars of the same cells, so that no single upload or rclone process passes the login node's 20 CPU
# minutes), sent to Marc and Tobias (FileSender, one transfer per tar) and parked on O: (checked byte by byte).
# Deletes nothing. Writes the tars to scratch3.
#   bash ship_part.sh <part name, e.g. benni_batch2_part1>
set -o pipefail
NAME=$1
H=$HOME/OFDFT/pipeline/paw_datagen
RES=$HOME/OFDFT/results/paw_datagen
EXP=$HOME/OFDFT/data/paw_datagen/export
SRC=$(realpath $HOME/OFDFT/data/paw_datagen/gap20_batch1000)
OUT=paw/vasp_r2scan_rvv10_pw800_fd1mha
S=/home/scratch3/s242862/ofdft_paw_datagen/shipments; mkdir -p $S
O='dtufiles:enrgk$/ENRGK/Sections/ASM - Atomic Scale Materials Modelling/bepab_niflheim_archive/ofdft_paw_datagen'
TO="--to marc.ickler@iwr.uni-heidelberg.de --to tobias.rieger@stud.uni-heidelberg.de"

echo "=== labels $(date +%H:%M:%S)"
# structures of batch 2 already in a part that was sent
grep -h "^benni_batch2_part" $RES/exports.csv | cut -d, -f1 | sort -u > $S/$NAME.earlier_archives
if [ -s $S/$NAME.earlier_archives ]; then
    echo "REFUSED: parts after the first need export_labels.py to leave out shipped cells (not written yet)"; exit 2
fi
python3 $H/export_labels.py batch1000 ${NAME}_labels | tail -1 || { echo "EXPORT FAILED"; exit 1; }
TGZ=$(ls -t $EXP/${NAME}_labels_*.tar.gz | head -1)
tar -tzf $TGZ | grep '/cell.json$' | cut -d/ -f3 | sort > $S/$NAME.cells
N=$(wc -l < $S/$NAME.cells)
echo "$N structures"

# code version per structure: p2_e ran on 8088d5a7c from 2026-12-05 16:47, all earlier ones on 0bea0e1dc
python3 - $S/$NAME.cells $H/batch1000/p2_e_ids.txt $SRC/meta.json > $S/${NAME}_code_versions.csv <<'EOF'
import json, sys
cells = open(sys.argv[1]).read().split()
p2e = set(map(int, open(sys.argv[2]).read().split()))
idx = {m['name']: m['index'] for m in json.load(open(sys.argv[3]))}
print('name,dataset_id,pass2_code')
for c in cells:
    print(f"{c},{idx[c]},{'8088d5a7c' if idx[c] in p2e else '0bea0e1dc'}")
EOF

echo "=== full tars $(date +%H:%M:%S)"
cd $(dirname $SRC); B=$(basename $SRC)
TOP="$B/meta.json $B/raw $B/$OUT/config.yaml $B/$OUT/label_vf2.yaml $B/$OUT/potcars.yaml $B/$OUT/samples_whiten_v4f4s1.yaml $B/$OUT/settings_vasp.json $B/$OUT/logs"
split -n l/2 -d $S/$NAME.cells $S/$NAME.cells_
for p in a b; do
    lst=$S/$NAME.cells_0$([ $p = a ] && echo 0 || echo 1)
    T=$S/${NAME}_full_$p.tar
    tar -cf $T $TOP $(sed "s#^#$B/$OUT/cells/#" $lst) || { echo "TAR FAILED"; exit 1; }
    n_src=$(find $TOP $(sed "s#^#$B/$OUT/cells/#" $lst) -type f | wc -l)
    n_tar=$(tar -tf $T | grep -cv '/$')
    echo "$p: $(wc -l < $lst) cells, files source $n_src, tar $n_tar, $(du -s --block-size=1G $T | cut -f1) GB"
    [ "$n_src" = "$n_tar" ] || { echo "COUNT MISMATCH"; exit 1; }
done

echo "=== sha256 $(date +%H:%M:%S)"
cd $S
for p in a b; do sha256sum ${NAME}_full_$p.tar > ${NAME}_full_$p.sha256; cat ${NAME}_full_$p.sha256; done
cp $TGZ ${TGZ%.tar.gz}.sha256 $S/
L=$(basename $TGZ)
sed -e "s/@NAME@/$NAME/g" -e "s/@N@/$N/g" -e "s/@LABELS@/$L/g" $H/batch1000/README_part.txt > ${NAME}_README.txt

echo "=== send $(date +%H:%M:%S)"
GB=$(du -sc --block-size=1G ${NAME}_full_?.tar | tail -1 | cut -f1)
send() { $HOME/bin/fs_send.py --sender bepab@dtu.dk $TO "$@" 2>&1 | grep -E "transfer id|rror"; }
send $L ${L%.tar.gz}.sha256 ${NAME}_README.txt ${NAME}_code_versions.csv ${NAME}_full_a.tar ${NAME}_full_a.sha256 | tee $NAME.sent
send ${NAME}_full_b.tar ${NAME}_full_b.sha256 | tee -a $NAME.sent
IDS=$(grep -o "transfer id: [0-9]*" $NAME.sent | grep -o "[0-9]*$" | tr '\n' ' ')
if [ $(echo $IDS | wc -w) = 2 ]; then
    exp=$(date -d '+8 days' +%F)
    echo "$(date +%F),batch1000,labels: $N complete cells (part 1),DeiC FileSender,Marc Ickler; Tobias Rieger,transfer ${IDS%% *} (expires $exp),$L; .sha256; README; code_versions.csv,$(du -s --block-size=1M $TGZ | awk '{printf "%.2f", $1/1024}'),sent; confirmation pending" >> $RES/shipments.csv
    echo "$(date +%F),batch1000,full output part 1 ($N cells; $GB GB),DeiC FileSender,Marc Ickler; Tobias Rieger,transfers $(echo $IDS | tr ' ' '+') (expires $exp),${NAME}_full_a.tar; ${NAME}_full_b.tar; .sha256,$GB,sent; confirmation pending" >> $RES/shipments.csv
else
    echo "SEND FAILED ($IDS)"
fi

echo "=== park on O: $(date +%H:%M:%S)"
ok=1
for f in $L ${NAME}_full_a.tar ${NAME}_full_b.tar; do
    rclone copy $S "$O/batch2" --include "${f%.tar*}.*" --transfers 2 -v 2>&1 | grep -v "no hashes in common" | tail -1
done
rclone copy $S "$O/batch2" --include "${NAME}_README.txt" --include "${NAME}_code_versions.csv" -q
echo "=== check on O: $(date +%H:%M:%S)"
for f in $L ${NAME}_full_a.tar ${NAME}_full_b.tar; do
    rclone check $S "$O/batch2" --include "${f%.tar*}.*" --download --checkers 2 2>&1 | tail -2 || ok=0
done
if [ $ok = 1 ]; then
    echo "$(date +%F),batch1000,full output part 1 ($N cells; $GB GB) + labels,O: ASM bepab_niflheim_archive/ofdft_paw_datagen/batch2,${NAME}_full_a/b.tar + $L,checked byte by byte" >> $RES/parked.csv
    echo "PARKED OK"
else
    echo "CHECK FAILED"
fi
python3 $H/inventory.py > /dev/null
echo "=== DONE $(date +%H:%M:%S)"
