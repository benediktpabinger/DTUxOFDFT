#!/bin/bash
# Pass-2 nodes on batch 2 (p2_e): when tasks wait in todo (handed back by a stopped node), starts one node per 8
# of them, up to 6 nodes, while the queue has not drained. Once DRAINED, no new job joins (a join re-adds unfinished cells that others are still running).
# Replacements go to ~/logs/p2_watch.log; ends when the queue drains.
Q=/home/scratch3/s242862/ofdft_paw_datagen/gap20_batch1000/paw/vasp_r2scan_rvv10_pw800_fd1mha/queues/whiten_v4f4s1_n5_vf2_p2_e_ids_noscf
L=$HOME/OFDFT/pipeline/paw_datagen/batch1000/start_p2e.txt
cd $HOME/OFDFT/pipeline/paw_datagen
while true; do
    n=$(squeue -u $USER -h -n paw_b1k_p2 | wc -l)
    if [ -e $Q/DRAINED ]; then echo "$(date +%H:%M) queue drained, $n p2 jobs left"; exit 0; fi
    # only for waiting tasks (handed back by a stopped node): one node per 8, at most 6 nodes in all
    t=$(find $Q/todo -type f | wc -l); pend=$(squeue -u $USER -h -t PD -n paw_b1k_p2 | wc -l)   # submitted, not yet claiming
    want=$(( (t + 7) / 8 - pend )); [ $((n + want)) -gt 6 ] && want=$((6 - n))
    if [ $want -gt 0 ]; then
        for i in $(seq 1 $want); do
            eval "$(head -1 $L | sed 's/--begin=now+0minutes //')"
        done
        echo "$(date +%H:%M) $want node(s) started for $t waiting tasks" >> $HOME/logs/p2_watch.log
    fi
    sleep 600
done
