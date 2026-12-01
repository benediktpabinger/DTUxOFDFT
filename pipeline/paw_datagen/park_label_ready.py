"""Cells whose pass-2 samples are complete (zero + p000..p009) but whose labels are missing, and that wait in a
pass-2 queue: take them out of that queue (todo -> parked) and write them as a selection for a label-only job
(run.sh with LABELONLY=1). Cells claimed by a running job are left alone.

  python pipeline/paw_datagen/park_label_ready.py   ->  prints the selection file and the number of cells
"""
import json
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'data/paw_datagen/gap20_fit500'
OUT = DATA / 'paw/vasp_r2scan_rvv10_pw800_fd1mha'
meta = json.loads((DATA / 'meta.json').read_text())

picked = []
for q in sorted(OUT.glob('queues/whiten_v4f4_n10_vf2_p2_batch[BC]_ids_noscf')):
    for f in sorted(q.glob('todo/*/*')):
        i = int(f.name.split('@')[0])
        c = OUT / 'cells' / meta[i]['name']
        names = {p.stem for p in c.glob('samples_whiten_v4f4/*.npz')}
        if not {'zero', *(f'p{k:03d}' for k in range(10))} <= names:
            continue
        if (c / 'labels/vf2_whiten_v4f4_n10/labels.npz').exists():
            continue
        (q / 'parked').mkdir(exist_ok=True)
        f.rename(q / 'parked' / f.name)
        picked.append(i)
sel = ROOT / f"pipeline/paw_datagen/split/label_{time.strftime('%m%d_%H%M')}_ids.txt"
if picked:
    sel.write_text('\n'.join(map(str, sorted(set(picked)))) + '\n')
print(sel if picked else '-', len(set(picked)))
