"""Progress of the OF-label run (Marc's mldft PAW datagen) on Benni's 263 structures: one square per structure.

  python pipeline/paw_datagen/progress_figure.py    ->  docs/figures/paw_progress.png, results/paw_datagen/progress.json
"""
import json
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'data/paw_datagen/gap20_fit500'
CELLS = DATA / 'paw/vasp_r2scan_rvv10_pw800_fd1mha/cells'
SPLIT = ROOT / 'pipeline/paw_datagen/split'
EXTRA = (8, 39, 9674, 13260, 14226, 17630)          # the six larger overlap structures (frames)

meta = json.loads((DATA / 'meta.json').read_text())
frame_id = {m['frame']: m['index'] for m in meta}
ids = [int(x) for x in (SPLIT / 'all_Benni_263_ids.txt').read_text().split()]
overlap = {int(x) for x in (SPLIT / 'overlap20_ids.txt').read_text().split()} | {frame_id[f] for f in EXTRA}

STAGES = ['Not finished', 'Ground state + label', 'Pass 2 started', 'Full label set']
COL = ['#e4e6ea', '#a9c6e8', '#4f8fd0', '#12406f']    # one hue, light to dark, on a neutral "nothing yet"
rows = []
for i in ids:
    c = CELLS / meta[i]['name']
    n = len(list(c.glob('samples_*/p*.npz')))
    if (c / 'labels/vf2_whiten_v4f4_n10/labels.npz').exists():
        s = 3
    elif (c / 'labels/vf2_gs/labels.npz').exists():
        s = 2 if n else 1
    else:
        s = 0
    rows.append(dict(frame=meta[i]['frame'], type=meta[i]['config_type'], natoms=meta[i]['natoms'], stage=s,
                     samples=n, overlap=i in overlap))
count = [sum(r['stage'] == s for r in rows) for s in range(4)]
out = dict(time=datetime.now().isoformat(timespec='minutes'), n=len(rows), stages=dict(zip(STAGES, count)),
           samples=sum(min(r['samples'], 10) for r in rows), structures=rows)
(ROOT / 'results/paw_datagen').mkdir(parents=True, exist_ok=True)
(ROOT / 'results/paw_datagen/progress.json').write_text(json.dumps(out, indent=1))

types = sorted({r['type'] for r in rows}, key=lambda t: -sum(r['type'] == t for r in rows))
PER = 34                                              # squares per line
lines = []                                            # (label, [rows])
for t in types:
    rs = sorted((r for r in rows if r['type'] == t), key=lambda r: (r['natoms'], r['frame']))
    for k in range(0, len(rs), PER):
        lines.append((f"{t.replace('_', ' ')}  ({len(rs)})" if k == 0 else '', rs[k:k + PER]))

fig, ax = plt.subplots(figsize=(13.5, 0.36 * len(lines) + 2.6))
for y, (label, rs) in enumerate(lines):
    ax.text(-0.6, y + 0.45, label, ha='right', va='center', fontsize=11, color='#30343b')
    for x, r in enumerate(rs):
        ax.add_patch(Rectangle((x + 0.06, y + 0.06), 0.88, 0.78, color=COL[r['stage']], lw=0))
        if r['overlap']:
            ax.plot(x + 0.5, y + 0.45, 'o', ms=4.2, color='#f2a33a', mec='white', mew=0.6)
ax.set_xlim(-9.5, PER + 0.3)
ax.set_ylim(len(lines) + 0.2, -0.3)
ax.axis('off')
done, part, gs_only, none = count[3], count[2], count[1], count[0]
fig.text(0.02, 0.965, f'{done} of {len(rows)} structures fully labelled, {part} more part-way through pass 2', fontsize=17,
         weight='bold', color='#1c1f24', va='top')
fig.text(0.02, 0.918, f"Ground-state label done for {len(rows) - none}.  One square per structure, sorted by size within each "
         f"type.  {out['time'].replace('T', ' ')}", fontsize=10.5, color='#5b616b', va='top')
hx = 0.02
for s in (3, 2, 1, 0):
    fig.patches.append(Rectangle((hx, 0.035), 0.016, 0.028, transform=fig.transFigure, color=COL[s], lw=0))
    fig.text(hx + 0.021, 0.049, f'{STAGES[s]} ({count[s]})', fontsize=10.5, va='center', color='#30343b')
    hx += 0.2
fig.lines.append(plt.Line2D([hx + 0.008], [0.049], marker='o', ms=6, color='#f2a33a', mec='white', mew=0.8,
                            transform=fig.transFigure, ls=''))
fig.text(hx + 0.021, 0.049, f'Overlap with Marc ({sum(r["overlap"] for r in rows)})', fontsize=10.5, va='center',
         color='#30343b')
fig.subplots_adjust(left=0.01, right=0.995, top=0.88, bottom=0.09)
(ROOT / 'docs/figures').mkdir(parents=True, exist_ok=True)
fig.savefig(ROOT / 'docs/figures/paw_progress.png', dpi=150, facecolor='white')
print(dict(zip(STAGES, count)), 'samples', out['samples'])
