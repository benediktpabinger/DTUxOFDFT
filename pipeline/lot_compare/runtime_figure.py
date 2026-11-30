"""Run time of one single point against cell size, from the wall times stored in results/lot_compare.

One dot per finished run on a C-GAP-20U structure (spin-paired, one node): HSE06+MBD and r2SCAN+rVV10,
coloured by k-point spacing. Usage: python runtime_figure.py -> docs/figures/runtime.png, results/lot_compare/runtime.json
"""
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
R, F = ROOT / 'results' / 'lot_compare', ROOT / 'docs' / 'figures'
INK, MUTED, GRID, BG = '#1f2328', '#5b5f66', '#e6e4df', '#fcfcfb'
SPACING = {'1.7': ('0.6 Å⁻¹', '#9ec5e8'), '2.5': ('0.4 Å⁻¹', '#3b82c4'), '3.4': ('0.3 Å⁻¹', '#3b82c4'), '5': ('0.2 Å⁻¹', '#12355b')}
PAN = [('hse06_libmbd', 'HSE06+MBD'), ('r2scan_rvv10', 'r²SCAN+rVV10')]
rows = []
for f in sorted(R.glob('cgap*_*.json')):
    d = json.loads(f.read_text())
    if d.get('xc') not in dict(PAN) or d.get('spin') or 'wall_s' not in d:
        continue
    m = re.search(r'_d([\d.]+)(_|$)', d['tag'])
    if not m or m.group(1) not in SPACING or '_k2' in d['tag']:
        continue
    rows.append({'cell': d['cell'], 'xc': d['xc'], 'd': m.group(1), 'natoms': d['natoms'], 'nk': d.get('n_ibz_kpts'),
                 'minutes': d['wall_s'] / 60})
(R / 'runtime.json').write_text(json.dumps(rows, indent=1) + '\n')

plt.rcParams.update({'font.size': 13, 'axes.edgecolor': MUTED, 'text.color': INK, 'axes.labelcolor': MUTED,
                     'xtick.color': MUTED, 'ytick.color': MUTED, 'figure.facecolor': BG, 'axes.facecolor': BG})
fig, axes = plt.subplots(1, 2, figsize=(14, 6.6), sharex=True, sharey=True)
for ax, (xc, name) in zip(axes, PAN):
    for dk in ('1.7', '2.5', '5'):
        v = [r for r in rows if r['xc'] == xc and r['d'] == dk]
        if v:
            ax.scatter([r['natoms'] for r in v], [r['minutes'] for r in v], s=[30 + 22 * np.sqrt(r['nk'] or 1) for r in v],
                       color=SPACING[dk][1], edgecolor=BG, linewidth=1, label=f'{SPACING[dk][0]} ({len(v)} runs)', zorder=3)
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_title(name, loc='left', fontsize=17, fontweight='bold', color=INK, pad=10)
    ax.grid(color=GRID, lw=1, zorder=0)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    ax.set_xlabel('atoms in the cell')
    ax.set_xticks([4, 8, 16, 27, 64, 125, 216, 644]); ax.set_xticklabels(['4', '8', '16', '27', '64', '125', '216', '644'])
    ax.set_yticks([1, 10, 60, 600]); ax.set_yticklabels(['1 min', '10 min', '1 h', '10 h'])
    ax.minorticks_off()
    leg = ax.legend(title='k-point spacing', frameon=False, loc='lower right', fontsize=12, title_fontsize=12)
    for h in leg.legend_handles:
        h.set_sizes([80])
axes[0].set_ylabel('wall time on one node')
fig.suptitle('Run time follows atoms × k-points, not atoms alone', x=0.012, ha='left', fontsize=21, fontweight='bold', color=INK)
fig.text(0.012, 0.905, 'One dot per single point on a C-GAP-20U structure. Larger dot: more k-points. '
                       'Small cells need dense meshes, large cells one k-point.', fontsize=13, color=MUTED)
fig.subplots_adjust(left=0.085, right=0.985, top=0.8, bottom=0.11, wspace=0.06)
fig.savefig(F / 'runtime.png', dpi=170)
for xc, name in PAN:
    for dk in ('1.7', '2.5', '5'):
        for lo, hi in ((1, 16), (17, 40), (41, 100), (101, 1000)):
            v = [r['minutes'] for r in rows if r['xc'] == xc and r['d'] == dk and lo <= r['natoms'] <= hi]
            if v:
                print(f'{name:14s} d{dk:4s} {lo:4d}-{hi:4d} atoms  n={len(v):2d}  median {np.median(v):7.1f} min  max {max(v):7.1f}')
