"""Defect formation energies in the 216-atom cell, where computed (PBE-relaxed triplet geometries).
Filled = computed at 216 atoms; hollow = 64-atom value + PBE finite-size shift (not computed at 216).
Usage: python plot_fe_216.py out.png"""
import json, os, sys
from pathlib import Path
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

L = Path(__file__).resolve().parents[2] / 'results' / 'lot_compare'
R = L.parent / 'rpa_pilot'
def E(c, xc):
    f = L / f'{c}_{xc}.json'
    return json.load(open(f))['energy'] if f.exists() else None
def ef(defect, bulk, xc, n, nb, dxc=None):
    a, b = E(defect, dxc or xc), E(bulk, xc)
    return None if a is None or b is None else a - n / nb * b

rows = [('RPA@PBE', None), ('HSE06+MBD', 'hse06_mbd'), ('r²SCAN+rVV10', 'r2scan_rvv10'), ('SCAN+rVV10', 'scan_rvv10'),
        ('PBE+MBD-NL', 'pbe_mbdnl'), ('PBE+MBD', 'pbe_mbd'), ('optB88-vdW', 'optb88_vdw'), ('PBE', 'pbe')]
shift = {'vac': ef('vacancy215', 'diamond216', 'pbe', 215, 216, 'pbe_spin') - ef('vacancy63s', 'diamond64', 'pbe', 63, 64),
         'split': ef('split217', 'diamond216', 'pbe', 217, 216, 'pbe_spin') - ef('split65s', 'diamond64', 'pbe', 65, 64)}
import numpy as np
def rpa64(c):
    r = json.load(open(R / f'{c}.json')); x = np.array([150., 200.]) ** -1.5
    return r['E_hf'] + np.polyfit(x, np.array(r['E_c_rpa'])[:2], 1)[1]
rpa = {'vac': rpa64('vacancy63s') - 63 / 64 * rpa64('diamond64'), 'split': rpa64('split65s') - 65 / 64 * rpa64('diamond64')}

panels = [('vac', 'Vacancy formation energy', 'vacancy215s', 'vacancy63s', 215, 63, 6.6, 6.852),
          ('split', 'Split-interstitial formation energy', 'split217s', 'split65s', 217, 65, 11.4, 11.648)]
fig, axes = plt.subplots(1, 2, figsize=(13, 5.4), sharey=True)
out = []
for ax, (key, title, big, small, nb_, ns_, paper, paired216) in zip(axes, panels):
    for i, (name, xc) in enumerate(rows):
        y = len(rows) - 1 - i
        ax.axhline(y, color='#e5e4de', lw=0.8, zorder=0)
        if xc is None:
            v = rpa[key] + shift[key]; kind = 'est'
        elif xc == 'pbe':
            v = ef(big[:-1], 'diamond216', 'pbe', nb_, 216, 'pbe_spin'); kind = 'calc'
        else:
            v = ef(big, 'diamond216', xc, nb_, 216); kind = 'calc'
            if v is None:
                v64 = ef(small, 'diamond64', xc, ns_, 64)
                v, kind = (v64 + shift[key], 'est') if v64 is not None else (None, None)
        if v is None: continue
        mk = '^' if xc is None else 'o'
        ax.plot(v, y, mk, ms=10 if xc is None else 8, mfc='#2a78d6' if kind == 'calc' else 'white', mec='#2a78d6', mew=2, zorder=3)
        ax.annotate(f'{v:.2f}', (v, y), xytext=(9, -3), textcoords='offset points', fontsize=8.5, color='#333')
        out.append(f'{key:5s} {name:13s} {v:7.3f} {kind}')
    ax.plot(paired216, 0, 'o', ms=8, mfc='white', mec='#eb6834', mew=2, zorder=3)
    ax.annotate(f'{paired216:.2f}', (paired216, 0), xytext=(9, -3), textcoords='offset points', fontsize=8.5, color='#333')
    ax.axvline(paper, color='#898781', ls=':', lw=1.5); ax.text(paper, len(rows) - 0.42, f' paper {paper}', fontsize=8.5, color='#666')
    if key == 'vac':
        ax.axvspan(5.62, 6.30, color='#898781', alpha=0.13, lw=0); ax.axvline(5.96, color='#52514e', lw=1.3)
        ax.text(5.98, len(rows) - 0.45, 'DMC 5.96 ± 0.34\n(54 atoms)', fontsize=8.5, color='#52514e', ha='left', va='top')
    ax.set_title(f'{title}, 216 atoms\n(PBE finite-size shift 64 → 216: {shift[key]:+.2f} eV)', fontsize=11, pad=14)
    ax.set_xlabel('eV'); ax.set_ylim(-0.7, len(rows) - 0.1)
    for sp in ['top', 'right']: ax.spines[sp].set_visible(False)
axes[0].set_yticks(range(len(rows))); axes[0].set_yticklabels([r[0] for r in rows][::-1])
fig.text(0.5, 0.01, 'Blue filled = triplet, computed at 216 atoms (single point on the PBE-relaxed 216-atom geometry).  Blue hollow = triplet, 64-atom value + PBE finite-size shift (not computed at 216).\n'
         'Orange hollow = PBE spin-paired, computed at 216 atoms.  Dotted = GAP-20 paper (optB88-vdW, 216 atoms, spin-paired).', ha='center', fontsize=8.5, color='#444')
fig.tight_layout(rect=(0, 0.07, 1, 1)); fig.savefig(sys.argv[1], dpi=150)
print('\n'.join(out)); print('shift', shift)
