"""Candidate functionals against the RPA reference on the four test quantities, for the level-of-theory decision.

Panels: diamond - graphite (meV/atom), amorphous cgap1750 above diamond (meV/atom), triplet vacancy and
split interstitial formation energies (eV, 64-atom cells). Every value is recomputed from the result files
and written to results/lot_compare/lot_summary.json; the settings of each method are printed.
Usage: python plot_lot_summary.py docs/lot_summary.png
"""
import json
import sys
from pathlib import Path

import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
R, P = ROOT / 'results' / 'lot_compare', ROOT / 'results' / 'rpa_pilot'
V = lambda f: json.loads((R / f'{f}.json').read_text())
Rp = lambda f: json.loads((P / f'{f}.json').read_text())


def ec(d, lo, hi):
    """RPA correlation per cell, E_c = E_inf + A ecut^-1.5 fitted over lo..hi eV."""
    e, c = np.array(d['ecut']), np.array(d['E_c_rpa'])
    m = (e >= lo) & (e <= hi)
    return np.linalg.lstsq(np.vstack([np.ones(m.sum()), e[m] ** -1.5]).T, c[m], rcond=None)[0][0]


rpa_tot = lambda d, lo, hi: d['E_hf'] + ec(d, lo, hi)

# tags per method: (diamond/graphite and 64-atom defect cells, amorphous cgap1750 and its diamond reference)
METHODS = {
    'PBE': ('pbe', 'pbe', 'pbe_d5_s0.1', 'pbe_k2'),
    'optB88-vdW\n(C-GAP-20U labels)': ('optb88_vdw', 'optb88_vdw', 'optb88_vdw_d5_s0.1', 'optb88_vdw_k2'),
    'PBE+MBD': ('pbe_mbd', 'pbe_mbd', 'pbe_mbd_d5_s0.1', 'pbe_mbd'),
    'r²SCAN+rVV10': ('r2scan_rvv10_d5', 'r2scan_rvv10_d5', 'r2scan_rvv10_d5_s0.1', 'r2scan_rvv10_d5'),
    'HSE06+MBD': ('hse06_libmbd_d3.4_mk5_ms0', 'hse06_libmbd_d3.4_mk5_ms0', 'hse06_libmbd_d2.5_s0.1_mk5_ms0',
                  'hse06_libmbd_d3.4_mk5_ms0'),
}

out = {}
for name, (t, td, ta, tad) in METHODS.items():
    e = lambda f: V(f)['energy']
    out[name] = {
        'diamond_graphite_meV': 1000 * (e(f'diamond2_{t}') / 2 - e(f'graphite_{t}') / 4),
        'amorphous_cgap1750_meV': 1000 * (V(f'cgap1750_{ta}')['energy_per_atom'] - V(f'diamond2_{tad}')['energy_per_atom']),
        'vacancy_eV': e(f'vacancy63s_{td}') - 63 / 64 * e(f'diamond64_{td}'),
        'split_eV': e(f'split65s_{td}') - 65 / 64 * e(f'diamond64_{td}'),
    }

# RPA: diamond/graphite and defects as fitted in their production runs; ranges over cutoff windows as error bars
D, G, A = Rp('diamond2_k10'), Rp('graphite_d3.355'), Rp('cgap1750_k4')
dg = lambda lo, hi: 1000 * (rpa_tot(D, lo, hi) / 2 - rpa_tot(G, lo, hi) / 4)
d64, vac, spl = Rp('diamond64'), Rp('vacancy63s'), Rp('split65s')
out['RPA'] = {
    'diamond_graphite_meV': dg(300, 450),
    'diamond_graphite_range_meV': [dg(350, 450), dg(400, 450)],
    'amorphous_cgap1750_meV': 1000 * (rpa_tot(A, 200, 300) / 27 - rpa_tot(D, 200, 300) / 2),
    'vacancy_eV': rpa_tot(vac, 150, 200) - 63 / 64 * rpa_tot(d64, 150, 200),
    'split_eV': rpa_tot(spl, 150, 200) - 65 / 64 * rpa_tot(d64, 150, 200),
}
(R / 'lot_summary.json').write_text(json.dumps(out, indent=2) + '\n')

PANELS = [('diamond_graphite_meV', 'Diamond − graphite\n(meV/atom)', '{:+.0f}'),
          ('amorphous_cgap1750_meV', 'Amorphous cgap1750 − diamond\n(meV/atom)', '{:.0f}'),
          ('vacancy_eV', 'Vacancy formation\n(eV, triplet)', '{:.2f}'),
          ('split_eV', 'Split interstitial formation\n(eV, triplet)', '{:.2f}')]
names = list(METHODS)[::-1]                    # HSE06+MBD on top
ACCENT, OTHER, REF = '#2a6fdb', '#8a8986', '#c2410c'
fig, axes = plt.subplots(1, 4, figsize=(15, 3.9), sharey=True)
for ax, (key, title, fmt) in zip(axes, PANELS):
    ref = out['RPA'][key]
    ax.axvline(ref, color=REF, lw=2, zorder=1)
    ax.text(ref, len(names) - 0.35, f' RPA {fmt.format(ref)}', color=REF, fontsize=9, va='bottom')
    if key == 'diamond_graphite_meV':
        lo, hi = sorted(out['RPA']['diamond_graphite_range_meV'] + [ref])[::2]
        ax.axvspan(lo - 2, hi + 2, color=REF, alpha=0.12, lw=0)
        ax.axvline(17, color='#52514e', ls=':', lw=1.5)
        ax.text(17, -0.75, ' exp./DMC +17', fontsize=8.5, color='#52514e')
    for y, n in enumerate(names):
        v = out[n][key]
        ax.axhline(y, color='#e5e4de', lw=0.8, zorder=0)
        ax.plot([ref, v], [y, y], color=ACCENT if n == 'HSE06+MBD' else OTHER, lw=2, zorder=2)
        ax.plot(v, y, 'o', ms=8, color=ACCENT if n == 'HSE06+MBD' else OTHER, mec='white', mew=2, zorder=3)
        lab = fmt.format(v) + (f"  (k {'2.5' if n == 'HSE06+MBD' else '5'})" if key.startswith('amorphous') else '')
        ax.annotate(lab, (v, y), xytext=(0, 8), textcoords='offset points', ha='center', fontsize=8.5,
                    color='#222')
    ax.set_title(title, fontsize=10, loc='left')
    ax.set_ylim(-1, len(names))
    for s in ('top', 'right', 'left'):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis='y', length=0)
    ax.margins(x=0.15)
axes[0].set_yticks(range(len(names)), names, fontsize=9.5)
fig.text(0.5, 0.01, 'Line from the RPA reference to each functional = its error. Amorphous: HSE06+MBD at the production k-density 2.5, '
         'the cheaper functionals at density 5 (finest). Shaded: RPA spread over cutoff-fit windows.\n'
         'Diamond/graphite: converged meshes. Defects: 64-atom cells, PBE triplet geometries; RPA defect values from a 150/200 eV cutoff fit (less certain).',
         ha='center', fontsize=8.5, color='#444')
fig.tight_layout(rect=(0, 0.08, 1, 1))
fig.savefig(sys.argv[1], dpi=150)

for n in ['RPA'] + list(METHODS)[::-1]:
    o = out[n]
    print(f"{n.split(chr(10))[0]:14s} d-g {o['diamond_graphite_meV']:+7.1f}  amorph {o['amorphous_cgap1750_meV']:7.1f}  "
          f"vac {o['vacancy_eV']:5.2f}  split {o['split_eV']:5.2f}")
print()
for n, (t, td, ta, tad) in METHODS.items():
    j = V(f'cgap1750_{ta}')
    inc = {k: v for k, v in j['incar'].items() if k not in ('ncore', 'lwave', 'lcharg', 'laechg', 'lvtot', 'istart', 'nelm', 'magmom')}
    print(n.split('\n')[0], j['kpts'], json.dumps(inc))
