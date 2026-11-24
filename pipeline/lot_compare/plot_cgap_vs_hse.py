"""Cheap functionals and HSE06+MBD at several k-meshes against converged HSE06+MBD, on the
C-GAP-20U test structures where the HSE06+MBD reference has no shortcut (full exchange mesh).

Energy: E_rel = E/atom(structure) - E/atom(diamond), diamond (cgap4476) taken at each functional's
converged mesh (density 5 for the cheap functionals, doubled mesh without NKRED for HSE06+MBD).
Plotted: E_rel(functional, mesh) - E_rel(HSE06+MBD reference). For diamond itself this is the
k-mesh error alone. Forces: RMS deviation from the HSE06+MBD reference forces.
Reference per structure: HSE06+MBD on the doubled mesh, full exchange mesh. C60 is an isolated
molecule (one k-point at every density), so its coarse-mesh run is the reference.
Usage: python plot_cgap_vs_hse.py out.png  ->  also results/lot_compare/cgap_vs_hse.csv
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

RES = Path(__file__).resolve().parents[2] / 'results' / 'lot_compare'
R = {}
for f in RES.glob('cgap[0-9]*.json'):
    d = json.loads(f.read_text())
    R[(d['cell'], d['tag'])] = d

CELLS = [('cgap4612', 'Graphite\n4 atoms'), ('cgap4476', 'Diamond\n8 atoms'), ('cgap1261', 'SACADA\n18 atoms'),
         ('cgap1418', 'Nanotube\n36 atoms'), ('cgap2391', 'C60\n60 atoms')]
FUNCS = [('pbe', 'PBE', '#2a78d6'), ('optb88_vdw', 'optB88-vdW\n(dataset)', '#eb6834'),
         ('pbe_mbd', 'PBE+MBD', '#1baf7a'), ('r2scan_rvv10', 'r²SCAN\n+rVV10', '#eda100'),
         ('hse06_mbd', 'HSE06+MBD', '#6250d6')]
MESHES = [('d1.7', 'coarse (1.7)', 'o'), ('d1.7_k2_nk2', 'doubled, NKRED=2', 'P'), ('d1.7_k2', 'doubled (≈3.4)', 's'),
          ('d5', 'dataset (5)', 'D'), ('d10', 'dense (10)', '^')]
CONV = {'hse06_mbd': 'd1.7_k2'}                       # converged mesh used for the diamond reference


def get(cell, f, m):
    return R.get((cell, f'{f}_{m}_s0.1'))


def epa(d):
    return d['energy'] / d['natoms'] * 1000


def ref(cell):
    return get(cell, 'hse06_mbd', 'd1.7_k2') or (get(cell, 'hse06_mbd', 'd1.7') if cell == 'cgap2391' else None)


dia = {f: get('cgap4476', f, CONV.get(f, 'd5')) for f, _, _ in FUNCS}
rows = []
for cell, _ in CELLS:
    r = ref(cell)
    erel_ref = epa(r) - epa(dia['hse06_mbd'])
    for f, _, _ in FUNCS:
        for m, _, _ in MESHES:
            d = get(cell, f, m)
            if d is None or (f == 'hse06_mbd' and d is r and cell != 'cgap2391'):
                continue
            if cell == 'cgap2391' and f == 'hse06_mbd':
                continue                                  # the reference itself
            dE = epa(d) - epa(dia[f]) - erel_ref
            dF = float(np.sqrt(((np.array(d['forces']) - np.array(r['forces'])) ** 2).mean()))
            rows.append(dict(cell=cell, functional=f, mesh=m, dE_meV_atom=dE, F_rmse_eV_A=dF))

with open(RES / 'cgap_vs_hse.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, list(rows[0]))
    w.writeheader()
    for r in rows:
        w.writerow({k: (f'{v:.4g}' if isinstance(v, float) else v) for k, v in r.items()})

ink, ink2, grid = '#0b0b0b', '#52514e', '#e4e3df'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': ink2, 'axes.labelcolor': ink, 'xtick.color': ink2,
                     'ytick.color': ink2})
fig, axes = plt.subplots(1, 3, figsize=(16, 5.6))
fig.patch.set_facecolor('#fcfcfb')
xs = np.arange(len(CELLS))
nf = len(FUNCS)


def own_conv(cell, f):
    # each functional's own converged energy: HSE06+MBD reference mesh, cheap functionals density 10 (C60: any)
    return get(cell, f, 'd10') if f != 'hse06_mbd' else ref(cell)


def pick(cell, f, m, key):
    v = [r[key] for r in rows if r['cell'] == cell and r['functional'] == f and r['mesh'] == m]
    return v[0] if v else None


# (a) functional: energy at the converged mesh vs the HSE06+MBD reference
# (b) mesh: each functional's error at the coarse and doubled meshes against its own converged mesh
# (c) forces at the converged mesh vs the HSE06+MBD reference
for k, ax in enumerate(axes):
    ax.set_facecolor('#fcfcfb')
    ax.axhline(0, color=ink2, lw=1)
    for i, (f, lab, col) in enumerate(FUNCS):
        x = xs + (i - (nf - 1) / 2) * 0.15
        if k == 0 and f != 'hse06_mbd':
            ax.plot(x, [pick(c, f, 'd5', 'dE_meV_atom') for c, _ in CELLS], 'o', ms=8, color=col,
                    mec='#fcfcfb', mew=1.2, label=lab.replace('\n', ' '))
        if k == 2 and f != 'hse06_mbd':
            ax.plot(x, [pick(c, f, 'd5', 'F_rmse_eV_A') for c, _ in CELLS], 'o', ms=8, color=col,
                    mec='#fcfcfb', mew=1.2, label=lab.replace('\n', ' '))
        if k == 1:
            for m, mk in (('d1.7', 'o'), ('d1.7_k2_nk2' if f == 'hse06_mbd' else 'd1.7_k2', 's')):
                y = []
                for c, _ in CELLS:
                    d, conv = get(c, f, m), own_conv(c, f)
                    y.append(epa(d) - epa(conv) if d is not None and conv is not None else np.nan)
                ax.plot(x, y, mk, ms=7, color=col, mec='#fcfcfb', mew=1.2,
                        label=(lab.replace('\n', ' ') if mk == 'o' else None))
    ax.set_xticks(xs)
    ax.set_xticklabels([t for _, t in CELLS], fontsize=8)
    ax.grid(axis='y', color=grid, lw=0.8)
    for s_ in ('top', 'right'):
        ax.spines[s_].set_visible(False)
axes[0].set_title('a  Functional: relative energy vs HSE06+MBD\n(cheap functionals at density 5)', loc='left', fontsize=10)
axes[0].set_ylabel('E/atom(structure) − E/atom(diamond),\nminus the same for HSE06+MBD (meV/atom)')
axes[1].set_title('b  k-mesh: error vs each functional\'s own converged mesh', loc='left', fontsize=10)
axes[1].set_ylabel('E/atom(mesh) − E/atom(converged) (meV/atom)')
axes[2].set_title('c  Functional: force deviation from HSE06+MBD\n(cheap functionals at density 5)', loc='left', fontsize=10)
axes[2].set_ylabel('RMS force deviation (eV/Å)')
axes[0].legend(frameon=False, fontsize=8, loc='lower left')
h = [plt.Line2D([], [], ls='', marker='o', ms=7, color=ink2, label='coarse (1.7)'),
     plt.Line2D([], [], ls='', marker='s', ms=7, color=ink2, label='doubled (≈3.4; HSE06: with NKRED=2)')]
axes[1].legend(handles=axes[1].get_legend_handles_labels()[0] + h, frameon=False, fontsize=7.5, loc='upper right')
fig.text(0.01, 0.01, 'Reference: HSE06+MBD on the doubled mesh with the full exchange mesh (C60: Γ, one k-point at any density). '
         'Converged mesh in (b): density 10 for the cheap functionals, the reference for HSE06+MBD. Diamond energy zero per functional at its '
         'converged mesh. VASP 600 eV, Gaussian 0.1 eV, spin-paired, dataset geometries.', fontsize=7.5, color=ink2, wrap=True)
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig(sys.argv[1], dpi=150, facecolor=fig.get_facecolor())
for r in rows:
    print(f"{r['cell']:9s} {r['functional']:13s} {r['mesh']:12s} dE={r['dE_meV_atom']:+8.2f}  F={r['F_rmse_eV_A']:.3f}")
