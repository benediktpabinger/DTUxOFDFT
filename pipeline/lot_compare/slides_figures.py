"""Figures for the level-of-theory discussion (Monday slides), every value recomputed from the result files.

Writes docs/figures/{rpa_convergence,errors_vs_rpa,mbd_effect,census,cost}.png and
results/lot_compare/slides_numbers.json (the numbers the slides quote).
RPA amorphous - diamond values: 200-300 eV fit at 3x3x3/4x4x4, shifted by the 300-400 minus 200-300 eV fit
difference measured on cgap1750 at 3x3x3 (that difference is also the error bar).
Usage: python slides_figures.py
"""
import json
from pathlib import Path

import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
R, P, F = ROOT / 'results' / 'lot_compare', ROOT / 'results' / 'rpa_pilot', ROOT / 'docs' / 'figures'
F.mkdir(exist_ok=True)
V = lambda f: json.loads((R / f'{f}.json').read_text())
Rp = lambda f: json.loads((P / f'{f}.json').read_text())
INK, MUTED, GRID, BG = '#1f2328', '#5b5f66', '#e6e4df', '#fcfcfb'
HSE, R2, GGA, REF = '#2563c9', '#d4761c', '#7d7b76', '#1f2328'
plt.rcParams.update({'font.size': 15, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': MUTED,
                     'ytick.color': MUTED, 'figure.facecolor': BG, 'axes.facecolor': BG, 'font.family': 'DejaVu Sans'})


def ec(d, lo, hi):
    """RPA correlation per cell, E_c = E_inf + A ecut^-1.5 fitted over lo..hi eV."""
    e, c = np.array(d['ecut']), np.array(d['E_c_rpa'])
    m = (e >= lo) & (e <= hi)
    return np.linalg.lstsq(np.vstack([np.ones(m.sum()), e[m] ** -1.5]).T, c[m], rcond=None)[0][0]


tot = lambda d, lo, hi: d['E_hf'] + ec(d, lo, hi)
D, G = Rp('diamond2_k10'), Rp('graphite_d3.355')
rel = lambda d, lo, hi: 1000 * (tot(d, lo, hi) / d['natoms'] - tot(D, lo, hi) / 2)   # meV/atom above diamond

# ---- RPA references --------------------------------------------------------------------------
shift = rel(Rp('cgap1750_k3_e400'), 300, 400) - rel(Rp('cgap1750_k3_e400'), 200, 300)
ref = {'Diamond − graphite': (1000 * (tot(D, 300, 450) / 2 - tot(G, 300, 450) / 4), 2.0),
       'cgap1750\ndense amorphous': (rel(Rp('cgap1750_k4'), 200, 300) + shift, abs(shift)),
       'cgap1383\nRSS crystal': (rel(Rp('cgap1383_k10'), 300, 400), 4.5),
       'cgap460\nlow-density amorphous': (rel(Rp('cgap460_k3'), 200, 300) + shift, abs(shift))}
for c in ('cgap960', 'cgap1050', 'cgap1351'):                       # added when their RPA has landed
    if (P / f'{c}_k3.json').exists():
        ref[f'{c}'] = (rel(Rp(f'{c}_k3'), 200, 300) + shift, abs(shift))

# functional tags: (diamond/graphite tag, cgap tag, diamond reference tag for cgap cells)
FUN = {'PBE': ('pbe_d5', 'pbe_d5_s0.1', 'pbe_d5'),
       'optB88-vdW': ('optb88_vdw_d5', 'optb88_vdw_d5_s0.1', 'optb88_vdw_d5'),
       'PBE+MBD': ('pbe_mbd_d5', 'pbe_mbd_d5_s0.1', 'pbe_mbd_d5'),
       'r²SCAN+rVV10': ('r2scan_rvv10_d5', 'r2scan_rvv10_d5_s0.1', 'r2scan_rvv10_d5'),
       'HSE06 (no dispersion)': ('hse06_d3.4', 'hse06_d2.5_s0.1', 'hse06_d3.4'),
       'HSE06+MBD': ('hse06_libmbd_d2.5_mk5_ms0', 'hse06_libmbd_d2.5_s0.1_mk5_ms0', 'hse06_libmbd_d2.5_mk5_ms0')}
if (R / 'diamond2_hse06_d3_d2.5.json').exists():
    FUN['HSE06+D3'] = ('hse06_d3_d2.5', 'hse06_d3_d2.5_s0.1', 'hse06_d3_d2.5')


def value(fun, key):
    t, tc, td = FUN[fun]
    if key.startswith('Diamond'):
        return 1000 * (V(f'diamond2_{t}')['energy'] / 2 - V(f'graphite_{t}')['energy'] / 4)
    f = R / f"{key.split()[0]}_{tc}.json"
    if not f.exists():
        return None
    return 1000 * (json.loads(f.read_text())['energy_per_atom'] - V(f'diamond2_{td}')['energy_per_atom'])


err = {f: {k: (None if value(f, k) is None else value(f, k) - r) for k, (r, _) in ref.items()} for f in FUN}
census = {r['cell']: r for r in json.loads((R / 'census.json').read_text())['rows']}

# ---- figure: errors against RPA --------------------------------------------------------------
keys = list(ref)
fig, axes = plt.subplots(1, len(keys), figsize=(4.2 * len(keys), 6.2), sharey=True)
names = list(FUN)[::-1]
for ax, k in zip(np.atleast_1d(axes), keys):
    ax.axvline(0, color=REF, lw=2)
    ax.axvspan(-ref[k][1], ref[k][1], color=REF, alpha=0.08, lw=0)
    for y, n in enumerate(names):
        e = err[n][k]
        ax.axhline(y, color=GRID, lw=1, zorder=0)
        if e is None:
            continue
        col = HSE if n.startswith('HSE') else R2 if n.startswith('r²') else GGA
        face = BG if 'no dispersion' in n else col
        mk = 's' if 'D3' in n else 'o'
        ax.plot([0, e], [y, y], color=col, lw=2, alpha=0.6)
        ax.plot(e, y, mk, ms=11, color=col, mfc=face, mew=2.2)
        ax.annotate(f'{e:+.0f}', (e, y), xytext=(0, 10), textcoords='offset points', ha='center', fontsize=13,
                    color=INK)
    ax.set_title(k, fontsize=15, loc='left', color=INK)
    ax.margins(x=0.18)
    ax.set_xlabel('error vs RPA (meV/atom)', fontsize=13, color=MUTED)
    for s in ('top', 'right', 'left'):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis='y', length=0)
np.atleast_1d(axes)[0].set_yticks(range(len(names)), names, fontsize=14)
fig.tight_layout()
fig.savefig(F / 'errors_vs_rpa.png', dpi=200)

# ---- figure: MBD contribution vs two-fold fraction -------------------------------------------
cells = ['cgap1383', 'cgap1750', 'cgap960', 'cgap1050', 'cgap1351', 'cgap460']
mbd = {c: 1000 * ((V(f'{c}_pbe_mbd_d5_s0.1')['energy_per_atom'] - V(f'{c}_pbe_d5_s0.1')['energy_per_atom'])
                  - (V('diamond2_pbe_mbd_d5')['energy_per_atom'] - V('diamond2_pbe_d5')['energy_per_atom']))
       for c in cells}
fig, ax = plt.subplots(figsize=(10, 6.2))
x = [100 * census[c]['f2'] for c in cells]
ax.axhline(0, color=MUTED, lw=1)
ax.plot(x, [mbd[c] for c in cells], 'o', ms=13, color=HSE, mec=BG, mew=2)
for c, xi in zip(cells, x):
    ax.annotate(f"{c}\n{census[c]['rho']:.2f} g/cm³", (xi, mbd[c]), xytext=(10, -6), textcoords='offset points',
                fontsize=12, color=MUTED)
ax.set_xlabel('two-fold (chain-like) atoms in the cell (%)')
ax.set_ylabel('MBD shift of E − E(diamond) (meV/atom)')
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
ax.grid(axis='y', color=GRID)
ax.set_xlim(-3, 55)
fig.tight_layout()
fig.savefig(F / 'mbd_effect.png', dpi=200)

# ---- figure: dataset census ------------------------------------------------------------------
rows = list(census.values())
am = [r for r in rows if r['config_type'] == 'Amorphous_Bulk']
fig, (a1, a2) = plt.subplots(1, 2, figsize=(15, 5.8))
a1.hist([r['rho'] for r in am], bins=np.arange(1.0, 3.8, 0.1), color=GGA, edgecolor=BG)
for c in ('cgap460', 'cgap1351', 'cgap1050', 'cgap960', 'cgap1750'):
    a1.axvline(census[c]['rho'], color=HSE, lw=2)
    a1.text(census[c]['rho'], a1.get_ylim()[1] * 0.97, c, rotation=90, va='top', ha='right', fontsize=11, color=HSE)
a1.set_xlabel('density (g/cm³)')
a1.set_ylabel('amorphous structures')
a1.set_title(f'Amorphous bulk: {len(am)} of {len(rows)} structures', loc='left', fontsize=15)
f2 = np.array([100 * r['f2'] for r in rows])
a2.hist(f2, bins=np.arange(0, 101, 5), color=GGA, edgecolor=BG)
a2.axvline(20, color=R2, lw=2, ls='--')
a2.text(21, a2.get_ylim()[1] * 0.9, f'≥ 20 %: {(f2 >= 20).sum()} structures ({(f2 >= 20).mean():.0%})', fontsize=13,
        color=INK)
a2.set_xlabel('two-fold atoms in the structure (%)')
a2.set_ylabel('structures (whole dataset)')
a2.set_title('All of C-GAP-20U', loc='left', fontsize=15)
for a in (a1, a2):
    for s in ('top', 'right'):
        a.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig(F / 'census.png', dpi=200)

# ---- figure: RPA convergence -----------------------------------------------------------------
fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(16, 5.6))
d = Rp('cgap1750_k3_e400')
e = np.array(d['ecut'])
a1.plot(e ** -1.5 * 1e4, np.array(d['E_c_rpa']) / d['natoms'], 'o', ms=10, color=INK)
for lo, hi, col in ((200, 300, GGA), (300, 400, HSE)):
    m = (e >= lo) & (e <= hi)
    A = np.polyfit(e[m] ** -1.5, np.array(d['E_c_rpa'])[m] / d['natoms'], 1)
    xx = np.linspace(0, e.min() ** -1.5, 50)
    a1.plot(xx * 1e4, np.polyval(A, xx), color=col, lw=2, label=f'fit {lo}–{hi} eV')
a1.set_xlabel('ecut$^{-1.5}$ (×10⁻⁴ eV$^{-1.5}$)')
a1.set_ylabel('E$_c$ per atom (eV)')
a1.set_title('Cutoff extrapolation (cgap1750, 3×3×3)', loc='left', fontsize=14)
a1.legend(frameon=False, fontsize=12)
ks = {'cgap1750': ['cgap1750_k2', 'cgap1750_k3_e400', 'cgap1750_k4'], 'cgap460': ['cgap460_k2', 'cgap460_k3'],
      'cgap1383': ['cgap1383_k6', 'cgap1383_k8', 'cgap1383_k10']}
for (c, runs), col, mk in zip(ks.items(), (INK, MUTED, '#a3a09a'), 'os^'):
    kk = [Rp(r)['kpts'][0] for r in runs]
    vv = [rel(Rp(r), 200, 300) for r in runs]
    a2.plot(kk, np.array(vv) - vv[-1], mk + '-', ms=9, color=col, lw=2, label=c)
a2.axhline(0, color=MUTED, lw=1)
a2.set_xlabel('k-mesh (n×n×n)')
a2.set_ylabel('E − E(densest mesh) (meV/atom)')
a2.set_title('k-point convergence', loc='left', fontsize=14)
a2.legend(frameon=False, fontsize=12)
win = [(200, 350), (250, 400), (300, 450), (350, 450), (400, 450)]
dg = [1000 * (tot(D, lo, hi) / 2 - tot(G, lo, hi) / 4) for lo, hi in win]
a3.plot(range(len(win)), dg, 'o-', ms=9, color=INK, lw=2)
a3.set_xticks(range(len(win)), [f'{lo}–{hi}' for lo, hi in win], fontsize=11)
a3.axhline(17, color=MUTED, ls=':', lw=1.5)
a3.text(0, 15, 'exp./DMC ≈ +17', fontsize=12, color=MUTED, va='top')
a3.set_xlabel('fit window (eV)')
a3.set_ylabel('diamond − graphite (meV/atom)')
a3.set_title('Cutoff-window sensitivity', loc='left', fontsize=14)
for a in (a1, a2, a3):
    for s in ('top', 'right'):
        a.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig(F / 'rpa_convergence.png', dpi=200)

# ---- figure: cost ----------------------------------------------------------------------------
hse_h = V('cost_calibration')['dataset_epyc96_node_h']['d2.5_nkred1']
r2 = V('cost_r2scan')['dataset_epyc96_node_h']
bars = [('HSE06+MBD\n(spacing 0.4 Å⁻¹)', hse_h, HSE), ('r²SCAN+rVV10\n(spacing 0.2 Å⁻¹)', r2['d5'], R2),
        ('r²SCAN+rVV10\n(spacing 0.4 Å⁻¹)', r2['d2.5'], R2)]
fig, ax = plt.subplots(figsize=(11, 5.4))
for i, (n, h, col) in enumerate(bars):
    ax.barh(i, h, color=col, height=0.55)
    ax.text(h + 150, i, f'{h:,.0f} node-h  ≈ {h / 20 / 24:.1f} days on 20 nodes', va='center', fontsize=14,
            color=INK)
ax.set_yticks(range(len(bars)), [b[0] for b in bars], fontsize=14)
ax.invert_yaxis()
ax.set_xlim(0, hse_h * 1.6)
ax.set_xlabel('epyc96 node-hours for all 6,088 structures')
for s in ('top', 'right', 'left'):
    ax.spines[s].set_visible(False)
ax.tick_params(axis='y', length=0)
fig.tight_layout()
fig.savefig(F / 'cost.png', dpi=200)

out = {'rpa_cutoff_shift_meV': shift, 'rpa_ref_meV': {k.replace('\n', ' '): v for k, v in ref.items()},
       'errors_meV': {f: {k.replace('\n', ' '): v for k, v in e.items()} for f, e in err.items()},
       'mbd_shift_meV': mbd, 'cost_node_h': {'hse06_mbd_d2.5': hse_h, **{f'r2scan_{k}': v for k, v in r2.items()}}}
(R / 'slides_numbers.json').write_text(json.dumps(out, indent=1) + '\n')
print(json.dumps(out, indent=1))
