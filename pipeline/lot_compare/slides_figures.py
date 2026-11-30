"""Figures for the level-of-theory discussion (Monday slides), every value recomputed from the result files.

Writes docs/figures/{rpa_convergence,errors_vs_rpa,errors_candidates,error_vs_density,accuracy_vs_cost,
mbd_effect,census,cost}.png and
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
# small metallic cells added on 29 Nov: cutoffs to 400 eV, so the 300-400 eV fit directly
for c, run in (('cgap561', 'cgap561_k8'), ('cgap6083', 'cgap6083_k4')):
    if (P / f'{run}.json').exists():
        ref[c] = (rel(Rp(run), 300, 400), abs(rel(Rp(run), 300, 400) - rel(Rp(run), 200, 300)))

# functional tags: (diamond/graphite tag, cgap tag, diamond reference tag for cgap cells)
FUN = {'PBE': ('pbe_d5', 'pbe_d5_s0.1', 'pbe_d5'),
       'optB88-vdW': ('optb88_vdw_d5', 'optb88_vdw_d5_s0.1', 'optb88_vdw_d5'),
       'PBE+MBD': ('pbe_mbd_d5', 'pbe_mbd_d5_s0.1', 'pbe_mbd_d5'),
       'r²SCAN+rVV10': ('r2scan_rvv10_d5', 'r2scan_rvv10_d5_s0.1', 'r2scan_rvv10_d5'),
       'HSE06 (no dispersion)': ('hse06_d3.4', 'hse06_d2.5_s0.1', 'hse06_d3.4'),
       'HSE06+MBD': ('hse06_libmbd_d2.5_mk5_ms0', 'hse06_libmbd_d2.5_s0.1_mk5_ms0', 'hse06_libmbd_d2.5_mk5_ms0')}
if (R / 'diamond2_scan_rvv10_d5.json').exists():
    FUN['SCAN+rVV10'] = ('scan_rvv10_d5', 'scan_rvv10_d5_s0.1', 'scan_rvv10_d5')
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
CAND = ['PBE', 'r²SCAN+rVV10', 'HSE06 (no dispersion)', 'HSE06+D3', 'HSE06+MBD']
CAND = [n for n in CAND if n in FUN]


def errors_fig(funs, fname):
    fig, axes = plt.subplots(1, len(keys), figsize=(4.2 * len(keys), 1.8 + 0.72 * len(funs)), sharey=True)
    names = funs[::-1]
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
        ax.set_title(k, fontsize=15, loc='left', color=INK, pad=14)
        ax.set_ylim(-0.4, len(names) - 0.35)
        ax.margins(x=0.18)
        ax.set_xlabel('error vs RPA (meV/atom)', fontsize=13, color=MUTED)
        for s in ('top', 'right', 'left'):
            ax.spines[s].set_visible(False)
        ax.tick_params(axis='y', length=0)
    np.atleast_1d(axes)[0].set_yticks(range(len(names)), names, fontsize=14)
    fig.tight_layout()
    fig.savefig(F / fname, dpi=200)


errors_fig(list(FUN), 'errors_vs_rpa.png')
errors_fig(CAND, 'errors_candidates.png')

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

# ---- figure: error against density, over the dataset's density distribution ------------------
STYLE = {'PBE': (GGA, 'o', GGA, ':'), 'r²SCAN+rVV10': (R2, 'o', R2, '-'), 'HSE06 (no dispersion)': (HSE, 'o', BG, ''),
         'HSE06+D3': (HSE, 's', HSE, '--'), 'HSE06+MBD': (HSE, 'o', HSE, '-')}
ckeys = sorted((k for k in ref if k.startswith('cgap')), key=lambda k: census[k.split()[0]]['rho'])
fig, (a1, a2) = plt.subplots(2, 1, figsize=(12, 8.6), sharex=True, gridspec_kw={'height_ratios': [2.6, 1]})
a1.axhline(0, color=REF, lw=2)
a1.axhspan(-abs(shift), abs(shift), color=REF, alpha=0.08, lw=0)
for n in CAND:
    col, mk, face, ls = STYLE[n]
    pts = [(census[k.split()[0]]['rho'], err[n][k]) for k in ckeys if err[n][k] is not None]
    a1.plot(*zip(*pts), ls=ls, marker=mk, ms=11, color=col, mfc=face, mew=2.2, lw=2, label=n)
for i, k in enumerate(ckeys):
    c = k.split()[0]
    a1.axvline(census[c]['rho'], color=GRID, lw=1, zorder=0)
    a1.text(census[c]['rho'], 1.02 + 0.05 * (i % 2), c, transform=a1.get_xaxis_transform(), ha='center', fontsize=12, color=MUTED)
a1.set_ylabel('error vs RPA (meV/atom)')
a1.legend(frameon=False, fontsize=13, ncol=2, loc='lower right')
a2.hist([r['rho'] for r in am], bins=np.arange(1.0, 3.8, 0.1), color=GGA, edgecolor=BG)
a2.set_xlabel('density (g/cm³)')
a2.set_ylabel('amorphous\nstructures')
for a in (a1, a2):
    for s in ('top', 'right'):
        a.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig(F / 'error_vs_density.png', dpi=200)

# ---- figure: one panel per reference (incl. defects), with reliability and dataset share --------
rows_all = list(census.values())
ntype = lambda *ty: sum(r['config_type'] in ty for r in rows_all)
near = lambda c: sum(abs(r['rho'] - census[c]['rho']) <= 0.25 for r in am)      # amorphous, similar density
D64 = Rp('diamond64')
DEF_TAG = {'PBE': 'pbe_d5', 'optB88-vdW': 'optb88_vdw_d5', 'PBE+MBD': 'pbe_mbd_d5', 'r²SCAN+rVV10': 'r2scan_rvv10_d5',
           'HSE06+D3': 'hse06_d3_d3.4', 'HSE06+MBD': 'hse06_libmbd_d3.4_mk5_ms0'}


def defect_err(cell, n):
    d = Rp(cell)
    rpa = tot(d, 150, 200) - n / 64 * tot(D64, 150, 200)
    return {f: V(f'{cell}_{tg}')['energy'] - n / 64 * V(f'diamond64_{tg}')['energy'] - rpa for f, tg in DEF_TAG.items()}


# title, error dict, unit, RPA uncertainty, reliability, reason, structures of this kind, what they are
PAN = [('Diamond − graphite\n2 and 4 atoms', 'Diamond − graphite', 3, 'solid', 'dense k-mesh, cutoff to 450 eV',
        ntype('Diamond', 'Graphite'), 'diamond and graphite cells'),
       ('cgap1383 · 4 atoms\nsearch-found crystal, 3.38 g/cm³', 'cgap1383', 5, 'solid', '4 atoms, fully converged',
        ntype('Crystalline_RSS'), 'structure-search crystals'),
       ('cgap561 · 4 atoms\nmetallic crystal, 3.04 g/cm³', 'cgap561', 8, 'solid', 'k-mesh and cutoff both checked',
        ntype('SACADA'), 'known allotropes'),
       ('cgap1750 · 27 atoms\ndense amorphous, 3.49 g/cm³', 'cgap1750', 10, 'solid', 'k-mesh and cutoff both checked',
        near('cgap1750'), 'amorphous at 3.5 ± 0.25 g/cm³'),
       ('cgap960 · 27 atoms\namorphous, 2.27 g/cm³', 'cgap960', 15, 'fair', 'one k-mesh, cutoff to 300 eV',
        near('cgap960'), 'amorphous at 2.3 ± 0.25 g/cm³'),
       ('cgap1050 · 27 atoms\namorphous, 2.05 g/cm³', 'cgap1050', 30, 'rough', 'small gap, no valid k-mesh check',
        near('cgap1050'), 'amorphous at 2.1 ± 0.25 g/cm³'),
       ('cgap1351 · 27 atoms\nlow-density amorphous, 1.79 g/cm³', 'cgap1351', 30, 'fair', 'one k-mesh, long cutoff extrapolation',
        near('cgap1351'), 'amorphous at 1.8 ± 0.25 g/cm³'),
       ('cgap460 · 27 atoms\nlow-density amorphous, 1.50 g/cm³', 'cgap460', 35, 'fair', 'long cutoff extrapolation',
        near('cgap460'), 'amorphous at 1.5 ± 0.25 g/cm³'),
       ('cgap6083 · 8 atoms\nchain-rich, 1.37 g/cm³', 'cgap6083', 65, 'rough', 'k-mesh not converged (65 from 3 to 4)',
        ntype('LD_iter1'), 'low-density search cells')]
panels = []
for title, k, unc, trust, why, n, what in PAN:
    kk = next((x for x in ref if x.startswith(k)), None)
    panels.append((title, None if kk is None else {f: err[f][kk] for f in FUN}, 'meV/atom', unc, trust, why, n, what))
for title, cell, n, unc, trust, why in (('Vacancy · 63 atoms\nformation energy', 'vacancy63s', 63, 0.5, 'rough',
                                         'two cutoffs only, no gap'),
                                        ('Split interstitial · 65 atoms\nformation energy', 'split65s', 65, 0.4, 'fair',
                                         'two cutoffs only')):
    panels.append((title, defect_err(cell, n), 'eV', unc, trust, why, ntype('Defects'), 'defect cells (all kinds)'))

# panel headers: what kind of structure (large), then which cell and what is special about it (small)
DESC = {'Diamond': ('Diamond − graphite', 'the two stable crystals\n2 and 4 atoms'),
        'cgap1383': ('Dense crystal', 'from a random structure search\ncgap1383 · 4 atoms · 3.38 g/cm³'),
        'cgap561': ('Metallic crystal', 'known allotrope, all atoms three-fold\ncgap561 · 4 atoms · 3.04 g/cm³'),
        'cgap6083': ('Chain-rich cell', 'low density, metallic, half chain-like\ncgap6083 · 8 atoms · 1.37 g/cm³'),
        'cgap1750': ('High density', 'amorphous carbon, diamond-like\ncgap1750 · 27 atoms · 3.49 g/cm³'),
        'cgap960': ('Medium density', 'amorphous carbon\ncgap960 · 27 atoms · 2.27 g/cm³'),
        'cgap1050': ('Medium density', 'amorphous carbon\ncgap1050 · 27 atoms · 2.05 g/cm³'),
        'cgap1351': ('Low density', 'amorphous, many chain-like atoms\ncgap1351 · 27 atoms · 1.79 g/cm³'),
        'cgap460': ('Low density', 'amorphous, many chain-like atoms\ncgap460 · 27 atoms · 1.50 g/cm³'),
        'Vacancy': ('Vacancy', 'diamond with one atom removed\n63 atoms · triplet'),
        'Split': ('Split interstitial', 'diamond with one extra atom\n65 atoms · triplet')}
ICON = {'Diamond': 'pair', 'cgap1383': 'crystal', 'cgap561': 'crystal', 'cgap6083': 'low', 'cgap1750': 'high', 'cgap960': 'medium', 'cgap1050': 'medium',
        'cgap1351': 'low', 'cgap460': 'low', 'Vacancy': 'vacancy', 'Split': 'split'}


def icon(a, kind):
    """Small pictogram of the structure type: atoms as dots."""
    a.set_xlim(0, 1); a.set_ylim(0, 1); a.set_aspect('equal'); a.axis('off'); a.set_anchor('W')
    grid = [(x, y) for x in (0.18, 0.5, 0.82) for y in (0.18, 0.5, 0.82)]
    rng = np.random.default_rng(3)
    dots = lambda pts, s=5.5, **kw: a.plot(*zip(*pts), 'o', ms=s, color=INK, mew=0, clip_on=False, **kw)
    if kind == 'pair':                                    # a diamond and a stack of layers
        a.add_patch(plt.Polygon([(0.22, 0.95), (0.44, 0.5), (0.22, 0.05), (0, 0.5)], fill=False, ec=INK, lw=2))
        for y in (0.22, 0.5, 0.78):
            a.plot([0.58, 1.0], [y, y], color=INK, lw=2.4, solid_capstyle='round')
    elif kind == 'crystal':
        dots(grid)
    elif kind in ('high', 'medium'):
        n = 4 if kind == 'high' else 3
        g = np.linspace(0.12, 0.88, n)
        dots([(x + rng.uniform(-0.07, 0.07), y + rng.uniform(-0.07, 0.07)) for x in g for y in g], 5 if n == 4 else 5.5)
    elif kind == 'low':                                   # few atoms, some in a chain
        chain = [(0.12, 0.2), (0.38, 0.42), (0.62, 0.38), (0.88, 0.62)]
        a.plot(*zip(*chain), color=INK, lw=1.6)
        dots(chain + [(0.25, 0.85), (0.8, 0.12)])
    elif kind == 'vacancy':
        dots([g for g in grid if g != (0.5, 0.5)])
        a.plot(0.5, 0.5, 'o', ms=6, mfc='none', mec=INK, mew=1.3, ls='')
    elif kind == 'split':
        dots([g for g in grid if g != (0.5, 0.5)])
        dots([(0.41, 0.41), (0.59, 0.59)], 5)


# dataset slices, one per reference and no structure counted twice: amorphous structures go to the reference
# cell nearest in density; both defect panels stand for the same Defects group; the rest has no reference
acell = sorted(('cgap460', 'cgap1351', 'cgap1050', 'cgap960', 'cgap1750'), key=lambda c: census[c]['rho'])
edges = [0] + [(census[a]['rho'] + census[b]['rho']) / 2 for a, b in zip(acell, acell[1:])] + [99]
SLICE = {'Diamond': (ntype('Diamond', 'Graphite'), 'diamond and\ngraphite cells'),
         'cgap1383': (ntype('Crystalline_RSS'), 'structure-search\ncrystals'),
         'cgap561': (ntype('SACADA'), 'known allotropes\n(SACADA)'),
         'cgap6083': (ntype('LD_iter1'), 'low-density\nsearch cells')}
for c, lo, hi in zip(acell, edges, edges[1:]):
    rng = f'below {hi:.2f}' if lo == 0 else f'above {lo:.2f}' if hi == 99 else f'{lo:.2f}–{hi:.2f}'
    SLICE[c] = (sum(lo <= r['rho'] < hi for r in am), f'amorphous\n{rng} g/cm³')
# cells that behave alike share one slice: the two low-density ones, and the two of medium density
SLICE['cgap460'] = SLICE['cgap1351'] = (SLICE['cgap460'][0] + SLICE['cgap1351'][0],
                                        f'amorphous\nbelow {edges[2]:.2f} g/cm³')
SLICE['cgap960'] = SLICE['cgap1050'] = (SLICE['cgap960'][0] + SLICE['cgap1050'][0],
                                        f'amorphous\n{edges[2]:.2f}–{edges[4]:.2f} g/cm³')
SAME = {'Split': 'Vacancy', 'cgap1351': 'cgap460', 'cgap1050': 'cgap960'}
SLICE['Vacancy'] = SLICE['Split'] = (ntype('Defects'), 'all defect\nstructures')
ORDER = ['Diamond', 'cgap1383', 'cgap561'] + [c for c in acell[::-1] if c not in SAME] + ['cgap6083', 'Vacancy']
sizes = [SLICE[k][0] for k in ORDER]
sizes.append(len(rows_all) - sum(sizes))                  # no reference
TRUST = {'solid': '#17552b', 'fair': '#8a5a00', 'rough': '#a3301f'}
# candidates on top, the others below a gap as points of comparison; k-point spacing next to each name
SPACING = {'r²SCAN+rVV10': '0.2', 'HSE06+D3': '0.4', 'HSE06+MBD': '0.4', 'PBE': '0.2', 'optB88-vdW': '0.2',
           'PBE+MBD': '0.2', 'HSE06 (no dispersion)': '0.4', 'SCAN+rVV10': '0.2'}
days = lambda h: f'{h / 20 / 24:.1f}' if h / 20 / 24 < 10 else f'{h / 20 / 24:.0f}'    # on 20 nodes
COSTLAB = {'r²SCAN+rVV10': f'{days(r2["d5"])} days', 'HSE06+D3': f'≈ {days(hse_h)} days',
           'HSE06+MBD': f'{days(hse_h)} days', 'HSE06 (no dispersion)': f'≈ {days(hse_h)} days'}
for BASE in ('RPA', 'HSE06+D3'):
    TOP = [f for f in ('RPA', 'r²SCAN+rVV10', 'HSE06 (no dispersion)', 'HSE06+D3', 'HSE06+MBD') if (f in FUN or f == 'RPA') and f != BASE]
    REST = [f for f in ('SCAN+rVV10', 'PBE+MBD', 'optB88-vdW', 'PBE') if f in FUN or f in DEF_TAG]
    ypos = {f: len(REST) + 1.3 + len(TOP) - 1 - i for i, f in enumerate(TOP)} | {f: len(REST) - 1 - i for i, f in enumerate(REST)}
    fig, axes = plt.subplots(2, 6, figsize=(23.4, 13.8))
    for ax, (title, e, unit, unc, trust, why, n, what) in zip(axes.flat, panels):
        head = title.split('\n')[0]
        big, small = next(v for k, v in DESC.items() if head.startswith(k))
        icon(ax.inset_axes([0, 1.585, 0.115, 0.13]), next(v for k, v in ICON.items() if head.startswith(k)))
        ax.text(0.15, 1.59, big, transform=ax.transAxes, fontsize=16, color=INK, fontweight='bold', va='bottom')
        ax.text(0, 1.555, small, transform=ax.transAxes, fontsize=11.5, color=MUTED, va='top', linespacing=1.4)
        sk = next(k for k in SLICE if head.startswith(k))
        n, what = SLICE[sk]
        pct = n / len(rows_all)
        pie = ax.inset_axes([-0.03, 1.04, 0.3, 0.3])
        hit = ORDER.index(SAME.get(sk, sk))
        pie.pie(sizes, startangle=90, counterclock=False, wedgeprops=dict(edgecolor=BG, linewidth=1.2),
                colors=[INK if i == hit else '#f0eeea' if i == len(sizes) - 1 else '#cfccc5' for i in range(len(sizes))])
        ax.text(0.29, 1.19, f'{pct:.0%}', transform=ax.transAxes, fontsize=20, color=INK, fontweight='bold', va='center')
        ax.text(0.55, 1.19, what, transform=ax.transAxes, fontsize=11, color=MUTED, va='center', linespacing=1.25)
        ax.set_ylim(-0.5, max(ypos.values()) + 0.65)
        ax.set_yticks([])
        for s in ('top', 'right', 'left'):
            ax.spines[s].set_visible(False)
        ax.tick_params(axis='y', length=0)
        share = f'In the dataset: {n} structures ({n / len(rows_all):.0%})'
        if e is not None and BASE != 'RPA':                   # same errors, measured from another level of theory
            e = {f: v - e[BASE] for f, v in e.items() if v is not None and f != BASE} | {'RPA': -e[BASE]}
        if e is None:
            ax.set_xlim(-1, 1); ax.set_xticks([])
            ax.text(0, max(ypos.values()) / 2, 'RPA still running', ha='center', va='center', fontsize=15, color=MUTED)
            continue
        ax.axvline(0, color=REF, lw=2)
        if BASE == 'RPA':
            ax.axvspan(-unc, unc, color=REF, alpha=0.08, lw=0)
        else:                                                 # the RPA uncertainty travels with the RPA dot
            ax.plot([e['RPA'] - unc, e['RPA'] + unc], [ypos['RPA']] * 2, color=REF, lw=7, alpha=0.18, solid_capstyle='butt')
        ax.text(0, 1.012, f'RPA ± {unc:g}' if BASE == 'RPA' else '', transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=11.5,
                color=MUTED)
        for f, y in ypos.items():
            ax.axhline(y, color=GRID, lw=1, zorder=0)
            v = e.get(f)
            if v is None:
                continue
            col, mk, face, _ = STYLE.get(f, (REF, 'D', REF, '') if f == 'RPA' else (GGA, 'o', GGA, ''))
            top = f in TOP
            if not top and f.startswith('HSE'):
                col = '#8aa9de'
            ax.plot([0, v], [y, y], color=col, lw=2 if top else 1.5, alpha=0.6)
            ax.plot(v, y, mk, ms=11 if top else 8, color=col, mfc=face, mew=2.2 if top else 1.8)
            ax.annotate(f'{v:+.2f}' if unit == 'eV' else f'{v:+.0f}', (v, y), xytext=(0, 9), textcoords='offset points',
                        ha='center', fontsize=13 if top else 11.5, color=INK if top else MUTED)
        ax.margins(x=0.2)
        ax.set_xlabel(f'error vs RPA ({unit})' if BASE == 'RPA' else f'vs {BASE} ({unit})', fontsize=13, color=MUTED)
        ax.text(0, -0.25, f'RPA reference: {trust}', transform=ax.transAxes, fontsize=13, va='top',
                color=TRUST[trust], fontweight='bold')
    # left of each row of panels: a small table, one line per functional (name, k-point spacing, relabelling time)
    XN, XK, XT = -1.27, -0.5, -0.05
    for ax in axes[:, 0]:
        tr = ax.get_yaxis_transform()
        top, mid = max(ypos.values()) + 0.8, len(REST) - 1 + 0.8
        kw = dict(transform=tr, fontsize=10.5, color=MUTED, fontweight='bold', va='center')
        ax.text(XN, top, 'CANDIDATES', ha='left', **kw)
        ax.text(XK, top, 'k (Å⁻¹)', ha='center', **kw)
        ax.text(XT, top, '◷ TIME', ha='right', **kw)
        ax.text(XN, mid, 'FOR COMPARISON', ha='left', **kw)
        for f, y in ypos.items():
            cand = f in TOP
            kw = dict(transform=tr, fontsize=13, color=INK if cand else MUTED, va='center')
            ax.text(XN, y, f.replace('(no dispersion)', 'alone'), ha='left', fontweight='bold' if cand else 'normal', **kw)
            ax.text(XK, y, SPACING.get(f, ''), ha='center', **kw)
            if f == 'HSE06+MBD':                                  # the MBD term runs on its own, denser mesh
                ax.text(XK, y - 0.4, 'MBD term: 0.2', transform=tr, ha='center', va='center', fontsize=10.5, color=MUTED)
            ax.text(XT, y, COSTLAB.get(f, ''), ha='right', fontweight='bold' if cand else 'normal', **kw)
        ax.plot([XN, XT], [len(REST) + 0.15] * 2, transform=tr, color=GRID, lw=1.5, clip_on=False)
    ax = axes.flat[-1]
    ax.axis('off')
    ax.text(0, 1.0, ('Black line: RPA\nGrey band: RPA uncertainty' if BASE == 'RPA' else f'Black line: {BASE}\nGrey bar: RPA uncertainty') + '\nNo dot: not computed\n\n'
                    'k: k-point spacing (Å⁻¹)\n◷: time for all 6,088\nstructures on 20 nodes\n\n'
                    f'Pie: share of the dataset;\n{sizes[-1] / len(rows_all):.0%} has no reference',
            fontsize=13, color=MUTED, va='top', linespacing=1.5)
    fig.subplots_adjust(left=0.168, right=0.985, top=0.76, bottom=0.115, hspace=1.14, wspace=0.17)
    amo = [err['r²SCAN+rVV10'][k] for k in ref if k.split()[0] in acell]
    hm = sorted(abs(v) for v in err['HSE06+MBD'].values() if v is not None)
    r2w = max(abs(v) for v in err['r²SCAN+rVV10'].values() if v is not None)
    ngood = sum(v <= 50 for v in hm)
    bd = {k: err['r²SCAN+rVV10'][k] - err[BASE][k] for k in ref} if BASE != 'RPA' else {}
    head2 = (f'Measured from {BASE} instead of RPA: r²SCAN+rVV10 lies {min(map(abs, bd.values())):.0f} to {max(map(abs, bd.values())):.0f} meV/atom away'
             if bd else None)
    fig.text(0.012, 0.975, head2 or 'No candidate matches RPA everywhere', fontsize=25, color=INK, fontweight='bold', va='top')
    fig.text(0.012, 0.935, f'Same data as the RPA figure; every value is the difference from {BASE} (meV/atom, eV for the defects). RPA appears as a row, with its uncertainty as a grey bar.' if bd else
             f'HSE06+MBD is within {hm[ngood - 1]:.0f} meV/atom on {ngood} references and {hm[ngood]:.0f} to {hm[-1]:.0f} too high '
                           f'on the low-density and metallic cells.   r²SCAN+rVV10 is never off by more than {r2w:.0f}.   '
                           'Error against RPA@PBE, in meV/atom (eV for the defects).', fontsize=14.5, color=MUTED, va='top')
    # the two defect references carry less weight: faded with a translucent veil, the reasons listed below them
    p0, p1 = axes[1, 3].get_position(), axes[1, 4].get_position()
    fig.patches.append(matplotlib.patches.Rectangle(
        (p0.x0 - 0.008, p0.y0 - 0.33 * p0.height), p1.x1 - p0.x0 + 0.02, 2.04 * p0.height, transform=fig.transFigure,
        facecolor=BG, alpha=0.4, lw=0, zorder=10))
    yb, tick = p0.y0 - 0.38 * p0.height, 0.035 * p0.height                    # bracket under both defect panels
    fig.add_artist(matplotlib.lines.Line2D([p0.x0, p0.x0, p1.x1, p1.x1], [yb + tick, yb, yb, yb + tick], color=MUTED, lw=1.8))
    fig.text((p0.x0 + p1.x1) / 2, yb - 0.03 * p0.height, 'Both defects: reliable RPA reference hardly affordable', fontsize=14,
             color=MUTED, va='top', ha='center', fontweight='bold')
    fig.savefig(F / ('comparison_panels.png' if BASE == 'RPA' else 'comparison_panels_vs_hse06_d3.png'), dpi=170)

# ---- figure: accuracy against cost -----------------------------------------------------------
# HSE06+D3 and HSE06 without dispersion are taken at the HSE06+MBD cost (the hybrid part dominates)
COST = {'r²SCAN+rVV10': r2['d5'], 'HSE06+MBD': hse_h, 'HSE06+D3': hse_h}
fig, ax = plt.subplots(figsize=(11, 6.4))
summary = {}
for n, dx in (('r²SCAN+rVV10', 1), ('HSE06+MBD', 0.88), ('HSE06+D3', 1.14)):
    if n not in FUN:
        continue
    e = np.abs([v for v in err[n].values() if v is not None])
    col, mk, face, _ = STYLE[n]
    x = COST[n] * dx
    ax.plot([x, x], [e.mean(), e.max()], color=col, lw=2, alpha=0.6)
    ax.plot(x, e.max(), '_', ms=16, color=col, mew=2.2)
    ax.plot(x, e.mean(), mk, ms=14, color=col, mfc=face, mew=2.2)
    ax.annotate(f'{n}\nmean {e.mean():.0f}, worst {e.max():.0f}', (x, e.max()), xytext=(0, 12),
                textcoords='offset points', ha='center', fontsize=13, color=INK)
    summary[n] = {'mean_abs': e.mean(), 'max_abs': e.max(), 'n': len(e), 'node_h': COST[n]}
ax.set_xscale('log')
ax.set_xlim(200, 40000)
ax.set_ylim(0, 160)
ax.set_xlabel('epyc96 node-hours for all 6,088 structures')
ax.set_ylabel('|error| vs RPA (meV/atom)')
ax.grid(axis='y', color=GRID)
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig(F / 'accuracy_vs_cost.png', dpi=200)

out = {'rpa_cutoff_shift_meV': shift, 'rpa_ref_meV': {k.replace('\n', ' '): v for k, v in ref.items()},
       'errors_meV': {f: {k.replace('\n', ' '): v for k, v in e.items()} for f, e in err.items()},
       'mbd_shift_meV': mbd, 'accuracy_vs_cost': summary, 'cost_node_h': {'hse06_mbd_d2.5': hse_h, **{f'r2scan_{k}': v for k, v in r2.items()}}}
(R / 'slides_numbers.json').write_text(json.dumps(out, indent=1) + '\n')
print(json.dumps(out, indent=1))
