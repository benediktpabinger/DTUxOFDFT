"""Per-structure evidence that the RPA references can be trusted: k-mesh, cutoff, code cross-check, gap.

For each reference the compared quantity Q is the one the functionals are judged on (meV/atom above
diamond, diamond - graphite, or defect formation energy in eV). Reported per structure:
  k_step      change of Q over the last k-mesh step that was run
  extrap      Q extrapolated minus Q at the highest response cutoff (how far the extrapolation reaches)
  window      Q from the upper fit window minus the lower one (cutoff-fit sensitivity), where measured
  pbe_check   PBE Q in GPAW (the RPA ground state) minus PBE Q in VASP (the candidates' code)
  gap         PBE gap of the RPA ground state (from the GPAW log)
Usage: python rpa_trust_table.py -> results/rpa_pilot/trust_table.json
"""
import json
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
P, R = ROOT / 'results' / 'rpa_pilot', ROOT / 'results' / 'lot_compare'
Rp = lambda f: json.loads((P / f'{f}.json').read_text())
V = lambda f: json.loads((R / f'{f}.json').read_text())
census = {r['cell']: r for r in json.loads((R / 'census.json').read_text())['rows']}


def ec(d, lo, hi):
    e, c = np.array(d['ecut']), np.array(d['E_c_rpa'])
    m = (e >= lo) & (e <= hi)
    return np.linalg.lstsq(np.vstack([np.ones(m.sum()), e[m] ** -1.5]).T, c[m], rcond=None)[0][0]


def e_raw(d, cut):
    return d['E_hf'] + d['E_c_rpa'][list(d['ecut']).index(cut)]


tot = lambda d, lo, hi: d['E_hf'] + ec(d, lo, hi)


def gap(run):
    t = (P / f'{run}_pbe.txt').read_text()
    m = re.findall(r'^(No gap|Gap: +[\d.]+ eV)', t, re.M) or re.findall(r'^(Direct gap: +[\d.]+ eV)', t, re.M)
    return m[-1] if m else None


D, G, D64 = Rp('diamond2_k10'), Rp('graphite_d3.355'), Rp('diamond64')
rel = lambda d, f: 1000 * (f(d) / d['natoms'] - f(D) / 2)
rows = []

# diamond - graphite (meV/atom); k check: graphite 8x8x6 -> 12x12x9 at 200-350 eV
dg = lambda f: 1000 * (f(D) / 2 - f(G) / 4)
g8, g12 = Rp('graphite'), Rp('graphite_k12')
rows.append({'name': 'Diamond − graphite', 'atoms': '2 / 4', 'kpts': '10³ / 8×8×6', 'k_runs': 'graphite 12×12×9',
             'k_step': 1000 * (tot(g8, 250, 350) / 4 - tot(g12, 250, 350) / 4),
             'cutoffs': '200–450', 'fit': '300–450',
             'value': dg(lambda d: tot(d, 300, 450)),
             'extrap': dg(lambda d: tot(d, 300, 450)) - dg(lambda d: e_raw(d, 450)),
             'window': dg(lambda d: tot(d, 350, 450)) - dg(lambda d: tot(d, 300, 400)),
             'pbe_check': 1000 * ((D['E_pbe'] / 2 - G['E_pbe'] / 4)
                                  - (V('diamond2_pbe_d5')['energy'] / 2 - V('graphite_pbe_d5')['energy'] / 4)),
             'gap': f"{gap('diamond2_k10')} / semimetal", 'unit': 'meV/atom'})

# amorphous and RSS cells, meV/atom above diamond
shift = rel(Rp('cgap1750_k3_e400'), lambda d: tot(d, 300, 400)) - rel(Rp('cgap1750_k3_e400'), lambda d: tot(d, 200, 300))
CELLS = [('cgap1383', 'cgap1383_k10', 'cgap1383_k8', (300, 400), 400, 'RSS crystal'),
         ('cgap1750', 'cgap1750_k4', 'cgap1750_k3_e400', (200, 300), 300, 'dense a-C'),
         ('cgap960', 'cgap960_k3', None, (200, 300), 300, 'a-C'),
         ('cgap1050', 'cgap1050_k3', None, (200, 300), 300, 'a-C'),
         ('cgap1351', 'cgap1351_k3', None, (200, 300), 300, 'a-C'),
         ('cgap460', 'cgap460_k3', 'cgap460_k2', (200, 300), 300, 'low-density a-C')]
for c, run, prev, (lo, hi), top, label in CELLS:
    r = {'name': f'{c} {label}', 'atoms': census[c]['natoms'], 'rho': census[c]['rho'],
         'two_fold': census[c]['f2'], 'cutoffs': f'200–{top}', 'fit': f'{lo}–{hi}', 'unit': 'meV/atom',
         'gap': gap(run) if (P / f'{run}_pbe.txt').exists() else None}
    if (P / f'{run}.json').exists():
        d = Rp(run)
        r['kpts'] = '×'.join(map(str, d['kpts'])) if len(set(d['kpts'])) > 1 else f"{d['kpts'][0]}³"
        r['value'] = rel(d, lambda x: tot(x, lo, hi))
        r['extrap'] = r['value'] - rel(d, lambda x: e_raw(x, top))
        r['pbe_check'] = 1000 * (d['E_pbe'] / d['natoms'] - D['E_pbe'] / 2) - 1000 * (
            V(f'{c}_pbe_d5_s0.1')['energy_per_atom'] - V('diamond2_pbe_d5')['energy_per_atom'])
        if prev:
            r['k_runs'] = f"{Rp(prev)['kpts'][0]}³"
            r['k_step'] = r['value'] - rel(Rp(prev), lambda x: tot(x, lo, hi))
        if c == 'cgap1383':
            r['window'] = r['value'] - rel(d, lambda x: tot(x, 200, 300))
        elif c == 'cgap1750':
            r['window'] = shift
        if lo == 200:
            r['value_shifted'] = r['value'] + shift
    rows.append(r)

# defects (eV), triplet, 64-atom cells at 2x2x2; reference diamond64
for name, cell, n in (('Vacancy, triplet', 'vacancy63s', 63), ('Split interstitial, triplet', 'split65s', 65)):
    d = Rp(cell)
    ef = lambda f: f(d) - n / 64 * f(D64)
    rows.append({'name': name, 'atoms': n, 'kpts': '2³', 'cutoffs': '150–200', 'fit': '150–200 (2 points)',
                 'value': ef(lambda x: tot(x, 150, 200)),
                 'extrap': ef(lambda x: tot(x, 150, 200)) - ef(lambda x: e_raw(x, 200)),
                 'pbe_check': ef(lambda x: x['E_pbe']) - (V(f'{cell}_pbe')['energy'] - n / 64 * V('diamond64_pbe')['energy']),
                 'gap': gap(cell), 'unit': 'eV'})

out = {'cutoff_shift_meV': shift, 'rows': rows}
(P / 'trust_table.json').write_text(json.dumps(out, indent=1) + '\n')
for r in rows:
    print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items()})
