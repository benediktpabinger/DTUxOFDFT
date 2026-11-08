"""Collect the pilot observables for every level of theory into results/lot_compare/summary.csv.

Observables (eV): vacancy and split-interstitial formation energies in the 64-atom cell,
graphite exfoliation energy per atom (d = 10 A minus d = 3.355 A), diamond-graphite energy
difference per atom. RPA rows come from results/rpa_pilot (EXX + extrapolated RPA correlation,
with the same cutoff points for every cell entering an observable); the other rows from the
VASP single points in results/lot_compare. Missing inputs leave a blank cell.
"""
import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RPA, LOT = ROOT / 'results' / 'rpa_pilot', ROOT / 'results' / 'lot_compare'
XCS = ['pbe', 'optb88_vdw', 'pbe_mbd', 'pbe_mbdnl', 'scan_rvv10', 'r2scan_rvv10', 'hse06_mbd']


def load(path):
    return json.loads(path.read_text()) if path.exists() else None


def rpa_energy(rec, ecuts):
    """EXX + RPA correlation extrapolated as E_inf + A ecut^-3/2 over the given cutoff points."""
    if rec is None or any(e not in rec['ecut'] for e in ecuts):
        return None
    idx = [rec['ecut'].index(e) for e in ecuts]
    x = np.asarray(ecuts, float) ** -1.5
    e_inf = np.polyfit(x, np.asarray(rec['E_c_rpa'])[idx], 1)[1]
    return rec['E_hf'] + e_inf


def observables(E):
    """E: dict cell -> total energy (or None). Returns the four observables."""
    def have(*cells):
        return all(E.get(c) is not None for c in cells)
    row = {}
    if have('diamond64', 'vacancy63'):
        row['E_f_vacancy'] = E['vacancy63'] - 63 / 64 * E['diamond64']
    if have('diamond64', 'split65'):
        row['E_f_split'] = E['split65'] - 65 / 64 * E['diamond64']
    if have('graphite', 'graphite_d10'):
        row['exfoliation_per_atom'] = (E['graphite_d10'] - E['graphite']) / 4
    if have('graphite', 'diamond2'):
        row['diamond_minus_graphite_per_atom'] = E['diamond2'] / 2 - E['graphite'] / 4
    return row


rows = []
# --- RPA (gold standard); defect cells spin-paired ('') and triplet ('s')
r = {c: load(RPA / f'{c}.json') for c in ['diamond64', 'vacancy63', 'split65', 'vacancy63s', 'split65s',
                                           'graphite', 'graphite_d10']}
r['diamond2'] = load(RPA / 'diamond_k10.json')
if r['diamond2'] is not None:                              # 2-atom record stores per-atom E_hf
    r['diamond2'] = dict(r['diamond2'], E_hf=2 * r['diamond2']['E_hf_per_atom'],
                         E_c_rpa=[2 * e for e in r['diamond2']['E_c_rpa_per_atom']])
for suffix, label in [('', 'spin-paired defects'), ('s', 'triplet defects')]:
    E = {'diamond64': rpa_energy(r['diamond64'], [150, 200])}
    E.update({c: rpa_energy(r[c + suffix], [150, 200]) for c in ['vacancy63', 'split65']})
    E.update({c: rpa_energy(r[c], [200, 250, 300, 350]) for c in ['graphite', 'graphite_d10', 'diamond2']})
    rows.append(dict(lot=f'rpa@pbe ({label})', **observables(E)))
E = {c: (r[c]['E_pbe'] if r[c] else None) for c in ['diamond64', 'vacancy63', 'split65', 'graphite', 'graphite_d10']}
E['diamond2'] = 2 * r['diamond2']['E_pbe_per_atom'] if r['diamond2'] else None
rows.append(dict(lot='pbe (gpaw, spin-paired)', **observables(E)))

# --- VASP candidate functionals, spin-paired and triplet defect cells
for xc in XCS:
    for suffix, label in [('', 'spin-paired'), ('s', 'triplet')]:
        E = {}
        for c in ['diamond64', 'vacancy63', 'split65', 'graphite', 'graphite_d10', 'diamond2']:
            cell = c + suffix if c in ('vacancy63', 'split65') else c
            rec = load(LOT / f'{cell}_{xc}.json')
            E[c] = rec['energy'] if rec else None
        rows.append(dict(lot=f'{xc} ({label})', **observables(E)))

# --- finite-size correction at PBE: E_f(216-cell) - E_f(64-cell)
fs = {c: load(LOT / f'{c}_pbe.json') for c in ['diamond216', 'vacancy215', 'split217', 'diamond64', 'vacancy63', 'split65']}
if all(fs.values()):
    e = {c: fs[c]['energy'] for c in fs}
    rows.append(dict(lot='pbe finite-size 216 minus 64',
                     E_f_vacancy=(e['vacancy215'] - 215 / 216 * e['diamond216']) - (e['vacancy63'] - 63 / 64 * e['diamond64']),
                     E_f_split=(e['split217'] - 217 / 216 * e['diamond216']) - (e['split65'] - 65 / 64 * e['diamond64'])))

cols = ['lot', 'E_f_vacancy', 'E_f_split', 'exfoliation_per_atom', 'diamond_minus_graphite_per_atom']
with open(LOT / 'summary.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    for row in rows:
        w.writerow({k: (f'{v:.4f}' if isinstance(v, float) else v) for k, v in row.items() if k in cols})
print(f'{"LOT":30s} {"E_f(vac)":>9s} {"E_f(split)":>11s} {"exfol/at":>9s} {"dia-gra/at":>11s}')
for row in rows:
    print(f'{row["lot"]:30s} ' + ' '.join(f'{row.get(k, float("nan")):{w}.3f}' for k, w in
                                        zip(cols[1:], (9, 11, 9, 11))))
