"""Summary table of the eleven C-GAP-20U test structures (results/lot_compare/cgap*.json).

Per structure: agreement of optB88-vdW (density 5) with the dataset labels, k-mesh error of PBE at
density 1.7 against density 5, error of the composite HSE06+MBD scheme
HSE(1.7) + PBE+MBD(1.7 doubled) - PBE+MBD(1.7) against direct HSE06+MBD on the doubled mesh
(full exchange mesh where available, else NKRED=2), wall times on one 24-core node, time of the
MBD force step, and the energy gained by letting spins polarise (PBE, density 5).
Usage: python cgap_test_table.py  ->  results/lot_compare/cgap_test_summary.csv
"""
import csv
import json
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / 'results' / 'lot_compare'
R = {}
for f in RES.glob('cgap*.json'):
    if f.name.startswith('cgap_'):
        continue
    d = json.loads(f.read_text())
    R[(d['cell'], d['tag'])] = d


def get(c, t):
    return R.get((c, t + '_s0.1'))


def epa(d):                                      # meV/atom
    return d['energy'] / d['natoms'] * 1000


def frmse(a, b):
    return float(np.sqrt(((np.array(a) - np.array(b)) ** 2).mean()))


def forvdw_h(c, t):
    f = ROOT / 'data' / 'vasp' / c / (t + '_s0.1') / 'OUTCAR'
    if not f.exists():
        return None
    m = re.findall(r'FORVDW:.*real time\s+([\d.]+)', f.read_text(errors='ignore'))
    return float(m[-1]) / 3600 if m else None


rows = []
for c in sorted({c for c, _ in R}, key=lambda c: next(d['natoms'] for (cc, _), d in R.items() if cc == c)):
    any_ = next(d for (cc, _), d in R.items() if cc == c)
    r = {'cell': c, 'natoms': any_['natoms'], 'type': any_['config_type']}
    o5 = get(c, 'optb88_vdw_d5')
    if o5:
        r['optb88_vs_label_meV_atom'] = (o5['energy'] - o5['ref_energy']) / o5['natoms'] * 1000
        r['optb88_vs_label_F_rmse'] = frmse(o5['forces'], o5['ref_forces'])
    p1, p5 = get(c, 'pbe_d1.7'), get(c, 'pbe_d5')
    if p1 and p5:
        r['pbe_k_error_1.7_meV_atom'] = epa(p1) - epa(p5)
        r['pbe_k_error_1.7_F_rmse'] = frmse(p1['forces'], p5['forces'])
    h1, m1, m2 = get(c, 'hse06_mbd_d1.7'), get(c, 'pbe_mbd_d1.7'), get(c, 'pbe_mbd_d1.7_k2')
    ref, how = get(c, 'hse06_mbd_d1.7_k2'), 'full'
    if ref is None:
        ref, how = get(c, 'hse06_mbd_d1.7_k2_nk2'), 'nkred2'
    if h1 and m1 and m2 and ref:
        r['composite_error_meV_atom'] = epa(h1) + epa(m2) - epa(m1) - epa(ref)
        r['composite_F_rmse'] = frmse(np.array(h1['forces']) + m2['forces'] - np.array(m1['forces']), ref['forces'])
        r['composite_reference'] = how
        r['hse_k_shift_meV_atom'] = epa(ref) - epa(h1)
    if h1:
        r['hse_1.7_h'] = h1['wall_s'] / 3600
        r['hse_1.7_mbd_force_h'] = forvdw_h(c, 'hse06_mbd_d1.7')
    if ref:
        r['hse_dense_h'] = ref['wall_s'] / 3600
    if p1:
        r['pbe_1.7_h'] = p1['wall_s'] / 3600
    s5 = R.get((c, 'pbe_d5_s0.1_spin'))
    if s5 and p5:
        r['spin_moment_muB'] = s5['magmom']
        r['spin_gain_eV_cell'] = s5['energy'] - p5['energy']
        r['spin_gain_meV_atom'] = (s5['energy'] - p5['energy']) / s5['natoms'] * 1000
    rows.append(r)

keys = list(dict.fromkeys(k for r in rows for k in r))
with open(RES / 'cgap_test_summary.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, keys)
    w.writeheader()
    for r in rows:
        w.writerow({k: (f'{v:.4g}' if isinstance(v, float) else v) for k, v in r.items()})
for r in rows:
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
