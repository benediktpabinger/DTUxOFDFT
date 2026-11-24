"""Cluster time to relabel C-GAP-20U, from scaling laws fitted to our own test runs (results/lot_compare/cgap*.json).

Fitted per method (wall time on one 24-core xeon24 node, single point, spin-paired; scatter of our runs about each fit is stored):
  HSE06 part      t = A * (N/100)^2 * (V/1000 A^3) * k_irr * q_irr * (2 if not Gamma-only)
                  (exchange cost: band pairs x FFT grid x k-points x q-points; complex orbitals cost twice)
  MBD force step  interpolated between measured sizes (see mbd_force), times k_irr^0.8
  r2SCAN+rVV10    t = C * N * V * k_irr
k-meshes with the run script's rule: N_i = ceil(density * |b_i|), one point along vacuum directions
(empty slab > 4.5 A); k_irr ~ ceil(nk/2) (time reversal; symmetry ignored, so an upper estimate).
Usage: python estimate_relabel_cost.py data/cgap20u/train_GAP20_optB88vdW.xyz.gz
       -> results/lot_compare/relabel_cost.json
"""
import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / 'results' / 'lot_compare'


def mesh(cell, frac, d):
    b = np.linalg.norm(2 * np.pi * np.linalg.inv(cell).T, axis=1)
    gaps = [np.diff(np.append(np.sort(frac[:, i] % 1), np.sort(frac[:, i] % 1)[0] + 1)).max() * 2 * np.pi / b[i]
            for i in range(3)]
    return tuple(1 if g > 4.5 else max(1, int(np.ceil(bi * d - 0.01))) for bi, g in zip(b, gaps))


def kirr(k):
    n = int(np.prod(k))
    return 1 if n == 1 else -(-n // 2)


def hse_x(n, V, k, nkred=1):
    q = tuple(max(1, ki // nkred) for ki in k)
    return (n / 100) ** 2 * (V / 1000) * kirr(k) * kirr(q) * (1 if np.prod(k) == 1 else 2)


# ---- calibration on our runs -------------------------------------------------------------------
runs = [json.loads(f.read_text()) for f in RES.glob('cgap[0-9]*.json')]


def forvdw_h(d):
    f = ROOT / 'data' / 'vasp' / d['cell'] / d['tag'] / 'OUTCAR'
    m = re.findall(r'FORVDW:.*real time\s+([\d.]+)', f.read_text(errors='ignore')) if f.exists() else []
    return float(m[-1]) / 3600 if m else 0.0


hse = [(d, hse_x(d['natoms'], d['volume'], d['kpts'], d['incar'].get('nkredx', 1) if 'nk' in d['tag'] else 1))
       for d in runs if d['xc'] == 'hse06_mbd']
ratios = np.array([(d['wall_s'] / 3600 - forvdw_h(d)) / x for d, x in hse])
A = float(np.exp(np.log(ratios).mean()))
# MBD force step at Gamma: 60 atoms 44 s, 154 atoms 1140 s, 216/217 atoms 15400-15800 s, i.e. far steeper than
# any single power law; interpolated in log-log between measured sizes, times k_irr^0.8 (64-217 atoms: 8 -> 36
# k-points costs 3.6-4x). Above 216 atoms extrapolated with N^4, which is a lower bound (the last measured
# interval rises as N^7.7).
MBD_N = np.array([8, 18, 36, 60, 154, 216.5])
MBD_T = np.array([11 / 36 ** 0.8, 6 / 8 ** 0.8, 12 / 3 ** 0.8, 44, 1140, 15600]) / 3600


def mbd_force(n, k):
    t = np.exp(np.interp(np.log(n), np.log(MBD_N), np.log(MBD_T)))
    if n > MBD_N[-1]:
        t = MBD_T[-1] * (n / MBD_N[-1]) ** 4
    return t * kirr(k) ** 0.8


# semilocal cost ~ bands x plane waves x k-points ~ N * V * k_irr; prefactor = geometric mean over our r2SCAN runs
r2 = [d for d in runs if d['xc'] == 'r2scan_rvv10' and 'spin' not in d['tag']]
r2r = np.array([d['wall_s'] / 3600 / (d['natoms'] * d['volume'] * kirr(d['kpts'])) for d in r2])
C = float(np.exp(np.log(r2r).mean()))

# ---- dataset -----------------------------------------------------------------------------------
L = gzip.open(sys.argv[1], 'rt').read().split('\n')
S, i = [], 0
while i < len(L) and L[i].strip():
    n, h = int(L[i]), L[i + 1]
    cell = np.array(re.search(r'Lattice="([^"]+)"', h).group(1).split(), float).reshape(3, 3)
    pos = np.array([l.split()[1:4] for l in L[i + 2:i + 2 + n]], float)
    S.append((n, cell, pos @ np.linalg.inv(cell), re.search(r'config_type=(\S+)', h).group(1)))
    i += n + 2


def total(fn):
    return float(sum(fn(n, cell, frac) for n, cell, frac, _ in S))


def hse_coarse(n, cell, frac, fine_below=None, nkred=1):
    V = abs(np.linalg.det(cell))
    k = mesh(cell, frac, 1.7)
    if fine_below and n <= fine_below:           # small cells on the doubled mesh, full exchange mesh
        k = tuple(ki * 2 if ki > 1 or mesh(cell, frac, 3.4)[j] > 1 else 1 for j, ki in enumerate(k))
    return A * hse_x(n, V, k, nkred if fine_below and n <= fine_below else 1)


out = {
    'calibration': {
        'hse_A_node_h': A, 'hse_ratio_range': [float(ratios.min()), float(ratios.max())], 'hse_n_runs': len(ratios),
        'r2scan_C': C, 'r2scan_ratio_range': [float(r2r.min() / C), float(r2r.max() / C)], 'r2scan_n_runs': len(r2),
        'mbd_force_h_at_644_gamma_lower_bound': float(mbd_force(644, (1, 1, 1))),
    },
    'n_structures': len(S),
    'node_h': {
        'hse06_coarse_no_mbd_force': total(lambda n, c, f: hse_coarse(n, c, f)),
        'hse06_coarse_small_cells_doubled_no_mbd_force': total(lambda n, c, f: hse_coarse(n, c, f, fine_below=36)),
        'hse06_coarse_small_cells_doubled_nkred2_no_mbd_force': total(lambda n, c, f: hse_coarse(n, c, f, 36, 2)),
        'mbd_force_vasp_coarse': total(lambda n, c, f: mbd_force(n, mesh(c, f, 1.7))),
        'r2scan_rvv10_density5': total(lambda n, c, f: C * n * abs(np.linalg.det(c)) * kirr(mesh(c, f, 5.0))),
        'r2scan_rvv10_density3.4': total(lambda n, c, f: C * n * abs(np.linalg.det(c)) * kirr(mesh(c, f, 3.4))),
    },
}
by_size = {}
for lo, hi in ((0, 64), (65, 216), (217, 1000)):
    sel = [(n, c, f) for n, c, f, _ in S if lo <= n <= hi]
    by_size[f'{lo}-{hi}'] = {'n': len(sel),
                             'hse06_coarse': float(sum(hse_coarse(n, c, f) for n, c, f in sel)),
                             'mbd_force_vasp_coarse': float(sum(mbd_force(n, mesh(c, f, 1.7)) for n, c, f in sel)),
                             'r2scan_rvv10_density5': float(sum(C * n * abs(np.linalg.det(c)) * kirr(mesh(c, f, 5.0)) for n, c, f in sel))}
out['by_size'] = by_size
(RES / 'relabel_cost.json').write_text(json.dumps(out, indent=2) + '\n')
print(json.dumps(out, indent=2))
