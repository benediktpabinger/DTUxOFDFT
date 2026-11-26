"""Calibrate the HSE06 cost model (estimate_relabel_cost.hse_x) on the random sample timed with HSE06+libMBD.

Wall time (one 96-core epyc96el9 node, pre-PBE included) / model units for the 29 sampled structures at density 1.7;
the geometric mean of that ratio scales the model sum over all 6,088 structures at densities 1.7, 2.5 and 3.4,
with and without NKRED=2. Also stores the PBE coarse-mesh error (density 1.7 vs 5) of each sampled structure.
Usage: python calibrate_cost_sample.py data/cgap20u/train_GAP20_optB88vdW.xyz.gz -> results/lot_compare/cost_calibration.json
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = HERE.parents[1] / 'results' / 'lot_compare'
src = (HERE / 'estimate_relabel_cost.py').read_text().split('out = {')[0]
g = {'__file__': str(HERE / 'estimate_relabel_cost.py')}
exec(src, g)   # reads the dataset (sys.argv[1]) into S, defines mesh and hse_x
S, mesh, hse_x = g['S'], g['mesh'], g['hse_x']

rows = []
for grp in ('small', 'mid', 'large'):
    for x in json.loads((R / 'cost_sample.json').read_text())[grp]:
        c = x['cell']
        n, cell, frac, _ = S[int(c[4:])]
        d = json.loads((R / f'{c}_hse06_libmbd_d1.7_s0.1_mk5_ms0.json').read_text())
        assert n == d['natoms'] and tuple(mesh(cell, frac, 1.7)) == tuple(d['kpts']), c
        e = {k: json.loads((R / f'{c}_pbe_d{k}_s0.1.json').read_text())['energy_per_atom'] for k in ('1.7', '5')}
        rows.append({'cell': c, 'group': grp, 'config_type': x['config_type'], 'natoms': n, 'kpts': d['kpts'],
                     'node_h': (d['wall_s'] + d.get('prepbe_wall_s', 0)) / 3600,
                     'model': hse_x(n, abs(np.linalg.det(cell)), mesh(cell, frac, 1.7)),
                     'pbe_d1.7_err_meV': 1000 * (e['1.7'] - e['5'])})
ratio = np.array([r['node_h'] / r['model'] for r in rows])
A = float(np.exp(np.log(ratio).mean()))
total = {}
for dens in (1.7, 2.5, 3.4):
    for nk in (1, 2):
        t = 0
        for n, cell, frac, _ in S:
            k = mesh(cell, frac, dens)
            t += hse_x(n, abs(np.linalg.det(cell)), k, nk if all(ki % nk == 0 or ki == 1 for ki in k) else 1)
        total[f'd{dens}_nkred{nk}'] = A * t
out = {'A_node_h_per_unit': A, 'ratio_min_over_A': float(ratio.min() / A), 'ratio_max_over_A': float(ratio.max() / A),
       'sample_node_h': sum(r['node_h'] for r in rows), 'dataset_epyc96_node_h': total, 'rows': rows}
(R / 'cost_calibration.json').write_text(json.dumps(out, indent=2) + '\n')
print(json.dumps({k: v for k, v in out.items() if k != 'rows'}, indent=1))
