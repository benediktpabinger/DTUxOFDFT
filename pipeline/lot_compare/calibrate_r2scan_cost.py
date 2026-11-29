"""Calibrate the r2SCAN+rVV10 cost model (N * V * k_irr) on the random sample timed on one epyc96el9 node.

Same 29 structures as calibrate_cost_sample.py (HSE06+libMBD), run with r2SCAN+rVV10 at density 5, sigma 0.1.
The geometric mean of wall time / model scales the model sum over all 6,088 structures at densities 2.5 and 5.
Usage: python calibrate_r2scan_cost.py data/cgap20u/train_GAP20_optB88vdW.xyz.gz -> results/lot_compare/cost_r2scan.json
"""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = HERE.parents[1] / 'results' / 'lot_compare'
txt = (HERE / 'estimate_relabel_cost.py').read_text()
src = txt.split('# ---- calibration')[0] + txt.split('# ---- dataset')[1].split('\n', 1)[1].split('def total')[0]
g = {'__file__': str(HERE / 'estimate_relabel_cost.py')}
exec(src, g)   # reads the dataset (sys.argv[1]) into S, defines mesh and kirr
S, mesh, kirr = g['S'], g['mesh'], g['kirr']
model = lambda n, cell, frac, d: n * abs(np.linalg.det(cell)) * kirr(mesh(cell, frac, d))

rows = []
for grp in ('small', 'mid', 'large'):
    for x in json.loads((R / 'cost_sample.json').read_text())[grp]:
        c = x['cell']
        n, cell, frac, _ = S[int(c[4:])]
        d = json.loads((R / f'{c}_r2scan_rvv10_d5_s0.1.json').read_text())
        assert n == d['natoms'] and tuple(mesh(cell, frac, 5)) == tuple(d['kpts']), c
        rows.append({'cell': c, 'group': grp, 'natoms': n, 'kpts': d['kpts'], 'node_h': d['wall_s'] / 3600,
                     'model': model(n, cell, frac, 5)})
r = np.array([x['node_h'] / x['model'] for x in rows])
C = float(np.exp(np.log(r).mean()))
out = {'C_node_h_per_unit': C, 'ratio_min_over_C': float(r.min() / C), 'ratio_max_over_C': float(r.max() / C),
       'sample_node_h': float(sum(x['node_h'] for x in rows)), 'n_sample': len(rows),
       'dataset_epyc96_node_h': {f'd{d}': C * float(sum(model(n, cell, frac, d) for n, cell, frac, _ in S))
                                 for d in (2.5, 5)},
       'rows': rows}
(R / 'cost_r2scan.json').write_text(json.dumps(out, indent=1) + '\n')
print({k: v for k, v in out.items() if k != 'rows'})
