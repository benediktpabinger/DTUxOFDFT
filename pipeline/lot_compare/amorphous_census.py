"""Density and coordination of every C-GAP-20U structure, to see how common cgap460-like (low-density, two-fold) cells are.

Coordination: neighbours within 1.85 A. Per structure: density (g/cm3, periodic cells only), fraction of
two-, three- and four-fold atoms. Also lists 27/64-atom amorphous cells as RPA candidates.
Usage: python amorphous_census.py data/cgap20u/train_GAP20_optB88vdW.xyz.gz -> results/lot_compare/census.json
"""
import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.neighborlist import neighbor_list

R = Path(__file__).resolve().parents[2] / 'results' / 'lot_compare'
L = gzip.open(sys.argv[1], 'rt').read().split('\n')
rows, i = [], 0
while i < len(L) and L[i].strip():
    n, h = int(L[i]), L[i + 1]
    cell = np.array(re.search(r'Lattice="([^"]+)"', h).group(1).split(), float).reshape(3, 3)
    pos = np.array([l.split()[1:4] for l in L[i + 2:i + 2 + n]], float)
    a = Atoms('C' * n, positions=pos, cell=cell, pbc=True)
    cn = np.bincount(neighbor_list('i', a, 1.85), minlength=n)
    rows.append({'cell': f'cgap{len(rows)}', 'config_type': re.search(r'config_type=(\S+)', h).group(1), 'natoms': n,
                 'rho': 12.011 * n / a.get_volume() * 1.6605,
                 'f2': float((cn <= 2).mean()), 'f3': float((cn == 3).mean()), 'f4': float((cn >= 4).mean())})
    i += n + 2

out = {'n': len(rows), 'rows': rows}
am = [r for r in rows if r['config_type'] == 'Amorphous_Bulk']
rho = np.array([r['rho'] for r in am])
f2 = np.array([r['f2'] for r in am])
out['amorphous'] = {'n': len(am), 'rho_hist': np.histogram(rho, bins=[0, 1.5, 2.0, 2.5, 3.0, 3.5, 9])[0].tolist(),
                    'rho_bins': [0, 1.5, 2.0, 2.5, 3.0, 3.5, 9],
                    'n_f2_ge_0.2': int((f2 >= 0.2).sum()), 'n_f2_ge_0.3': int((f2 >= 0.3).sum())}
f2all = np.array([r['f2'] for r in rows])
out['all'] = {'n_f2_ge_0.2': int((f2all >= 0.2).sum()), 'n_f2_ge_0.3': int((f2all >= 0.3).sum()),
              'by_type_f2_ge_0.2': {t: int(sum(1 for r in rows if r['config_type'] == t and r['f2'] >= 0.2))
                                    for t in sorted({r['config_type'] for r in rows})}}
(R / 'census.json').write_text(json.dumps(out, indent=1) + '\n')
print(json.dumps({k: v for k, v in out.items() if k != 'rows'}, indent=1))
for r in sorted([r for r in am if r['natoms'] == 27], key=lambda r: r['rho'])[::40]:
    print(r)
