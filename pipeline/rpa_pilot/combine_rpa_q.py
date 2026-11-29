"""Add up the per-q pieces of rpa_one_q.py into the result file the full RPA stage would have written.

E_c(ecut) = sum_q w_q E_c(q); every irreducible q-point must be present exactly once. E_hf and E_pbe come
from <cell>_gs.json (EXX cached by the RPA stage), the extrapolation is the same as in cell_rpa.py.
Usage: python combine_rpa_q.py cgap1351_k3   -> results/rpa_pilot/<cell>.json
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'pipeline'))
from cells import build                                   # noqa: E402

out = ROOT / 'results' / 'rpa_pilot'
name = sys.argv[1]
parts = [json.loads(f.read_text()) for f in sorted(out.glob(f'{name}_q*.json'))]
ecut, w, ibzq = parts[0]['ecut'], np.array(parts[0]['weight_q_all']), parts[0]['ibzq_all']
e_q = {}
for p in parts:
    assert p['ecut'] == ecut and p['ibzq_all'] == ibzq
    for i, e in zip(p['q_index'], p['E_c_q']):
        assert i not in e_q, f'q {i} twice'
        e_q[i] = np.array(e)
missing = sorted(set(range(len(w))) - set(e_q))
assert not missing, f'missing q-points {missing}'
assert abs(w.sum() - 1) < 1e-8, w.sum()
e_c = sum(w[i] * e_q[i] for i in range(len(w)))

x = np.asarray(ecut[-3:], float) ** -1.5                 # E_c = E_inf + A ecut^-3/2
a, e_inf = np.polyfit(x, e_c[-3:], 1)
gs = json.loads((out / f'{name}_gs.json').read_text())
n = gs['natoms']
res = {'cell': name, 'natoms': n, 'kpts': list(build(name)[1]), 'ecut': ecut, 'nbands': gs['nbands'],
       'spinpol': gs.get('spinpol', False), 'magmom': gs.get('magmom', 0.0),
       'E_pbe': gs['E_pbe'], 'E_hf': gs['E_hf'], 'E_c_rpa': e_c.tolist(),
       'E_c_rpa_extrap': float(e_inf), 'E_rpa_total': float(gs['E_hf'] + e_inf),
       'E_pbe_per_atom': gs['E_pbe'] / n, 'E_rpa_total_per_atom': float(gs['E_hf'] + e_inf) / n,
       'combined_from_q': [f.name for f in sorted(out.glob(f'{name}_q*.json'))]}
(out / f'{name}.json').write_text(json.dumps(res, indent=2) + '\n')
print(json.dumps(res, indent=2))
