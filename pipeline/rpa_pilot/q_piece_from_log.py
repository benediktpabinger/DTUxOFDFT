"""Turn the finished q-points of an interrupted full RPA run into a q-piece for combine_rpa_q.py.

The full run's log prints E_c(q) (unweighted, 3 decimals) per q and cutoff, in irreducible-q order.
q-point list and weights are copied from another piece of the same cell.
Usage: python q_piece_from_log.py cgap960_k3 0 1 2 3   -> results/rpa_pilot/<cell>_q0-1-2-3.json
"""
import json
import re
import sys
from pathlib import Path

out = Path(__file__).resolve().parents[2] / 'results' / 'rpa_pilot'
name, qs = sys.argv[1], [int(q) for q in sys.argv[2:]]
ref = json.loads(next(f for f in sorted(out.glob(f'{name}_q*.json'))).read_text())
log = (out / f'{name}_rpa.txt').read_text()
blocks = re.split(r'^# (\d+)  -  ', log, flags=re.M)[1:]
e_q, q_c = {}, {}
for i, body in zip(blocks[::2], blocks[1::2]):
    e = [float(x) for x in re.findall(r'E_c\(q\) = (-?[\d.]+) eV', body)]
    if len(e) == len(ref['ecut']):
        e_q[int(i)] = e
        q_c[int(i)] = [float(x) for x in re.search(r'q = \[(.*?)\]', body).group(1).split()]
for q in qs:
    assert q in e_q, f'q {q} not finished in the log'
    assert all(abs(a - b) < 1e-3 for a, b in zip(q_c[q], ref['ibzq_all'][q])), q
res = dict(ref, q_index=qs, q_c=[ref['ibzq_all'][q] for q in qs], E_c_q=[e_q[q] for q in qs],
           source=f'{name}_rpa.txt (full run, 3 decimals)')
(out / f"{name}_q{'-'.join(map(str, qs))}.json").write_text(json.dumps(res) + '\n')
print(qs, [e_q[q] for q in qs])
