"""Turn the finished q-points of an interrupted full RPA run into a q-piece for combine_rpa_q.py.

Also used for per-q jobs cancelled mid-way (their JSON is only written at the end). The log prints E_c(q) (unweighted, 3 decimals) per q and cutoff, with the q-vector.
q-point list and weights are copied from another piece of the same cell.
Usage: python q_piece_from_log.py cgap960_k3 cgap960_k3_rpa.txt 0 1 2 3   -> results/rpa_pilot/<cell>_q0-1-2-3.json
"""
import json
import re
import sys
from pathlib import Path

out = Path(__file__).resolve().parents[2] / 'results' / 'rpa_pilot'
name, logname, qs = sys.argv[1], sys.argv[2], [int(q) for q in sys.argv[3:]]
ref = json.loads(next(f for f in sorted(out.glob(f'{name}_q*.json'))).read_text())
log = (out / logname).read_text()
blocks = re.split(r'^# (\d+)  -  ', log, flags=re.M)[1:]
e_q = {}                                                  # matched by q-vector: per-q job logs count from 0
for body in blocks[1::2]:
    e = [float(x) for x in re.findall(r'E_c\(q\) = (-?[\d.]+) eV', body)]
    qv = [float(x) for x in re.search(r'q = \[(.*?)\]', body).group(1).split()]
    match = [q for q in qs if all(abs(a - b) < 1e-3 for a, b in zip(qv, ref['ibzq_all'][q]))]
    if len(e) == len(ref['ecut']) and match:
        e_q[match[0]] = e
for q in qs:
    assert q in e_q, f'q {q} not finished in the log'
res = dict(ref, q_index=qs, q_c=[ref['ibzq_all'][q] for q in qs], E_c_q=[e_q[q] for q in qs],
           source=f'{logname} (log, 3 decimals)')
(out / f"{name}_q{'-'.join(map(str, qs))}.json").write_text(json.dumps(res) + '\n')
print(qs, [e_q[q] for q in qs])
