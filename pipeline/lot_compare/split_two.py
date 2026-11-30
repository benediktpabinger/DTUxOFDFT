"""Split C-GAP-20U into two halves of equal estimated compute time.

Cost models as in estimate_relabel_cost.py (relative units, prefactors drop out):
  semilocal (r2SCAN+rVV10, 0.2 per Angstrom)   N * V * k_irr
  hybrid    (HSE06, 0.4 per Angstrom)          N^2 * V * k_irr * q_irr * (2 if not Gamma-only)
Compares odd/even by index with a balanced split: within each config_type, structures sorted by cost
and handed out in the order A B B A A B B A ... so both halves get the same mix of types and sizes.
Usage: python split_two.py data/cgap20u/train_GAP20_optB88vdW.xyz.gz -> results/lot_compare/split_two.json
"""
import gzip
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

RES = Path(__file__).resolve().parents[2] / 'results' / 'lot_compare'


def mesh(cell, frac, d):
    b = np.linalg.norm(2 * np.pi * np.linalg.inv(cell).T, axis=1)
    gaps = [np.diff(np.append(np.sort(frac[:, i] % 1), np.sort(frac[:, i] % 1)[0] + 1)).max() * 2 * np.pi / b[i]
            for i in range(3)]
    return tuple(1 if g > 4.5 else max(1, int(np.ceil(bi * d - 0.01))) for bi, g in zip(b, gaps))


def kirr(k):
    n = int(np.prod(k))
    return 1 if n == 1 else -(-n // 2)


L = gzip.open(sys.argv[1], 'rt').read().split('\n')
S, i = [], 0
while i < len(L) and L[i].strip():
    n, h = int(L[i]), L[i + 1]
    cell = np.array(re.search(r'Lattice="([^"]+)"', h).group(1).split(), float).reshape(3, 3)
    pos = np.array([l.split()[1:4] for l in L[i + 2:i + 2 + n]], float)
    frac, V = pos @ np.linalg.inv(cell), abs(np.linalg.det(cell))
    k5, k25 = mesh(cell, frac, 5), mesh(cell, frac, 2.5)
    S.append(dict(n=n, type=re.search(r'config_type=(\S+)', h).group(1),
                  semilocal=n * V * kirr(k5),
                  hybrid=n ** 2 * V * kirr(k25) ** 2 * (1 if np.prod(k25) == 1 else 2)))
    i += n + 2

N = len(S)
odd_even = np.arange(N) % 2
balanced = np.zeros(N, int)
by_type = defaultdict(list)
for j, s in enumerate(S):
    by_type[s['type']].append(j)
start = 0
for t in sorted(by_type):
    order = sorted(by_type[t], key=lambda j: -S[j]['semilocal'])
    for r, j in enumerate(order):
        balanced[j] = ((r + 1) // 2 + start) % 2          # A B B A A B B A ...
    start ^= len(order) % 2                                # alternate who gets the largest of the next type


def report(name, half):
    out = {'n': [int((half == 0).sum()), int((half == 1).sum())]}
    for m in ('semilocal', 'hybrid'):
        c = np.array([s[m] for s in S])
        out[m + '_share_A'] = float(c[half == 0].sum() / c.sum())
        out[m + '_largest_single_share'] = float(c.max() / c.sum())
    print(f"{name:9s} structures {out['n']}  semilocal {100 * out['semilocal_share_A']:.1f}% / "
          f"{100 - 100 * out['semilocal_share_A']:.1f}%  hybrid {100 * out['hybrid_share_A']:.1f}% / "
          f"{100 - 100 * out['hybrid_share_A']:.1f}%")
    return out


res = {'odd_even': report('odd/even', odd_even), 'balanced': report('balanced', balanced),
       'per_type_odd_even': {}}
for t, idx in sorted(by_type.items()):
    c = np.array([S[j]['semilocal'] for j in idx])
    a = odd_even[idx] == 0
    res['per_type_odd_even'][t] = dict(n=len(idx), n_A=int(a.sum()), semilocal_share_A=float(c[a].sum() / c.sum()))
    print(f"  {t:20s} n {len(idx):5d}  even {int(a.sum()):5d}  cost share even {100 * c[a].sum() / c.sum():5.1f}%")
top = sorted(range(N), key=lambda j: -S[j]['semilocal'])[:10]
res['ten_largest'] = [dict(index=j, n=S[j]['n'], type=S[j]['type'], share=float(S[j]['semilocal'] / sum(s['semilocal'] for s in S)),
                           odd_even='even' if j % 2 == 0 else 'odd') for j in top]
res['top10_share'] = float(sum(r['share'] for r in res['ten_largest']))
res['balanced_half_B'] = [int(j) for j in np.where(balanced == 1)[0]]
(RES / 'split_two.json').write_text(json.dumps(res))
print('ten largest:', [(r['index'], r['n'], f"{100 * r['share']:.1f}%", r['odd_even']) for r in res['ten_largest']])
