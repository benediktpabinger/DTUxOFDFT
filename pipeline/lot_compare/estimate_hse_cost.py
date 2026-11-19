"""Rough HSE06 relabelling cost for C-GAP-20U from a scaling model calibrated on our own runs.
core-h = 14 * (N/216)^2 * (V/1225 A^3) * Nk_irr * Nq * (1 if Gamma-only else 2)
calibration: 216-atom diamond cell, Gamma-only, spin-paired, 35 min on 24 cores (20 SCF steps).
"""
import sys, re, gzip, collections
import numpy as np
f = sys.argv[1]
L = gzip.open(f, 'rt').read().split('\n')
S = []; i = 0
while i < len(L) and L[i].strip():
    n = int(L[i]); h = L[i + 1]
    cell = np.array(re.search(r'Lattice="([^"]+)"', h).group(1).split(), float).reshape(3, 3)
    S.append((n, cell, re.search(r'config_type=(\S+)', h).group(1))); i += n + 2

def cost(n, cell, d, nkred=False):
    b = np.linalg.norm(2 * np.pi * np.linalg.inv(cell).T, axis=1)
    N = np.maximum(1, np.ceil(b * d - 0.01)).astype(int)
    nk = int(N.prod()); nkirr = 1 if nk == 1 else -(-nk // 2)
    nq = int(np.ceil(N / 2).prod()) if nkred else nk
    V = abs(np.linalg.det(cell))
    return 14 * (n / 216) ** 2 * (V / 1225) * nkirr * nq * (1 if nk == 1 else 2), nk

for label, d, nkred in [('density 1.7 (Gamma at 10.7 A)', 1.7, False), ('density 3.4 (2x2x2 at 10.7 A), exchange mesh halved', 3.4, True),
                        ('density 3.4, full', 3.4, False), ('density 5.0 (dataset rule, 0.2 A^-1), full', 5.0, False)]:
    tot = collections.Counter(); gam = 0
    for n, cell, ct in S:
        c, nk = cost(n, cell, d, nkred); tot[ct] += c; gam += nk == 1
    T = sum(tot.values())
    print(f'\n{label}: {T:,.0f} core-h = {T/24:,.0f} node-h (24 cores) = {T/24/20/24:.1f} days on 20 nodes; Gamma-only structures {gam}/{len(S)}')
    for ct, c in tot.most_common(5): print(f'   {ct:20s} {c/24:9,.0f} node-h  {100*c/T:4.0f} %')
