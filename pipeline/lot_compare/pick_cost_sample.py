"""Random sample of C-GAP-20U structures for timing the relabelling setup, stratified by size.

Size drives the cost, so the sample takes 15 structures of up to 64 atoms, 10 of 65-216 atoms and
3 above 216 plus the largest one (fixed seed). Each gets HSE06+libMBD on the coarse electron mesh with
MBD at density 5 (the candidate setup; times it) and PBE at densities 1.7 and 5 (shows where the
coarse electron mesh fails).
Usage: python pick_cost_sample.py data/cgap20u/train_GAP20_optB88vdW.xyz.gz
       -> results/lot_compare/cost_sample.json, pipeline/lot_compare/tasks/cost_sample_<group>.txt
"""
import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
TASKS = ROOT / 'pipeline' / 'lot_compare' / 'tasks'
RUNS = ['hse06_libmbd:--kdensity 1.7 --sigma 0.1 --mbd-kdensity 5 --mbd-shift 0 --prepbe',
        'pbe:--kdensity 1.7 --sigma 0.1', 'pbe:--kdensity 5 --sigma 0.1']

S, i = [], 0
with gzip.open(sys.argv[1], 'rt') as f:
    L = f.read().split('\n')
while i < len(L) and L[i].strip():
    n = int(L[i])
    S.append((len(S), n, re.search(r'config_type=(\S+)', L[i + 1]).group(1)))
    i += n + 2

rng = np.random.default_rng(20261125)
groups = {'small': [s for s in S if s[1] <= 64], 'mid': [s for s in S if 65 <= s[1] <= 216],
          'large': [s for s in S if s[1] > 216]}
largest = max(S, key=lambda s: s[1])
pick = {'small': [groups['small'][j] for j in rng.choice(len(groups['small']), 15, replace=False)],
        'mid': [groups['mid'][j] for j in rng.choice(len(groups['mid']), 10, replace=False)],
        'large': [groups['large'][j] for j in rng.choice(len(groups['large']), 3, replace=False)
                  if groups['large'][j] != largest]}
pick['large'].append(largest)

out = {g: [{'cell': f'cgap{k}', 'natoms': n, 'config_type': t} for k, n, t in v] for g, v in pick.items()}
out['group_sizes'] = {g: len(v) for g, v in groups.items()}
(ROOT / 'results' / 'lot_compare' / 'cost_sample.json').write_text(json.dumps(out, indent=2) + '\n')
for g, v in pick.items():
    (TASKS / f'cost_sample_{g}.txt').write_text(''.join(f'cgap{k}:{r}\n' for k, _, _ in v for r in RUNS))
    print(g, [(f'cgap{k}', n, t) for k, n, t in v])
