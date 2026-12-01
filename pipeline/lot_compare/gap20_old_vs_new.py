"""Original GAP-20 labels (2020 archive, doi 10.17863/CAM.54529) against the recomputed GAP-20U labels (CAM.84096).

1. Carbon_GAP_20_Training_Set.xyz vs train_GAP20_optB88vdW.xyz.gz: same 6,088 structures? energy and force
   differences per config_type.
2. Carbon_Data_Set_Total.xyz carries kpoints and kpoints_density (= N_i * |a_i| / 2 pi for orthogonal cells, i.e.
   1 / spacing in Angstrom): how uniform was the original sampling?
Usage: python gap20_old_vs_new.py  -> results/lot_compare/gap20_old_vs_new.json
"""
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'data' / 'cgap20_2020' / 'Carbon_GAP_20'


def frames(fh):
    while True:
        line = fh.readline()
        if not line.strip():
            return
        n, h = int(line), fh.readline()
        cols = re.search(r'Properties=(\S+)', h).group(1).split(':')
        off, c = {}, 0
        for name, _, m in zip(cols[0::3], cols[1::3], cols[2::3]):
            off[name], c = c, c + int(m)
        rows = [fh.readline().split() for _ in range(n)]
        fk = 'force' if 'force' in off else 'forces'
        d = dict(n=n, type=re.search(r'config_type=(\S+)', h).group(1),
                 energy=float(re.search(r'(?<![_a-z])energy=(\S+)', h).group(1)),
                 cell=np.array(re.search(r'Lattice="([^"]+)"', h).group(1).split(), float).reshape(3, 3),
                 pos=np.array([r[off['pos']:off['pos'] + 3] for r in rows], float),
                 force=np.array([r[off[fk]:off[fk] + 3] for r in rows], float) if fk in off else None)
        for k in ('kpoints', 'kpoints_density'):
            m = re.search(k + r'="([^"]+)"', h)
            if m:
                d[k] = [float(x) for x in m.group(1).split()]
        yield d


old = list(frames(open(OLD / 'Carbon_GAP_20_Training_Set.xyz')))
new = list(frames(gzip.open(ROOT / 'data' / 'cgap20u' / 'train_GAP20_optB88vdW.xyz.gz', 'rt')))
out = {'n_old': len(old), 'n_new': len(new)}

same = [a['n'] == b['n'] and np.abs(a['pos'] - b['pos']).max() < 1e-4 and np.abs(a['cell'] - b['cell']).max() < 1e-4
        for a, b in zip(old, new)]
out['same_geometry_same_order'] = int(sum(same))
print(f"old {len(old)}, new {len(new)}, identical geometry at the same index: {sum(same)}")

by = defaultdict(list)
for i, (a, b, s) in enumerate(zip(old, new, same)):
    if s:
        df = b['force'] - a['force']
        by[a['type']].append((i, a['n'], 1000 * (b['energy'] - a['energy']) / a['n'], float(np.sqrt((df ** 2).mean())),
                              float(np.abs(df).max())))
out['label_change'] = {}
print(f"{'type':20s} {'n':>5s} {'median dE':>10s} {'5%':>9s} {'95%':>9s} {'max |dE|':>9s} {'med Frms':>9s} {'max Frms':>9s}   (new - old, meV/atom, eV/A)")
for t, r in sorted(by.items()):
    de, fr = np.array([x[2] for x in r]), np.array([x[3] for x in r])
    w = int(np.abs(de).argmax())
    out['label_change'][t] = dict(n=len(r), dE_median=float(np.median(de)), dE_p5=float(np.percentile(de, 5)),
                                  dE_p95=float(np.percentile(de, 95)), dE_absmax=float(np.abs(de).max()),
                                  dE_absmax_index=r[w][0], dE_absmax_natoms=r[w][1],
                                  f_rms_median=float(np.median(fr)), f_rms_max=float(fr.max()))
    print(f"{t:20s} {len(r):5d} {np.median(de):10.1f} {np.percentile(de, 5):9.1f} {np.percentile(de, 95):9.1f} "
          f"{np.abs(de).max():9.1f} {np.median(fr):9.3f} {fr.max():9.3f}   worst: index {r[w][0]}, {r[w][1]} atoms")
allr = [x for r in by.values() for x in r]
de = np.array([x[2] for x in allr])
out['all'] = dict(n=len(allr), dE_median=float(np.median(de)), dE_std=float(de.std()),
                  n_abs_gt_10=int((np.abs(de) > 10).sum()), n_abs_gt_50=int((np.abs(de) > 50).sum()),
                  n_abs_gt_200=int((np.abs(de) > 200).sum()))
print('all:', out['all'])
out['largest'] = [dict(index=x[0], natoms=x[1], dE=x[2], f_rms=x[3], type=old[x[0]]['type'])
                  for x in sorted(allr, key=lambda x: -abs(x[2]))[:15]]
for x in out['largest']:
    print('  ', x)

# ---- k-point sampling of the original database ---------------------------------------------------
out['kpoints_total'] = {}
dens = defaultdict(list)
nk = 0
for d in frames(open(OLD / 'Carbon_Data_Set_Total.xyz')):
    nk += 1
    if 'kpoints' not in d:
        dens[d['type']].append((np.nan, 0, d['n']))
        continue
    k = np.array(d['kpoints'])
    b = np.linalg.norm(2 * np.pi * np.linalg.inv(d['cell']).T, axis=1)
    spacing = b / k                                       # 2 pi included, Angstrom^-1, per direction
    dens[d['type']].append((float(spacing.max()), int(k.prod()), d['n']))
out['n_total'] = nk
print(f"\nTotal database: {nk} structures. Largest k-spacing over the three directions (2 pi / (N a), per Angstrom):")
print(f"{'type':20s} {'n':>5s} {'no field':>8s} {'gamma':>6s} {'median':>7s} {'5%':>6s} {'95%':>6s} {'max':>6s}")
for t, r in sorted(dens.items()):
    s = np.array([x[0] for x in r])
    ok = ~np.isnan(s)
    g = int(sum(x[1] == 1 for x in r))
    q = (lambda p: float(np.percentile(s[ok], p))) if ok.any() else (lambda p: float('nan'))
    out['kpoints_total'][t] = dict(n=len(r), no_field=int((~ok).sum()), gamma_only=g, spacing_median=q(50),
                                   spacing_p5=q(5), spacing_p95=q(95), spacing_max=q(100))
    print(f"{t:20s} {len(r):5d} {int((~ok).sum()):8d} {g:6d} {q(50):7.2f} {q(5):6.2f} {q(95):6.2f} {q(100):6.2f}")

(ROOT / 'results' / 'lot_compare' / 'gap20_old_vs_new.json').write_text(json.dumps(out, indent=1))
