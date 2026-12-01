"""k-mesh of the PAW datagen ground states (data/paw_datagen/gap20_fit500) against a fixed 0.2 per Angstrom rule.

1. The datagen's own ladder (spacings 0.07 / 0.05 / 0.035 without 2 pi = 0.44 / 0.31 / 0.22 per Angstrom with 2 pi):
   free-energy differences between rungs, per saved mesh.
2. Cells that are also in my r2SCAN+rVV10 test runs (0.2 per Angstrom, 600 eV, Gaussian 0.1 eV), matched by
   geometry: force differences. Energies are not compared (800 against 600 eV shifts them by 5-8 meV/atom).
Usage: python datagen_kmesh_check.py -> results/lot_compare/datagen_kmesh_check.json
"""
import json
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'data' / 'paw_datagen' / 'gap20_fit500' / 'paw' / 'vasp_r2scan_rvv10_pw800_fd1mha'
BOHR, HA = 0.529177210903, 27211.386
LAB = {'0.07': '0.44', '0.05': '0.31', '0.035': '0.22'}

cells = []
for g in sorted(OUT.glob('cells/*/gs/gs.json')):
    p = g.parents[1]
    c, gs = json.loads((p / 'cell.json').read_text()), json.loads(g.read_text())
    pos = c['atom_pos_bohr']
    rung = {s: json.loads((p / 'kmesh' / f'{s}.json').read_text()) for s in LAB if (p / 'kmesh' / f'{s}.json').exists()}
    cells.append(dict(name=c['mol_id'], n=c['natoms'], cell=np.array(c['lattice_bohr']) * BOHR,
                      pos=np.array(json.loads(pos) if isinstance(pos, str) else pos) * BOHR,
                      saved=gs['saved'].split('_')[0], kmesh=gs['kmesh'], err=gs.get('kmesh_err_mev_atom'),
                      F={s: r['F_Ha'] for s, r in rung.items()}, gap={s: r['gap_eV'] for s, r in rung.items()},
                      mesh={s: r['kmesh'] for s, r in rung.items()}, dir=p))
res = {'n_cells': len(cells), 'saved': {LAB[k]: v for k, v in Counter(c['saved'] for c in cells).items()},
       'gamma_only': sum(c['kmesh'] == [1, 1, 1] for c in cells)}
print(res)


def stats(v):
    v = np.abs(np.array(v))
    return dict(n=len(v), median=float(np.median(v)), p95=float(np.percentile(v, 95)), max=float(v.max()))


res['ladder'] = {}
for a, b in (('0.07', '0.05'), ('0.05', '0.035'), ('0.07', '0.035')):
    for saved in ('0.07', '0.035', None):
        v = [HA * (c['F'][a] - c['F'][b]) / c['n'] for c in cells if a in c['F'] and b in c['F']
             and c['mesh'][a] != c['mesh'][b] and (saved is None or c['saved'] == saved)]
        if v:
            key = f"F({LAB[a]})-F({LAB[b]}), saved {LAB[saved] if saved else 'any'}"
            res['ladder'][key] = stats(v)
            print(f"{key:36s} n={len(v):3d}  median {np.median(np.abs(v)):5.2f}  95% {np.percentile(np.abs(v), 95):6.2f}  "
                  f"max {np.abs(v).max():6.2f} meV/atom")
s7 = [c for c in cells if c['saved'] == '0.07']
res['saved_coarse'] = dict(n=len(s7), gamma_only=sum(c['kmesh'] == [1, 1, 1] for c in s7),
                           only_one_rung=sum(len(c['F']) == 1 for c in s7),
                           same_mesh_as_0p22=sum('0.035' in c['mesh'] and c['mesh']['0.035'] == c['mesh']['0.07'] for c in s7),
                           checked_against_0p22=sum('0.035' in c['F'] for c in s7),
                           gap_below_0p1=sum(min(c['gap'].values()) < 0.1 for c in s7),
                           natoms_median=float(np.median([c['n'] for c in s7])))
print('saved at 0.44:', res['saved_coarse'])
# what a fixed 0.2 rule would use against what was saved
ratio = []
for c in cells:
    b = np.linalg.norm(2 * np.pi * np.linalg.inv(c['cell']).T, axis=1)
    k = np.array(c['kmesh'])
    ratio.append(float((b / k)[k > 1].max()) if (k > 1).any() else np.nan)
ratio = np.array(ratio)
res['saved_spacing'] = dict(n_periodic=int((~np.isnan(ratio)).sum()), median=float(np.nanmedian(ratio)),
                            max=float(np.nanmax(ratio)), n_above_0p25=int((ratio > 0.25).sum()),
                            n_above_0p35=int((ratio > 0.35).sum()))
print('coarsest spacing actually saved (periodic directions, 2 pi included):', res['saved_spacing'])

# ---- cells shared with my test runs --------------------------------------------------------------
res['shared'] = []
for f in sorted((ROOT / 'results' / 'lot_compare').glob('cgap*_r2scan_rvv10_d5_s0.1.json')):
    d = json.loads(f.read_text())
    for c in cells:
        if c['n'] != d['natoms'] or abs(abs(np.linalg.det(c['cell'])) - d['volume']) > 0.05:
            continue
        z = np.load(c['dir'] / 'gs' / 'gs.npz')
        fd, fm = np.array(z['forces']), np.array(d['forces'])
        for scale in (1.0, HA / 1000 / BOHR):             # eV/A or Ha/bohr
            diff = fd * scale - fm
            if np.sqrt((diff ** 2).mean()) < 0.5 * np.sqrt((fm ** 2).mean()) + 0.05:   # same structure, same atom order
                res['shared'].append(dict(cgap=d['cell'], datagen=c['name'], natoms=c['n'], my_kpts=d['kpts'],
                                          datagen_kpts=c['kmesh'], saved=LAB[c['saved']],
                                          f_rms=float(np.sqrt((diff ** 2).mean())), f_max=float(np.abs(diff).max()),
                                          f_scale=float(np.sqrt((fm ** 2).mean()))))
                print(res['shared'][-1])
                break
(ROOT / 'results' / 'lot_compare' / 'datagen_kmesh_check.json').write_text(json.dumps(res, indent=1))
