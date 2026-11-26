"""Checks the numbers reported on 2026-11-26: first-round cells with the candidate setups, PBE density 2.5,
the cost calibration, the small-cell metallic screen and the RPA k-convergence of cgap1750."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
R, P = ROOT / 'results' / 'lot_compare', ROOT / 'results' / 'rpa_pilot'
E = lambda f: json.loads((R / f'{f}.json').read_text())['energy']
near = lambda x, v, tol: abs(x - v) <= tol

# diamond - graphite (meV/atom) and split interstitial formation (eV) with the candidate setups
for tag, dg, split in (('hse06_libmbd_d3.4_mk5_ms0', -16.6, 11.39), ('r2scan_rvv10_d5', 66.1, 11.54)):
    x = 1000 * (E(f'diamond2_{tag}') / 2 - E(f'graphite_{tag}') / 4)
    s = E(f'split65s_{tag}') - 65 / 64 * E(f'diamond64_{tag}')
    assert near(x, dg, 0.05) and near(s, split, 0.005), (tag, x, s)
for tag, vac in (('hse06_libmbd_d3.4_mk5_ms0', 7.24), ('r2scan_rvv10_d5', 6.64)):
    assert near(E(f'vacancy63s_{tag}') - 63 / 64 * E(f'diamond64_{tag}'), vac, 0.005), tag

# PBE density 2.5 vs 5: all finished test cells within 2.3 meV/atom, worst cgap1418
err = {}
for p in R.glob('*_pbe_d2.5_s0.1.json'):
    c = p.name.split('_pbe')[0]
    if (R / f'{c}_pbe_d5_s0.1.json').exists():
        err[c] = 1000 * (json.loads(p.read_text())['energy_per_atom'] - json.loads((R / f'{c}_pbe_d5_s0.1.json').read_text())['energy_per_atom'])
assert len(err) >= 10 and max(map(abs, err.values())) < 2.3 and max(err, key=lambda c: abs(err[c])) == 'cgap1418', err

# cost calibration
cal = json.loads((R / 'cost_calibration.json').read_text())
t = cal['dataset_epyc96_node_h']
assert len(cal['rows']) == 29 and near(cal['sample_node_h'], 17.2, 0.05)
assert near(t['d1.7_nkred1'], 2660, 10) and near(t['d2.5_nkred1'], 12420, 10) and near(t['d2.5_nkred2'], 7600, 10)
assert near(t['d3.4_nkred1'], 34640, 10) and near(t['d3.4_nkred2'], 28630, 10)
assert 0.29 < cal['ratio_min_over_A'] and cal['ratio_max_over_A'] < 4.9
coarse = {r['cell']: r['pbe_d1.7_err_meV'] for r in cal['rows']}
assert near(coarse['cgap2002'], 20.4, 0.05) and near(coarse['cgap4733'], 15.7, 0.05)
assert sum(abs(v) > 5 for v in coarse.values()) == 7

# small-cell screen: metallic (gap < 0.1 eV and fractional occupations)
cells = [l.split(':')[0] for l in (ROOT / 'pipeline/lot_compare/tasks/small_metal_screen.txt').read_text().split('\n') if l]
scr = {c: json.loads((R / f'{c}_pbe_d5_s0.1.json').read_text()) for c in cells}
metal = [c for c, d in scr.items() if d['gap'] < 0.1 and d['n_fractional'] > 0]
assert len(scr) == 54 and len(metal) == 26, len(metal)
assert all(scr[c]['natoms'] == 4 and near(scr[c]['volume'], 23.6, 0.05) for c in ('cgap1383', 'cgap2163'))
assert {'cgap1383', 'cgap2163'} <= set(metal)

# RPA cgap1750 (27 atoms): per-atom changes k2 -> k3 (meV/atom)
k2, k3 = (json.loads((P / f'cgap1750_{k}.json').read_text()) for k in ('k2', 'k3'))
d = lambda key: 1000 * (k3[key] - k2[key]) / 27
assert near(d('E_rpa_total'), 61.5, 0.1) and near(d('E_hf'), 20.7, 0.1) and near(d('E_c_rpa_extrap'), 40.8, 0.1)
assert near(d('E_pbe'), 0.91, 0.01)
print('all checks pass')
