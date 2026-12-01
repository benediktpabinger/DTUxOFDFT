"""r2SCAN+rVV10 settings tests: per variant, the change against a reference run on the same structure.

Reads results/lot_compare/cgap*_r2scan_rvv10_*.json, writes results/lot_compare/settings_table.json
and prints one line per variant with the worst case over all structures (one setting for all).
"""
import json
import re
from pathlib import Path

RES = Path(__file__).resolve().parents[2] / 'results' / 'lot_compare'
BASE = 'd5_s0.1'
# variant tag -> (label, reference tag)
VARIANTS = {
    'd5': ('smearing 0.05 eV', 'd5_s0.02'),
    'd5_s0.1': ('smearing 0.1 eV', 'd5_s0.02'),
    'd5_s0.2': ('smearing 0.2 eV', 'd5_s0.02'),
    'd5_s0.1_fd': ('Fermi-Dirac 0.1 eV', 'd5_s0.02'),
    'd5_s0.1  ': ('smearing 0.1 vs 0.05 eV, all cells', 'd5'),
    'd5_s0.2 ': ('smearing 0.2 vs 0.05 eV, all cells', 'd5'),
    'd2.5_s0.1': ('k-spacing 0.4', 'd10_s0.1'),
    'd3.4_s0.1': ('k-spacing 0.3', 'd10_s0.1'),
    'd5_s0.1 ': ('k-spacing 0.2', 'd10_s0.1'),
    'd7.5_s0.1': ('k-spacing 0.13', 'd10_s0.1'),
    'd5_s0.1_e800': ('cutoff 800 eV', BASE),
    'd5_s0.1_addgrid': ('ADDGRID', BASE),
    'd5_s0.1_ed7': ('EDIFF 1e-7', BASE),
    'd5_s0.1_algoall': ('ALGO All', BASE),
    'd5_s0.1_algofast': ('ALGO Fast', BASE),
    'd5_s0.1_lrealauto': ('LREAL Auto', BASE),
    'd5_s0.1_ch_e800': ('hard PAW, 800 eV', BASE),
    'd5_s0.1_spin': ('spin-polarised', BASE),
    'd5_s0.1_novdw': ('no rVV10', BASE),
}

runs = {}
for f in RES.glob('cgap*_r2scan_rvv10_*.json'):
    m = re.match(r'(cgap\d+)_r2scan_rvv10_(.+)\.json', f.name)
    runs[m.group(1), m.group(2)] = json.loads(f.read_text())


def compare(a, b):
    n = a['natoms']
    d = [x - y for fa, fb in zip(a['forces'], b['forces']) for x, y in zip(fa, fb)]
    out = dict(dE=1000 * (a['energy'] - b['energy']) / n,
               f_rms=(sum(x * x for x in d) / len(d)) ** 0.5, f_max=max(abs(x) for x in d))
    if 'free_energy' in a and 'free_energy' in b:
        out['dF'] = 1000 * (a['free_energy'] - b['free_energy']) / n
    if a.get('n_scf') and b.get('n_scf'):
        out['scf'] = a['n_scf'] / b['n_scf']
    if a.get('ntasks') == b.get('ntasks'):
        out['time'] = a['wall_s'] / b['wall_s']
    return out


table = {}
for tag, (label, ref) in VARIANTS.items():
    tag = tag.strip()
    rows = {c: compare(r, runs[c, ref]) for (c, t), r in runs.items() if t == tag and (c, ref) in runs}
    if not rows:
        continue
    worst = {k: max((abs(v[k]), c) for c, v in rows.items()) for k in ('dE', 'f_rms', 'f_max')}
    med = {}
    for k in ('scf', 'time'):
        v = sorted(r[k] for r in rows.values() if k in r)
        if v:
            med[k] = v[len(v) // 2]
    table[label] = dict(tag=tag, ref=ref, n=len(rows), worst=worst, median=med, rows=rows)
    print(f"{label:34s} n={len(rows):2d}  |dE| {worst['dE'][0]:7.2f} ({worst['dE'][1]:8s})  "
          f"F rms {worst['f_rms'][0]:.3f} ({worst['f_rms'][1]:8s})  F max {worst['f_max'][0]:.3f}  "
          f"SCF x{med.get('scf', float('nan')):.2f}  time x{med.get('time', float('nan')):.2f}")

(RES / 'settings_table.json').write_text(json.dumps(table, indent=1))
