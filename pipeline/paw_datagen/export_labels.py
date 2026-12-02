"""Archive of the completely labelled structures for Marc, with the files his guide lists for sending back:
per cell cell.json, gs/gs.json, kmesh/*.json, labels/vf2_<tag>_n<N>/{labels.npz, qc.json} (no wavefunctions, no CHGCAR).

  python3 pipeline/paw_datagen/export_labels.py   ->  data/paw_datagen/export/benni_complete_<date>_<time>.tar.gz

The ledger is rebuilt first and goes into the archive; ledger.py then records the archive in exports.csv.
"""
import csv
import subprocess
import sys
import tarfile
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PAW = ROOT / 'data/paw_datagen'
OUT = 'paw/vasp_r2scan_rvv10_pw800_fd1mha'
SETS = {'fit500': ('gap20_fit500', 'vf2_whiten_v4f4_n10'), 'batch1000': ('gap20_batch1000', 'vf2_whiten_v4f4s1_n5')}
LEDGER = ROOT / 'results/paw_datagen/ledger.csv'

subprocess.run([sys.executable, str(ROOT / 'pipeline/paw_datagen/ledger.py')], check=True, stdout=subprocess.DEVNULL)
rows = [r for r in csv.DictReader(l for l in LEDGER.open() if not l.startswith('#')) if r['stage'] == 'Complete']
stamp = datetime.now().strftime('%Y%m%d_%H%M')
tgz = PAW / 'export' / f'benni_complete_{stamp}.tar.gz'
with tarfile.open(tgz, 'w:gz', compresslevel=3) as tar:           # the .npz hardly compress
    tar.add(LEDGER, 'ledger.csv')
    for r in rows:
        ddir, label_set = SETS[r['batch']]
        c = PAW / ddir / OUT / 'cells' / r['name']
        files = [c / 'cell.json', c / 'gs/gs.json', *sorted(c.glob('kmesh/*.json')),
                 c / 'labels' / label_set / 'labels.npz', c / 'labels' / label_set / 'qc.json']
        for f in files:
            tar.add(f, f"{r['batch']}/cells/{r['name']}/{f.relative_to(c)}")
print(tgz, f'{tgz.stat().st_size / 1e6:.0f} MB', len(rows), 'structures,',
      sum(r['owner'] != 'Benni' for r in rows), 'of them overlap with Marc')
subprocess.run([sys.executable, str(ROOT / 'pipeline/paw_datagen/ledger.py')], check=True, stdout=subprocess.DEVNULL)
