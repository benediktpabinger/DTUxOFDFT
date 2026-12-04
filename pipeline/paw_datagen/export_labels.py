"""Archive of the completely labelled structures for Marc, with the files his guide lists for sending back:
per cell cell.json, gs/gs.json, kmesh/*.json, labels/vf2_<tag>_n<N>/{labels.npz, qc.json} (no wavefunctions, no CHGCAR).

  python3 pipeline/paw_datagen/export_labels.py [batch] [name]
      ->  data/paw_datagen/export/<name or benni_complete>_<date>_<time>.tar.gz and .sha256
With a batch (fit500, batch1000) only that batch's complete structures go in; batch2 parts are sent one by one, each
with the structures not in an earlier export (exports.csv).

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
BATCH = sys.argv[1] if len(sys.argv) > 1 else None
rows = [r for r in csv.DictReader(l for l in LEDGER.open() if not l.startswith('#'))
        if r['stage'] == 'Complete' and BATCH in (None, r['batch'])]
stamp = datetime.now().strftime('%Y%m%d_%H%M')
tgz = PAW / 'export' / f"{sys.argv[2] if len(sys.argv) > 2 else 'benni_complete'}_{stamp}.tar.gz"
with tarfile.open(tgz, 'w:gz', compresslevel=3) as tar:           # the .npz hardly compress
    tar.add(LEDGER, 'ledger.csv')
    for r in rows:
        ddir, label_set = SETS[r['batch']]
        c = PAW / ddir / OUT / 'cells' / r['name']
        files = [c / 'cell.json', c / 'gs/gs.json', *sorted(c.glob('kmesh/*.json')),
                 c / 'labels' / label_set / 'labels.npz', c / 'labels' / label_set / 'qc.json']
        for f in files:
            tar.add(f, f"{r['batch']}/cells/{r['name']}/{f.relative_to(c)}")
import hashlib
h = hashlib.sha256()
with tgz.open('rb') as f:
    for block in iter(lambda: f.read(1 << 24), b''):
        h.update(block)
tgz.with_suffix('').with_suffix('.sha256').write_text(f'{h.hexdigest()}  {tgz.name}\n')
print(tgz, f'{tgz.stat().st_size / 1e6:.0f} MB', len(rows), 'structures,',
      sum(r['owner'] != 'Benni' for r in rows), 'of them overlap with Marc')
subprocess.run([sys.executable, str(ROOT / 'pipeline/paw_datagen/ledger.py')], check=True, stdout=subprocess.DEVNULL)
