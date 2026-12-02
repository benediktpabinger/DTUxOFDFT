"""Dataset directory for Marc's batch of 2026-12-02 (1,000 GAP-20 cells with 54-64 atoms), as his guide asks:
raw/gap20_<training-set index:05d>_<config_type>.cif, meta.json, and selection files (positions in the sorted raw/).

  python prep_batch1000.py <bundle dir>   ->  data/paw_datagen/gap20_batch1000/, pipeline/paw_datagen/batch1000/
"""
import csv
import json
import sys
from pathlib import Path

from ase.io import read, write

ROOT = Path(__file__).resolve().parents[2]
BUNDLE = Path(sys.argv[1])
XYZ = ROOT / 'data/cgap20_2020/Carbon_GAP_20/Carbon_GAP_20_Training_Set.xyz'
DATA = ROOT / 'data/paw_datagen/gap20_batch1000'
SEL = ROOT / 'pipeline/paw_datagen/batch1000'

rows = list(csv.DictReader((BUNDLE / 'benni_batch1000/benni_batch1000.tsv').open(), delimiter='\t'))
ids = [int(x) for x in (BUNDLE / 'benni_batch1000/benni_batch1000_train_ids.txt').read_text().split()]
assert sorted(ids) == sorted(int(r['gap20_train_index']) for r in rows) and len(set(ids)) == 1000

frames = read(XYZ, index=':')
(DATA / 'raw').mkdir(parents=True, exist_ok=True)
SEL.mkdir(exist_ok=True)
meta = []
for pos, r in enumerate(sorted(rows, key=lambda r: int(r['gap20_train_index']))):
    i = int(r['gap20_train_index'])
    atoms = frames[i]
    ctype = atoms.info.get('config_type', 'unknown')
    name = f'gap20_{i:05d}_{ctype}'
    # the list has to describe the same structures as our copy of the training set
    assert name == r['name'] and len(atoms) == int(r['natoms']) and ctype == r['config_type'], (name, r)
    write(DATA / 'raw' / f'{name}.cif', atoms, format='cif')
    meta.append(dict(index=pos, train_index=i, frame=int(r['frame']), name=name, config_type=ctype, natoms=len(atoms),
                     grid_pts=int(r['grid_pts']), nk_007=int(r['nk_007'])))
assert [m['name'] + '.cif' for m in meta] == sorted(p.name for p in (DATA / 'raw').glob('*.cif'))
(DATA / 'meta.json').write_text(json.dumps(meta, indent=1))
(SEL / 'all_ids.txt').write_text('\n'.join(str(m['index']) for m in meta) + '\n')

# test of 8: one of each small type, the defect cells with the smallest and the largest grid, and amorphous cells
# with the fewest, the median and the most k-points
def by(t, key): return sorted((m for m in meta if m['config_type'] == t), key=lambda m: (m[key], m['index']))
am = by('Amorphous_Bulk', 'nk_007')
test = [by('SACADA', 'grid_pts')[0], by('Crystalline_RSS', 'grid_pts')[0], by('Surfaces', 'grid_pts')[0],
        by('Defects', 'grid_pts')[0], by('Defects', 'grid_pts')[-1], am[0], am[len(am) // 2], am[-1]]
(SEL / 'test8_ids.txt').write_text('\n'.join(str(m['index']) for m in test) + '\n')
for m in test:
    print(m)
print(len(meta), 'structures written, all match the list')
