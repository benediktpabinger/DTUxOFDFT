"""Inventory of the PAW datagen output: where each batch lives, how far it is, what was shipped where.

  python3 pipeline/paw_datagen/inventory.py   ->  the inventory section of docs/paw_datagen_data.md

Everything is read from disk and from results/paw_datagen/{ledger_summary.json, shipments.csv, parked.csv}; nothing
in the section is written by hand. Standard library only. du over a batch takes a minute or two.
"""
import csv
import json
import os
import re
import subprocess
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PAW = ROOT / 'data/paw_datagen'
RES = ROOT / 'results/paw_datagen'
DOC = ROOT / 'docs/paw_datagen_data.md'
BATCHES = [('fit500', 'Batch 1', 'gap20_fit500'), ('batch1000', 'Batch 2', 'gap20_batch1000')]
START, END = '<!-- inventory start -->', '<!-- inventory end -->'


def du_gb(p):
    out = subprocess.run(['du', '-s', '--block-size=1G', '-L', str(p)], capture_output=True, text=True).stdout
    return int(out.split()[0]) if out else 0


def store(p):
    p = str(Path(p).resolve())
    return 'scratch3' if p.startswith('/home/scratch3') else 'home' if p.startswith('/home/energy') else p


def quotas():
    out = subprocess.run(['quota', '-s'], capture_output=True, text=True).stdout.splitlines()
    rows = {}
    for i, line in enumerate(out):
        if line.strip().startswith('niflfs'):
            name = 'home' if 'energy' in line else 'scratch3' if 'scratch3' in line else line.split(':')[1]
            v = line.split()[1:] if len(line.split()) > 1 else out[i + 1].split()
            rows[name] = (v[0], v[1], v[2])
    return rows


def read_csv(p):
    return list(csv.DictReader(p.open())) if p.exists() else []


summary = json.loads((RES / 'ledger_summary.json').read_text())
ships, parked = read_csv(RES / 'shipments.csv'), read_csv(RES / 'parked.csv')
lines = [START, f'_Built {datetime.now():%Y-%m-%d %H:%M} by `pipeline/paw_datagen/inventory.py`; do not edit by hand._', '']

exports = read_csv(RES / 'exports.csv')
lines += ['Every structure folder holds its own labels next to its full output, so "full output" always includes the',
          'labels. "Label archive" is the small packed file of labels only, the one that goes to Marc.', '']
lines += ['### Labels', '', '| | Labelled (complete) | Label archive in home | At Marc | On O: |', '|---|---|---|---|---|']
for key, label, ddir in BATCHES:
    s = summary['batches'][key]['stages']
    n = summary['batches'][key]['structures']
    # the newest archive with the most structures of this batch
    count = {}
    for r in exports:
        if r['batch'] == key:
            count[r['archive']] = count.get(r['archive'], 0) + 1
    # ties: an archive of this batch alone before a mixed one (the one that is sent)
    mixed = {r['archive'] for r in exports if r['batch'] != key}
    best = max(count, key=lambda a: (count[a], a not in mixed, a)) if count else None
    sent = [r for r in ships if r['batch'] == key and r['status'].startswith('sent')]
    archive = f'`export/{best}` ({count[best]} structures)' if best else 'not packed yet'
    at_marc = '; '.join(r['content'] + ' (' + r['date'] + ')' for r in sent) or 'no'
    lines.append(f"| {label} | {s['Complete']} of {n} | {archive} | {at_marc} | no |")

lines += ['', '### Full output', '', '| | Size | Working copy | At Marc | On O: |', '|---|---|---|---|---|']
for key, label, ddir in BATCHES:
    path = PAW / ddir
    full = [r for r in ships if r['batch'] == key and r['status'].startswith('sent') and 'full' in r['content']]
    park = [r for r in parked if r['batch'] == key]
    lines.append(f"| {label} | {du_gb(path)} GB | {store(path)}: `{os.path.realpath(path)}` | "
                 f"{'; '.join(r['date'] for r in full) or 'no'} | {'; '.join(r['date'] for r in park) or 'no'} |")

lines += ['', '### Progress', '', '| | Structures | Complete | In progress | Not started | Failed |', '|---|---|---|---|---|---|']
for key, label, ddir in BATCHES:
    s = summary['batches'][key]['stages']
    failed = summary['batches'][key]['problems']           # a failed task, e.g. the C2 dimer
    busy = s['Ground state started'] + s['Ground state labelled'] + s['Perturbations part-way'] - failed
    lines.append(f"| {label} | {summary['batches'][key]['structures']} | {s['Complete']} | {busy} | "
                 f"{s['Not started']} | {failed} |")

lines += ['', '### Storage', '', '| Store | Used | Soft limit | Hard limit |', '|---|---|---|---|']
for name, (used, soft, hard) in quotas().items():
    lines.append(f'| {name} | {used} | {soft} | {hard} |')

lines += ['', '### Shipments and parked copies', '', '| Date | Batch | Content | Route | To | Reference | Status |',
          '|---|---|---|---|---|---|---|']
for r in ships + [dict(r, route='rclone to O:', destination=r.get('destination', 'O: drive')) for r in parked]:
    lines.append(f"| {r['date']} | {r['batch']} | {r['content']} | {r['route']} | {r['destination']} | "
                 f"{r['reference']} | {r['status']} |")

lines += ['', '### Label archives in home (`data/paw_datagen/export`)', '', '| File | Size |', '|---|---|']
for f in sorted((PAW / 'export').glob('*.tar.gz')):
    lines.append(f'| `{f.name}` | {f.stat().st_size / 1e6:.0f} MB |')
lines.append(END)

text = DOC.read_text()
text = re.sub(re.escape(START) + '.*?' + re.escape(END), lambda m: '\n'.join(lines), text, flags=re.S)
DOC.write_text(text)
print('\n'.join(lines))
