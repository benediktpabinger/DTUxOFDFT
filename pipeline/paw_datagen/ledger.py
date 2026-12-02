"""Ledger of the OF-label generation (Marc's mldft PAW datagen): one row per structure, rebuilt from the files on disk.

  python3 pipeline/paw_datagen/ledger.py   ->  results/paw_datagen/ledger.csv, ledger_summary.json, exports.csv

Nothing is kept by hand: the stage of a structure is what its cell directory holds. run.sh calls this when a job ends.
Standard library only, so the system python3 of a compute node runs it.
"""
import csv
import json
import os
import re
import tarfile
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PAW = ROOT / 'data/paw_datagen'
SPLIT = ROOT / 'pipeline/paw_datagen/split'
RES = ROOT / 'results/paw_datagen'
OUT = 'paw/vasp_r2scan_rvv10_pw800_fd1mha'
K_TOL = 1.0                                         # meV/atom, the k-ladder's own tolerance

# batch, dataset directory, selection of ours, sample tag, perturbations per structure, mldft commit
BATCHES = [
    ('fit500', 'gap20_fit500', SPLIT / 'all_Benni_263_ids.txt', 'whiten_v4f4', 10, '6dbf38a2f'),
    ('batch1000', 'gap20_batch1000', ROOT / 'pipeline/paw_datagen/batch1000/all_ids.txt', 'whiten_v4f4s1', 5,
     '0bea0e1dc'),
]
STAGES = ['Not started', 'Ground state started', 'Ground state labelled', 'Perturbations part-way', 'Complete']
EXTRA = (8, 39, 9674, 13260, 14226, 17630)          # fit500: the six larger overlap structures (frames)


def load(p):
    try:
        return json.loads(p.read_text())
    except (OSError, ValueError):
        return {}


def exports():
    """Which structure is in which export archive; an archive is listed once and then remembered in exports.csv."""
    log = RES / 'exports.csv'
    rows = list(csv.DictReader(log.open())) if log.exists() else []
    known = {r['archive'] for r in rows}
    for tgz in sorted((PAW / 'export').glob('*.tar.gz')):
        if tgz.name in known:
            continue
        made = datetime.fromtimestamp(tgz.stat().st_mtime).isoformat(timespec='minutes')
        with tarfile.open(tgz) as tar:
            # a name alone is not unique: the batches number differently (frame, training-set index) and share names
            cells = sorted({(m.group(1) or 'fit500/', m.group(2)) for n in tar.getnames()
                            for m in [re.search(r'(\w+/)?cells/(gap20_\d{5}_\w+)', n)] if m})
        rows += [dict(archive=tgz.name, made=made, batch=b[:-1], name=n) for b, n in cells]
    with log.open('w', newline='') as f:
        w = csv.DictWriter(f, ['archive', 'made', 'batch', 'name'])
        w.writeheader()
        w.writerows(rows)
    out = {}
    for r in rows:
        out.setdefault((r['batch'], r['name']), []).append(r['archive'])
    return out


exported = exports()
rows = []
for batch, ddir, sel, tag, n_pert, commit in BATCHES:
    data = PAW / ddir
    out = data / OUT
    if not (data / 'meta.json').exists():
        continue
    meta = {m['index']: m for m in load(data / 'meta.json')}
    ids = [int(x) for x in sel.read_text().split()]
    overlap = set()
    if batch == 'fit500':
        frame_id = {m['frame']: i for i, m in meta.items()}
        overlap = {int(x) for x in (SPLIT / 'overlap20_ids.txt').read_text().split()} | {frame_id[f] for f in EXTRA}
    cfg = (out / 'config.yaml').read_text() if (out / 'config.yaml').exists() else ''
    tol = re.search(r'ofscftol:\s*([\d.eE+-]+)', cfg)
    failed = {}                                     # dataset id -> queue, for tasks that ended in failed/
    for q in sorted((out / 'queues').glob('*/failed')):
        for f in q.rglob('*'):
            if f.is_file() and f.name.partition('@')[0].isdigit():
                failed[int(f.name.partition('@')[0])] = q.parent.name
    for i in ids:
        m = meta[i]
        c = out / 'cells' / m['name']
        full = c / f'labels/vf2_{tag}_n{n_pert}'
        n = len(list(c.glob(f'samples_{tag}/p[0-9]*.npz')))
        ladder = sorted(c.glob('kmesh/*.json'))
        if (full / 'labels.npz').exists():
            s = 4
        elif (c / 'labels/vf2_gs/labels.npz').exists():
            s = 3 if n or (c / f'samples_{tag}/zero.npz').exists() else 2
        else:
            s = 1 if ladder else 0
        qc = load(full / 'qc.json') or load(c / 'labels/vf2_gs/qc.json')
        gs = load(c / 'gs/gs.json')
        err = qc.get('kmesh_err_mev_atom')
        done = full / 'labels.npz' if s == 4 else c / 'labels/vf2_gs/labels.npz'
        rows.append(dict(
            batch=batch, name=m['name'], frame=m['frame'], config_type=m['config_type'], natoms=m['natoms'],
            owner='overlap with Marc' if i in overlap else 'Benni',
            stage=STAGES[s], samples=min(n, n_pert), samples_target=n_pert,
            problem=f'failed in {failed[i]}' if i in failed and s < 4 else '',
            kmesh_spacing=qc.get('kmesh_spacing', ''),
            kmesh_err_mev_atom='' if err is None else f'{err:.3f}',
            # no error recorded: a coarser mesh already agreed with the next one; otherwise the densest mesh was
            # kept and the error is its last difference
            kmesh_converged='' if not qc else str(err is None or err <= K_TOL),
            fit_l2_rel_pct_gs=f"{qc['fit_l2_rel_pct_gs']:.3f}" if 'fit_l2_rel_pct_gs' in qc else '',
            gs_wall_h=f"{sum(load(p).get('wall_s', 0) for p in ladder) / 3600:.2f}" if ladder else '',
            vasp_build=gs.get('code_version', ''), mldft_commit=commit, ofscftol_gs=tol.group(1) if tol else '',
            last_step=datetime.fromtimestamp(done.stat().st_mtime).isoformat(timespec='minutes') if s >= 2 else '',
            exported_in=' '.join(exported.get((batch, m['name']), [])),
        ))

now = datetime.now().isoformat(timespec='minutes')
summary = dict(built=now, batches={})
for batch in dict.fromkeys(r['batch'] for r in rows):
    rs = [r for r in rows if r['batch'] == batch]
    summary['batches'][batch] = dict(
        structures=len(rs), stages={s: sum(r['stage'] == s for r in rs) for s in STAGES},
        samples=sum(r['samples'] for r in rs), samples_target=sum(r['samples_target'] for r in rs),
        problems=sum(bool(r['problem']) for r in rs),
        k_not_converged=sum(r['kmesh_converged'] == 'False' for r in rs))

RES.mkdir(parents=True, exist_ok=True)
tmp = RES / f'.ledger_{os.getpid()}.tmp'                 # several jobs may end together: write, then rename
with tmp.open('w', newline='') as f:
    f.write(f'# built {now} from the cell directories by pipeline/paw_datagen/ledger.py; do not edit\n')
    w = csv.DictWriter(f, list(rows[0]))
    w.writeheader()
    w.writerows(rows)
tmp.replace(RES / 'ledger.csv')
tmp.write_text(json.dumps(summary, indent=1))
tmp.replace(RES / 'ledger_summary.json')
print(json.dumps(summary, indent=1))
