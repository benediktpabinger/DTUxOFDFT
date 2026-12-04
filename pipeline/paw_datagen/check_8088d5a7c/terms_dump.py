"""Perturbation terms (vasp_side.perturbation_terms) of one cell's samples with the mldft tree it is run from.

  <tree>/.venv/bin/python terms_dump.py <cell_dir> <settings_vasp.json> <out.npz>
Run once with the running version (0bea0e1dc) and once with 8088d5a7c; compare_terms.py compares the two files.
"""
import inspect
import json
import sys
import time
from pathlib import Path

import numpy as np
from ase.data import chemical_symbols

from mldft.datagen.paw import vasp_side

cell_dir, settings, out = Path(sys.argv[1]), json.loads(Path(sys.argv[2]).read_text()), Path(sys.argv[3])
set_dir = cell_dir / "samples_whiten_v4f4s1"
names = [n for n in map(str, np.load(set_dir / "spec.npz")["names"]) if n != "zero"]
args = [cell_dir, set_dir, names]
if len(inspect.signature(vasp_side.perturbation_terms).parameters) == 4:
    cell = json.loads((cell_dir / "cell.json").read_text())
    args.append(vasp_side.potcars(settings, [chemical_symbols[z] for z in cell["atomic_numbers"]]))
t0 = time.time()
arrays = {}
for n, (DV, dvlm, vt, dH) in zip(names, vasp_side.perturbation_terms(*args)):
    arrays[f"{n}_DV"], arrays[f"{n}_vt"] = DV, vt
    arrays.update({f"{n}_dvlm_{a}": x for a, x in enumerate(dvlm)})
    arrays.update({f"{n}_dH_{a}": x for a, x in enumerate(dH)})
np.savez(out, seconds=time.time() - t0, **arrays)
print(out.name, len(names), "samples", f"{time.time() - t0:.0f} s")
