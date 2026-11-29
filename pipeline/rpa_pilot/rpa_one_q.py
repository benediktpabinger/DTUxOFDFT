"""RPA correlation at selected irreducible q-points only, to finish a run that hit its time limit.

GPAW 26 cannot restart an RPA run, but E_c = sum_q w_q E_c(q) and the log of the killed run already
holds E_c(q) for the finished q-points. This recomputes the missing ones on the same .gpw with the
same cutoffs, and combine_rpa_q.py adds the pieces up.
Usage: mpiexec -n 12 gpaw python rpa_one_q.py -- --cell cgap460_k3 --ecut 200 250 300 --q 13
       -> results/rpa_pilot/<cell>_q<i>_rpa.txt, <cell>_q<i>.json
"""
import argparse
import json
from pathlib import Path

import numpy as np
from ase.units import Hartree
from gpaw.mpi import world
from gpaw.xc.rpa import RPACorrelation

ROOT = Path(__file__).resolve().parents[2]
out = ROOT / 'results' / 'rpa_pilot'
parser = argparse.ArgumentParser()
parser.add_argument('--cell', required=True)
parser.add_argument('--ecut', type=float, nargs='+', required=True)
parser.add_argument('--q', type=int, nargs='+', required=True, help='indices into the irreducible q-points')
args = parser.parse_args()
tag = f"{args.cell}_q{'-'.join(map(str, args.q))}"
if len(tag) > 200:                                        # file names are limited to 255 characters
    tag = f'{args.cell}_q{args.q[0]}to{args.q[-1]}'

rpa = RPACorrelation(str(out / f'{args.cell}.gpw'), ecut=args.ecut, txt=str(out / f'{tag}_rpa.txt'))
calc = rpa                                        # RPACorrelation is an RPACalculator
full = calc.integral
all_q, all_w = full.ibzq_qc.copy(), full.weight_q.copy()
full.ibzq_qc, full.weight_q = all_q[args.q], all_w[args.q]
data = calc.calculate_all_contributions()
e_qi = data.energy_qi * Hartree                   # unweighted E_c(q) per cutoff, as printed in the log
if world.rank == 0:
    (out / f'{tag}.json').write_text(json.dumps({
        'cell': args.cell, 'ecut': args.ecut, 'q_index': args.q, 'q_c': all_q[args.q].tolist(),
        'weight_q_all': all_w.tolist(), 'ibzq_all': all_q.tolist(), 'E_c_q': e_qi.tolist()}, indent=2) + '\n')
