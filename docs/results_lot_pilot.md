# Level-of-theory pilot on carbon: status 2026-11-07

Purpose: find a level of theory (LOT) that represents carbon well enough to relabel / extend
C-GAP-20U, by comparing candidate functionals against a high-level reference on a few
discriminating structures. Numbers below come from `results/rpa_pilot/*.json` and
`results/lot_compare/*.json` via `pipeline/lot_compare/summarise.py` (`summary.csv`).

## Structures and settings (identical for every LOT)

| Observable | Cells | k-mesh |
|---|---|---|
| Vacancy formation energy, E_f(vac) = E(63) − 63/64·E(64) | 2×2×2 conventional diamond, 64/63 atoms | 2×2×2 Γ-centred |
| Split-interstitial formation energy, E_f(split) = E(65) − 65/64·E(64) | 64/65 atoms, ⟨100⟩ dumbbell | 2×2×2 |
| Graphite exfoliation per atom = [E(d = 10 Å) − E(d = 3.355 Å)]/4 | AB graphite, 4 atoms, a = 2.464 Å | 8×8×6 / 8×8×2 |
| Diamond − graphite per atom | 2-atom diamond (a = 3.567 Å) vs graphite | 10×10×10 / 8×8×6 |

Geometries: defect cells relaxed at PBE (GPAW, fixed cell, fmax 0.02 eV/Å), then used unchanged
for every LOT. Plane waves 600 eV, Gaussian smearing (GPAW Fermi 0.01 eV / VASP 0.05 eV), PAW,
spin-paired throughout (to match the C-GAP-20U labels). RPA: GPAW 26.7, EXX + ACFDT-RPA
correlation on PBE orbitals, 16 frequencies, cutoff extrapolation E_c = E_∞ + A·ecut^(−3/2)
over 150/200 eV for the 64-atom cells (memory-limited) and 200–350 eV for the small cells.
Candidate functionals: VASP 6.6.1, PAW_PBE C, same cutoffs/k/smearing.

## Results (eV)

| LOT | E_f(vac) | E_f(split) | exfoliation/atom | diamond − graphite/atom |
|---|---|---|---|---|
| RPA@PBE (GPAW) | 8.22* | 12.86* | 0.064 | −0.024 |
| PBE (GPAW / VASP) | 6.62 / 6.61 | 12.00 / 12.01 | −0.013 | 0.118 |
| optB88-vdW (C-GAP-20U labels) | 6.61 | 12.15 | 0.070 | 0.100 |
| PBE+MBD | 6.73 | 11.78 | 0.046 | 0.048 |
| PBE+MBD-NL | 6.75 | 11.76 | 0.049 | 0.044 |
| SCAN+rVV10 | 7.15 | 12.36 | 0.052 | 0.063 |
| r²SCAN+rVV10 | 7.04 | 12.39 | 0.060 | 0.068 |
| HSE06+MBD | (not run, ~1 day/cell) | – | 0.049 | −0.016 |
| GAP-20 paper, optB88-vdW, 216 atoms | 6.6 | 11.4 | – | – |

\* unreliable, see "Problem" below.

Cross-check: GPAW and VASP PBE agree to 0.01 eV on both formation energies (different PAW sets).

Cost (one xeon24 node unless stated): PBE 64-atom single point 40 s; meta-GGA+rVV10 ~3 min;
MBD adds seconds. RPA 64-atom cell: 77 min EXX + ~3 h per irreducible q-point at 150–250 eV
(4 q for the perfect cell, 6–8 for the defects); peak memory 370–390 GB, i.e. only xeon40 nodes
and only with the 200 eV cutoff for the defect cells. ≈ 15–25 node-hours per cell.

## What the table says so far

- Dispersion: plain PBE does not bind graphite; every vdW-corrected functional gives 46–70 meV/atom
  against RPA 64 meV/atom (literature RPA 48–62, experiment 31–52). Not discriminating at this level.
- Diamond vs graphite: PBE +118 meV/atom (diamond far too unstable), MBD/rVV10 functionals 44–68,
  RPA −24 (diamond *below* graphite), HSE06+MBD −16; experiment ≈ +25. The graphite k-mesh (8×8×6,
  semimetal) is not demonstrated converged; this column needs a k-convergence check before use.
- Defects: the candidates spread over 0.5 eV (vacancy) and 0.6 eV (split), i.e. the functional choice
  matters at the level the GAP-20 figure cares about. The RPA row cannot yet adjudicate (next section).

## Problem: spin-paired defect cells are metallic

In the spin-paired treatment the dangling-bond states of the vacancy, and the defect band of the
split interstitial, cross the Fermi level (VASP occupations 0.67/0.66 on the vacancy's degenerate
states at some k-points; GPAW reports "No gap" for both). Consequences:

- The spin-paired formation energies are k-sampling dependent: PBE E_f(split) goes 12.01 → 12.26 eV
  from 2×2×2 to 4×4×4 k; E_f(vac) 6.61 → 6.67.
- EXX and RPA on fractionally occupied, metallic 64-atom cells with 2×2×2 k are not converged, so
  the RPA defect values (8.22, 12.86) are not usable as reference.
- The "finite-size" 216-cell run was also contaminated: VASP relaxed it with symmetry on, so it
  stayed on the symmetric saddle (E_f(vac) 7.04 vs 6.61) — that is a relaxation artefact, not image
  interaction. Kept as `*_pbe_sym.json`; rerun with ISYM=0 and a random kick is queued.

Spin-polarised PBE fixes the physics: both defects become triplets (magnetic moment 2.0 μB),
E_f(vac) = 6.45 eV (2×2×2) / 6.50 (4×4×4), E_f(split) = 11.65 at both meshes — i.e. gapped,
k-converged, and 0.16 / 0.36 eV below the spin-paired values. The real diamond vacancy is a triplet.

## Decisions to take (proposals, not taken)

1. Reference LOT: RPA@PBE vs HSE06+MBD vs literature DMC. RPA is a different class of theory from all
   candidates; HSE06+MBD shares their construction. Both rows are in the table.
2. Spin treatment for the defects: spin-polarised (physical, gapped, k-converged; needs the RPA cells
   redone spin-polarised, ≈ 2 × 20 node-hours, memory ×2) versus spin-paired (what the dataset labels
   use, but metallic and not a valid RPA target). Proposal: spin-polarised for the reference and all
   candidates; note the dataset's spin-paired convention as a separate issue for relabelling.
3. Supercell: 64 atoms for RPA with a PBE 64→216 correction, pending the ISYM=0 rerun.
4. RPA cutoff extrapolation from two points (150/200 eV): shifts absolute E_c by 14 meV/atom; cancels
   in formation energies to first order. Could be checked with VASP's low-scaling RPA at higher cutoff.
5. Observables: nothing yet from amorphous/liquid carbon (half of C-GAP-20U by atoms). Candidate
   addition: 3–5 amorphous 64-atom snapshots at the final stage.
6. Which k-mesh for graphite (semimetal) before the diamond−graphite column is quoted.

## Reproduction

- RPA: `pipeline/rpa_pilot/pilot.sh` (stages relax/gs/diag/rpa, `cell_rpa.py`), cells in `pipeline/cells.py`.
- Candidates: `pipeline/lot_compare/vasp_job.sh "<cell>:<xc>[:flags]"`, `run_vasp.py`.
- Table: `python pipeline/lot_compare/summarise.py` → `results/lot_compare/summary.csv`.
