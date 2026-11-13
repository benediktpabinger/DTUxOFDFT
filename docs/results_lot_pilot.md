# Level-of-theory pilot on carbon: status 2026-11-10 (morning)

**Headline (2026-11-10):** the triplet RPA reference is in. RPA puts the vacancy at **7.89 eV** and the
split interstitial at **12.28 eV** (64-atom cells, 150/200 eV extrapolation, 3 h each on a 4 TB
xeon32el9 node with 32 ranks, 490 GB peak). Every semilocal candidate is 1.3–1.4 eV too low on the
vacancy and 0.5–0.9 eV too low on the split interstitial; HSE06+MBD closes about half of the vacancy
gap (7.21) and none of the split gap (11.39). Caveats before this is quoted as "the answer": 64-atom
cell (triplet finite-size correction pending), two-point cutoff extrapolation, no independent RPA
cross-check yet (the VASP low-scaling route ran for diamond2 but needs work for graphite/64-atom cells).

Purpose: find a level of theory (LOT) that represents carbon well enough to relabel / extend
C-GAP-20U, by comparing candidate functionals against a high-level reference on a few
discriminating structures. Numbers come from `results/rpa_pilot/*.json` and
`results/lot_compare/*.json` via `pipeline/lot_compare/summarise.py` (`summary.csv`).

## Structures and settings (identical for every LOT)

| Observable | Cells | k-mesh |
|---|---|---|
| Vacancy formation energy, E_f(vac) = E(63) − 63/64·E(64) | 2×2×2 conventional diamond, 64/63 atoms | 2×2×2 Γ-centred |
| Split-interstitial formation energy, E_f(split) = E(65) − 65/64·E(64) | 64/65 atoms, ⟨100⟩ dumbbell | 2×2×2 |
| Graphite exfoliation per atom = [E(d = 10 Å) − E(d = 3.355 Å)]/4 | AB graphite, 4 atoms, a = 2.464 Å | 8×8×6 / 8×8×2 (RPA also 12×12×9 / 12×12×3) |
| Diamond − graphite per atom | 2-atom diamond (a = 3.567 Å) vs graphite | 10×10×10 / 8×8×6 |

Defect geometries: relaxed at PBE in VASP (fixed cell, ISYM=0, random 0.02 Å kick, fmax 0.02 eV/Å),
once spin-paired and once spin-polarised (triplet), then used unchanged for every LOT. Plane waves
600 eV, Gaussian smearing (GPAW Fermi 0.01 eV / VASP 0.05 eV), PAW. RPA: GPAW 26.7, EXX + ACFDT-RPA
correlation on PBE orbitals, 16 frequencies, cutoff extrapolation E_c = E_∞ + A·ecut^(−3/2) over
150/200 eV for the 64-atom cells (memory-limited) and 200–350 eV for the small cells. Candidates:
VASP 6.6.1, PAW_PBE C, same cutoffs/k/smearing. The 2-atom diamond and the graphite cells are
spin-paired for every LOT (closed-shell); "spin-paired" vs "triplet" refers to the defect cells only.

## Results (eV)

| LOT | E_f(vac) spin-paired | E_f(vac) triplet | E_f(split) spin-paired | E_f(split) triplet | exfoliation/atom | diamond − graphite/atom |
|---|---|---|---|---|---|---|
| RPA@PBE (GPAW) | 8.22* | **7.89** | 12.86* | **12.28** | 0.064 (8×8×6) / 0.077 (12×12×9) | −0.024 / −0.022 |
| PBE (VASP; GPAW agrees to 0.01) | 6.61 | 6.45 | 12.01 | 11.64 | −0.013 | 0.118 |
| optB88-vdW (C-GAP-20U labels) | 6.61 | 6.45 | 12.15 | 11.79 | 0.070 | 0.100 |
| PBE+MBD | 6.73 | 6.57 | 11.78 | 11.41 | 0.046 | 0.048 |
| PBE+MBD-NL | 6.75 | 6.58 | 11.76 | 11.40 | 0.049 | 0.044 |
| SCAN+rVV10 | 7.15 | 6.55 | 12.36 | 11.40 | 0.052 | 0.063 |
| r²SCAN+rVV10 | 7.04 | 6.57 | 12.39 | 11.54 | 0.060 | 0.068 |
| HSE06+MBD | – | 7.21 | – | 11.39 | 0.049 | −0.016 |
| GAP-20 paper (optB88-vdW, 216 atoms, spin-paired) | 6.6 | – | 11.4 | – | – | – |

\* spin-paired defect cells are metallic (see below); these RPA values are not converged quantities.
Candidates on the triplet cells use the VASP ISPIN=2 relaxed geometries; the triplet RPA uses the same
geometries (GPAW ground state, magnetic moment 2.00 μB in both codes).

Finite-size at PBE, 216-atom minus 64-atom cell (both relaxed with ISYM=0): spin-paired
E_f(vac) +0.24 eV, E_f(split) −0.36 eV. These shifts are dominated by k-sampling of the half-filled
defect band, not by image interaction. Triplet (the cells that matter): vacancy +0.08 eV, split
interstitial −0.34 eV at PBE; the same shift comes out of optB88-vdW, PBE+MBD, PBE+MBD-NL and
r²SCAN+rVV10 single points on the PBE geometries to within 0.01 eV (vacancy) / 0.015 eV (split).
Applied to RPA: vacancy 7.97 eV, split interstitial 11.94 eV. The r²SCAN+rVV10 and MBD-NL runs on the
215-atom triplet vacancy did not finish in 24 h and were not repeated.

k-convergence: at the GGA level 8×8×6 graphite / 10³ diamond is converged to ~1 meV/atom for both
graphite observables (checked at 16×16×12 / 20³). At the RPA level the exfoliation energy still moves
by +13 meV/atom from 8×8×6 to 12×12×9 (semimetal; RPA converges slowly in k), while the
diamond − graphite difference is stable (−24 → −22 meV/atom). Quote RPA exfoliation as ≥ 0.077 with a
denser-mesh check outstanding.

Cost on one xeon24 node: PBE 64-atom single point 40 s; meta-GGA+rVV10 ~3 min; MBD adds seconds;
HSE06+MBD 64-atom 0.5–11 h. RPA (GPAW): 64-atom spin-paired cell 77 min EXX + ~35 min per irreducible
q-point at 150/200 eV (4–8 q), peak memory 300–390 GB → xeon40 nodes. Spin-polarised cells need
~490 GB (memory scales with ranks per node × bands × spins, and q ≠ 0 doubles it); the only
policy-compliant place for them is the 4 TB `xeon32el9` partition (32 ranks, `--mem` ≥ 700 GB
required, 4 nodes), where each triplet cell took 3 h. Four attempts on xeon40 nodes failed (OOM at
q ≠ 0, or killed for using 8 of 40 cores). VASP's low-scaling RPA (`ALGO=ACFDTR`) was set up as an
alternative (`pipeline/lot_compare/run_vasp_rpa.py`): it reproduces the diamond2 RPA correlation energy
to 0.1 eV/atom, but the exact-diagonalisation step (NBANDS = all plane waves) ran out of memory for
the 64-atom cells on 256 GB nodes and the graphite (semimetal) RPA step gave nonsense; parked.

## What the table says

- Dispersion (graphite exfoliation): PBE unbound; every vdW-corrected candidate 46–70 meV/atom; RPA
  64–77 (k-dependent), literature RPA 48–62, experiment 31–52. Does not discriminate between the
  vdW-corrected candidates at this level.
- Diamond vs graphite: PBE +118 meV/atom, MBD/rVV10 functionals +44 to +68, HSE06+MBD −16,
  RPA −22 to −24; experiment ≈ +25 (graphite more stable). Both high-level methods put diamond
  *below* graphite at fixed experimental geometries without zero-point energy; the ZPE difference
  (diamond higher) is of the order of the discrepancy, so this column needs ZPE before being judged.
- Defects, spin-paired: candidates spread over 0.5 eV (vac) / 0.6 eV (split). Much of this spread is
  the metallic-state artefact: on the **triplet** cells the semilocal candidates agree within 0.13 eV
  (vac 6.45–6.58) and 0.39 eV (split 11.40–11.79).
- Hybrid vs semilocal on the triplet vacancy: HSE06+MBD 7.21 vs 6.45–6.58 — a 0.65 eV effect of
  reduced self-interaction on the dangling bonds. On the split interstitial HSE06+MBD (11.39) sits
  inside the semilocal pack.
- Triplet RPA: vacancy 7.89, split 12.28. The methods fall into three tiers by cost and role:
  tier 1 reference (RPA, 3 h per 64-atom cell on a 4 TB node), tier 2 hybrid (HSE06+MBD, 0.5–11 h per
  cell: usable on a subset, not on the whole set, and not independent enough of the candidates to be a
  reference), tier 3 scalable candidates (seconds to minutes per cell). Distance from RPA on the two
  defects (vac / split, eV), tier 3: optB88-vdW −1.44 / −0.49; r²SCAN+rVV10 −1.32 / −0.75; PBE+MBD-NL
  −1.31 / −0.88; PBE −1.44 / −0.64 — no scalable candidate within 0.5 eV on both. Tier 2 HSE06+MBD:
  −0.68 / −0.89, i.e. half of the vacancy gap recovered, none of the split gap. The vacancy (dangling
  bonds) is the harder case and only exact exchange helps there. Finite-size corrections at PBE
  (triplet): vacancy +0.08, split −0.34 eV, which brings the split-interstitial gaps to tier 3 down to
  0.2–0.5 eV if applied to RPA.
- The RPA ⟶ semilocal gap is similar for the spin-paired cells (8.22/12.86 vs 6.6–7.2/11.8–12.4), so
  it is not an artefact of the spin treatment, though the spin-paired RPA values themselves are not
  converged quantities.

## Problem found: spin-paired defect cells are metallic

In the spin-paired treatment the dangling-bond states of the vacancy, and the defect band of the
split interstitial, cross the Fermi level (VASP occupations 0.67/0.66 on the vacancy's degenerate
states; GPAW "No gap" for both). Consequences: k-sampling dependence (PBE E_f(split) 12.01 → 12.26 eV
from 2×2×2 to 4×4×4 k), large and unphysical finite-size shifts, and EXX/RPA on fractionally occupied
states that are not converged quantities. Spin-polarised PBE gives triplets (2.0 μB) for both
defects, gapped and k-converged (E_f(split) 11.64 at both meshes), 0.16 / 0.36 eV below the spin-paired
values. The real diamond vacancy is a triplet. The C-GAP-20U labels were computed spin-paired.

## Decisions to take (proposals, not taken)

1. Reference LOT: RPA@PBE vs HSE06+MBD vs literature DMC. Both rows are in the table.
2. Spin treatment for the defects: triplet (physical, gapped, k-converged) versus spin-paired (what the
   dataset labels use, but metallic and not a valid RPA target). Proposal: triplet for the reference and
   all candidates; the dataset's spin-paired convention is a separate issue for relabelling.
3. Supercell: 64 atoms for RPA with a PBE 64→216 correction on the triplet cells (pending).
4. RPA cutoff extrapolation from two points (150/200 eV): shifts absolute E_c by 14 meV/atom; cancels in
   formation energies to first order. Could be checked with VASP's low-scaling RPA at higher cutoff.
5. Observables: nothing yet from amorphous/liquid carbon (half of C-GAP-20U by atoms). Candidate
   addition: 3–5 amorphous 64-atom snapshots at the final stage. ZPE for the diamond − graphite column.
6. RPA k-mesh for graphite (exfoliation not converged at 12×12×9).

## Reproduction

- RPA: `pipeline/rpa_pilot/pilot.sh` (stages relax/gs/diag/rpa, `cell_rpa.py`), cells in `pipeline/cells.py`
  (`vacancy63s` = triplet vacancy from the VASP ISPIN=2 relaxation).
- Candidates: `pipeline/lot_compare/vasp_job.sh "<cell>:<xc>[:flags]"`, `run_vasp.py`.
- Table: `python pipeline/lot_compare/summarise.py` → `results/lot_compare/summary.csv`.
