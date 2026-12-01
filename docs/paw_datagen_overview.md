# PAW data generation for orbital-free DFT: overview

Written 2026-12-01 as a briefing for someone (or an agent) who has to explain the pipeline. It is compiled from the
pipeline's own documentation and config files, not from a line-by-line reading of the code. Sources are listed at
the end; where this text and the sources disagree, the sources are right.

## Purpose

The goal is training data for a machine-learned orbital-free DFT (OF-DFT) model for carbon. Ordinary Kohn-Sham DFT
needs orbitals; OF-DFT works with the electron density alone, which is cheaper for large systems, but it needs a
functional F[n] for the kinetic plus exchange-correlation energy that nobody knows in closed form. The Heidelberg
group (Marc Ickler, Fred Hamprecht, Tobias Rieger) learn that functional from Kohn-Sham reference calculations.
The data generation produces, for each carbon structure, pairs of (density, value of F, gradient of F with respect
to the density). The code is Marc's `mldft` package (module `mldft.datagen.paw`), handed over on 2026-11-30.

## What is computed, per structure

1. **Prepare the cell.** The structure is reduced to a standard cell; the FFT grid and the candidate k-meshes are
   fixed (`cell.json`).
2. **Ground state with a k-mesh ladder.** A normal self-consistent Kohn-Sham calculation in VASP, repeated on
   successively finer k-meshes (spacings 0.44, 0.31, 0.22 per Angstrom, 2 pi included). The coarsest mesh is kept if
   its free energy agrees with the next finer one within 1 meV/atom; cells with a band gap below 0.1 eV need the
   following pair to agree too. If nothing agrees, the finest mesh is kept and the remaining difference is recorded
   (`kmesh_err_mev_atom`). Along directions with more than 4.5 Angstrom of vacuum only one k-point is used.
   The test steps run with loose convergence; the chosen mesh is then converged tightly and also gives forces and
   stress. The final run is done without point-group symmetry (or repeated tightly when the cell has no symmetry
   beyond identity and inversion), because the later perturbed calculations cannot use symmetry either.
3. **Perturbed samples.** One density per structure is not enough to learn a functional and its gradient. So the
   pipeline adds small, smooth changes dv to the external potential and solves the Kohn-Sham problem again in
   v_ext + dv. Each solution is a new, exact (density, F) pair close to the ground state. Because r2SCAN depends on
   the orbital kinetic-energy density, these are full self-consistent calculations (`replay: scf`), not the cheaper
   fixed-potential "replays" that the pipeline uses for PBE. Default is 10 perturbations per structure (`n_pert`).
   The perturbations are chosen by the `whiten_v4f4` recipe: a cheap approximate model of the energy's curvature
   (a "surrogate Hessian", built with PySCF from the ground-state fit) is used to pick perturbation directions and
   sizes so that the samples spread evenly over soft and stiff directions of the density. That whitening step is the
   PySCF part of the workflow and is the reason pass 2 needs pass 1 first.
4. **Labels.** The valence density of every sample is projected onto a basis of atom-centred Gaussian functions
   (label basis `vf2`), with the frozen core electrons of the PAW potential treated as a fixed background
   (`core_vasp_v2`). From the VASP energy terms the pipeline computes F = T_s + E_xc (kinetic plus
   exchange-correlation energy; with smearing it is the Mermin free-energy version T_s - TS + E_xc) and its gradient
   with respect to the density coefficients. Output: `labels.npz` plus a quality report `qc.json`.
5. **Quality gates.** A structure fails if, for example, the core charge on the grid is off by more than 1e-3
   electrons, or a recomputation of the unperturbed state ("zero replay") does not reproduce the ground-state energy
   to 1e-8 Ha/atom, or a perturbed run shows a spurious deep eigenvalue.

## Two passes

- **Pass 1** (`n_pert=0`): steps 1, 2 and the labels of the ground state only.
- **Pass 2** (`scf=false n_pert=N`): steps 3 to 5 on structures that already have a ground state.

Every output is written atomically and skipped if it exists, so a resubmitted job resumes. Work is distributed
through a file-based queue in the output directory; several nodes can work on the same queue.

## Physics settings of our run (preset `gap20_vasp_r2scan_rvv10`)

| Setting | Value |
|---|---|
| Code | VASP 6.5.1 with Marc's `oflabels` patch (extra tags: read a perturbation, dump the density, density-based stop criteria) |
| Functional | r2SCAN + rVV10, self-consistent (b = 11.95, c = 0.0093) |
| Spin | restricted (ISPIN = 1); an optional "spin gate" that flags magnetic cells exists but is switched off |
| Potential | standard carbon PAW, `PAW_PBE C 08Apr2002` |
| Cutoff | 800 eV, PREC Accurate, LASPH on, LREAL off |
| Smearing | Fermi-Dirac, 1 mHa = 0.0272 eV |
| k-mesh | ladder as described above |
| SCF | ALGO Normal, density-residual stop 1e-8, EDIFF 1e-10, one band at a time (NSIM = 1), symmetry tolerance 1e-8 |

These are deliberately the same conventions as Heidelberg's Materials Project dataset, so the carbon labels can be
merged with it.

## Our setup on Niflheim

- Code: `~/opt/paw_datagen/mldft` (Python environment in `.venv`) and `~/opt/paw_datagen/vasp.6.5.1` (patched VASP).
- Job scripts: `pipeline/paw_datagen/run.sh` (run), `build.sh` (build), `progress_figure.py`.
  `run.sh` starts 16 workers with 6 MPI ranks each on one 96-core epyc node, has a watchdog that stops the job when
  the node is over- or under-loaded, and can top up idle worker slots from a second selection.
- Structures: `data/paw_datagen/gap20_fit500/raw`, 500 structures. They are taken from the full 17,525-structure
  archive of the original GAP-20 paper (`Carbon_Data_Set_Total.xyz`), not from the 6,088-structure training file,
  so the ids (`gap20_01368_...`, the frame number in that archive) do not match our `cgap` numbers.
- Output: `data/paw_datagen/gap20_fit500/paw/vasp_r2scan_rvv10_pw800_fd1mha/cells/<id>/` with `cell.json`,
  `kmesh/`, `gs/`, `samples_whiten_v4f4/`, `labels/`, `logs/`.
- The work is split between Benedikt and Marc (`pipeline/paw_datagen/split/`).
- State on 2026-12-01: 259 structures have a ground state; pass 2 is running.

## What we checked ourselves (2026-12-01)

- The k-mesh rule holds in energy: structures kept on the coarse mesh agree with the finest mesh to about
  1 meV/atom (130 structures checked). Forces were only compared on three structures (about 0.02 eV/A).
- Compared with our separate settings tests, the datagen is on the safe side for cutoff, smearing and SCF
  convergence. It shares two open questions with all our runs: restricted spin (up to 35 meV/atom and 0.76 eV/A on
  chain-rich, defect and low-density cells with r2SCAN) and the standard instead of the hard carbon potential
  (up to 18 meV/atom in relative energies).

## Things worth asking about

- Why a learned functional needs perturbed densities and gradients, and what "whitening" achieves.
- What the Mermin free-energy label means with Fermi-Dirac smearing.
- How the frozen core and the Gaussian label basis enter, and why the labels are valence-only.
- What restricted spin means for the labels of magnetic carbon structures.

## Sources

- `~/opt/paw_datagen/mldft/mldft/datagen/paw/README.md` (method, stop rules, file layout, QC)
- `~/opt/paw_datagen/mldft/mldft/datagen/paw/GAP20_R2SCAN_RVV10.md` (the carbon guide)
- `~/opt/paw_datagen/mldft/configs/datagen/preset/gap20_vasp_r2scan_rvv10.yaml`
- `~/opt/paw_datagen/vasp.6.5.1/oflabels/SPEC.md` (the VASP patch)
- `data/paw_datagen/gap20_fit500/paw/vasp_r2scan_rvv10_pw800_fd1mha/config.yaml` and `settings_vasp.json`
- `pipeline/paw_datagen/run.sh`, `pipeline/lot_compare/datagen_kmesh_check.py`
