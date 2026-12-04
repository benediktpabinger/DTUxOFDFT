# PAW data generation: open points

Running list of loose ends, questions for Marc and decisions taken. New items go at the end of their section with the
date; resolved items move to the last section with what was decided. Numbers are from `results/paw_datagen/ledger.csv`
on the date given.

## Questions for Marc

1. **k-points not converged (2026-12-02).** 27 of our 263 batch-1 structures still differ by more than the ladder's
   1 meV/atom between the two densest meshes (median 2.3, largest 29 meV/atom): 7 crystalline bulk, 7 defects,
   6 SACADA, 5 nanotubes, 2 crystalline RSS. The tool keeps the densest mesh and records the error
   (`kmesh_err_mev_atom`). 19 of them are complete and in the export. Keep as they are, recompute finer, or leave out?
2. **C2 dimer (2026-12-01).** `gap20_08956_Dimer` (overlap structure): the ground state without symmetry stalls at a
   residual of about 1e-5 against 1e-8 and fails after 500 iterations. Other recipe, or drop it?
3. **Two fullerenes (2026-12-02).** `gap20_10057_Fullerenes` (32 atoms) and `gap20_10532_Fullerenes` (40 atoms), grid
   192^3, Gamma only: 63 to 69 SCF iterations in 7 hours on 6 cores, never finished; every restart starts over.
   Would need a node each (KPAR=1, more ranks), which conflicts with the shared `settings_vasp.json` while other jobs
   use the folder. Worth it?
4. **Names of batch 1 (2026-12-02).** Our batch-1 folders are named after `gap20_id` in his fit500 `index.csv` (the
   `frame` number), not after the training-set index that his guide prescribes and that batch 2 uses. Which names
   does his half of batch 1 use? It matters twice: 11 names occur in both batches for different structures, and the
   perturbation seed is derived from the name, so overlap samples match one to one only with identical names.
   Nothing is renamed until he answers.
5. **Slow Python steps on 54-64 atom cells (2026-12-02).** Measured on batch 2 with 12 cores per structure:
   ground-state label 43 to 77 min, choosing the perturbations (whiten) 85 min and more, preparing the perturbations
   in `vasp_side replay` about 63 min, final label 53 min; VASP in comparison 26 to 55 min for the k-ladder and ground
   state, 3 min for the zero replay, 6 min per perturbation. Is that what he sees? Any faster setting?
6. **One thread in `vasp_side replay` (2026-12-02).** The preparation of the perturbations (`perturbation_terms`) runs
   on one thread here because the job exports `OMP_NUM_THREADS=1` as his guide recommends. Does he export it in his
   own job scripts? Is it safe to give that process more threads? We keep 1 until he says so.
   **Answered by his 8088d5a7c (2026-12-04):** the replay child takes `pyscf_threads`, the terms are rewritten.
   Checked on gap20_00714 and gap20_02484 (`pipeline/paw_datagen/check_8088d5a7c/`): terms 37-48 min -> 30 s, and a
   full pass 2 rerun (whiten, replay with 5 VASP SCFs, label) gives samples and labels equal to the saved ones to
   relative 3e-9 at most. Whitening is untouched by it and is now the longest step (question 5 still open for it).
7. **Launcher under SLURM (2026-12-02).** His guide suggests the launcher without `-np` under SLURM; with our
   whole-node jobs that would give every structure all 96 ranks. We keep `-np` explicit.
8. **Full output for storage (2026-12-02).** Does he want a copy of everything (WAVECAR, CHGCAR, samples, logs):
   about 75 GB for batch 1, about 265 GB expected for batch 2? If so, an upload location reachable by SSH from
   outside Heidelberg.
9. **24-hour step limit (2026-12-03).** `step_timeout_s: 86400` covers the whole replay step of a structure. Four
   48-atom batch-1 cells (about 2 h per perturbation, 10 perturbations) ran into it and were marked failed with 4 to 7
   samples saved; requeued by hand, they continue with the missing samples. Raise the limit for such cells?
10. **10 instead of 5 perturbations for batch 2 (2026-12-03).** On the 54-64 atom cells the Python steps are a fixed
   cost per structure (about 3.4 of 3.9 h in pass 2) and a perturbation costs 6 min of VASP. Estimated: 10
   perturbations take about 10 % longer per structure and give 11 instead of 6 samples. Does he want that, and with
   which `samples` settings (his batch-2 recipe is `whiten_v4f4s1`, `n_soft=1`, `n_pert=5`)? To decide before pass 2
   runs at scale.

## Open on our side

- **Disk (2026-12-03, 04:20): batch 2 does not fit.** The 125 structures with a finished ground state take 422 MB
  on average (up to 1.4 GB), not the 265 MB of the first two: cells that need the denser k-meshes have much larger
  wavefunction files. Projection for 1,000: about 420 GB plus about 30 GB from pass 2 and about 55 GB for structures
  in flight. Used 812 of 1,000 GB (soft), hard limit 1,200 GB. At about 14 GB per hour the soft limit is reached
  around 17:00 on 2026-12-03. All datagen data are kept (Benedikt's decision), so about 250 GB must be freed
  elsewhere, or the output must move to `/home/scratch3`, or pass 1 has to pause.
- **Admins.** Ask what load range they tolerate; a folder on `/home/scratch3` would lift the quota limit for the
  datagen.
- **Batch 1 remainder.** 19 structures in pass 2 on one node, mostly 48-atom defect cells at about 2 h per sample.
- **Watchdog limits** for pass 2 (below 50 % for 30 min, below 35 % for 10 min) were set by Claude during the night
  of 2026-12-02; not yet confirmed by Benedikt.
- **Sent to Marc.** 57 full label sets and 239 ground-state label sets on 2026-12-01 (superseded). 2026-12-04 15:45:
  batch 1 labels, 260 cells (`benni_batch1_labels_20261204_1542.tar.gz` + `.sha256` + README), FileSender transfer
  153475 to Marc and Tobias, expires 12 Dec. Waiting for their confirmation. Next: batch 1 full output (79 GB) if
  they want it, batch 2 in parts.

- **Pass 2 with one thread empties nodes (2026-12-03).** Structures that start pass 2 together reach the one-thread
  step together: a pure pass-2 node fell to load 8 of 96 and was stopped by the watchdog (23:41), the first test
  node to 31-45 (stopped 01:33). Workaround without touching the calculation: mixed nodes, 5 slots pass 1 and 3 slots
  pass 2 (`SLOTS=8`, main selection with 5 workers, top-up with the pass-2 selection); they run at load 50 to 85.
- **Batch 2 status of the scale-up (2026-12-03, 02:00).** Pass 1 on five nodes plus the pass-1 slots of five mixed
  nodes; pass 2 only in the 15 mixed slots until Marc has answered questions 5, 6 and 10.

- **One structure worked on by two nodes at once (2026-12-03).** `gap20_05579_Amorphous_Bulk` (batch 2, id 676) was in
  two pass-2 queues: `p2_test_b` (node e059, claimed 00:10) and `test8` (node e026, claimed 01:45). Cause: Claude
  had set its `test8` entry aside in a `parked/` folder; a drained queue re-adds every cell of its selection without
  outputs when a new process joins. The second worker replaced `p002.npz` at 05:40 while the first read it in its
  label step, which failed with "Stale file handle"; the second worker carries on to the labels. Both ran the same
  perturbations from the same `spec.npz` and `zero.npz`, so the samples are equivalent, but they come from two runs.
  If strict provenance matters, recompute pass 2 of this one structure. Rule since then: a structure is only ever in
  one selection file; no entries are moved between queues whose selections overlap.

## Decided

- **2026-12-03: datagen output moves to scratch3.** `/home/scratch3/s242862/` is Benedikt's own folder (since June
  2026, quota 1,000 GB). Batch 1 (`gap20_fit500`, 76 GB, 13,692 files) was copied to
  `/home/scratch3/s242862/ofdft_paw_datagen/gap20_fit500`, compared with the original by checksum (rsync -c, no
  difference), and `data/paw_datagen/gap20_fit500` is now a link to it; the home copy is removed. Batch 2 is to follow
  during a clean pause. Scratch is presumably not backed up: label archives stay in `data/paw_datagen/export` in home.
- **2026-12-03: home may go over the 1,000 GB soft limit; jobs are stopped at 1,150 GB** (hard limit 1,200 GB).

- **2026-12-02: no deviations from Marc's settings.** Thread count stays 1, nothing is renamed, no change to how the
  data are produced unless it comes from Marc. The option `PYTHREADS` in `run.sh` exists but is off.
- **2026-12-02: all datagen data are kept**, wavefunctions and densities included.
- **2026-12-02: batch 2 stays in its own data directory** (`data/paw_datagen/gap20_batch1000`), separate from batch 1.
