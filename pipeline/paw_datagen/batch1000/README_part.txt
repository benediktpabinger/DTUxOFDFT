Batch 2 (gap20 training set, 1000 cells of 54-64 atoms), @NAME@: @N@ complete cells
==================================================================================

@LABELS@  (+ .sha256)    labels only, as your guide lists:
    ledger.csv and batch1000/cells/<cell>/{cell.json, gs/gs.json, kmesh/*.json,
    labels/vf2_whiten_v4f4s1_n5/{labels.npz, qc.json}}
@NAME@_full_a.tar, @NAME@_full_b.tar  (+ .sha256)    full datagen output of the same cells, split in two halves:
    gap20_batch1000/{meta.json, raw/, paw/vasp_r2scan_rvv10_pw800_fd1mha/{config.yaml, settings_vasp.json, *.yaml,
    logs/, cells/<cell>/{gs/{wavecar, density.chgcar, gs.json, gs.npz, setups.npz}, kmesh/, samples_whiten_v4f4s1/,
    labels/, logs/}}}; unpack both into the same folder. Without the file queues.
@NAME@_code_versions.csv    the code each cell's pass 2 ran on.

Check with: sha256sum -c <file>.sha256

- Your bundle as handed over, preset gap20_vasp_r2scan_rvv10, samples.tag=whiten_v4f4s1, samples.n_soft=1, n_pert=5,
  VASP 6.5.1 oflabels-hybrid (foss/2025b). Cell names are the training-set index of your guide.
- Pass 1 (k-ladder, ground state, ground-state label) of all cells and pass 2 of the cells marked 0bea0e1dc ran on
  your 0bea0e1dc (2 Dec). Pass 2 of the cells marked 8088d5a7c ran on your 8088d5a7c (4 Dec). Before switching we
  reran pass 2 of two cells (gap20_00714_SACADA, gap20_02484_Crystalline_RSS) with 8088d5a7c: samples and labels
  equal the 0bea0e1dc ones to relative 3e-9 at most.
- One cell (gap20_05579, dataset id 676) went through pass 2 twice in parallel on 3 Dec by a queue mix-up on our
  side; its files are from whichever run wrote last. Tell us if you want it recomputed.
- More parts follow as the batch finishes; each part holds only complete cells, so a part never changes.
