# PAW data generation: where the data goes

How the output of the OF-label data generation is stored, shipped and kept, and where everything is right now.
The process part is agreed with Benedikt (2026-12-04); the inventory part is rebuilt from disk by
`pipeline/paw_datagen/inventory.py`.

## The process

Every batch goes through the same four stages. Each stage has a fixed place for the data.

| Stage | What happens | Where the full output is |
|---|---|---|
| 1. Running | the cluster computes | scratch3 only |
| 2. Finished | all structures done (or given up, with the reason in the ledger) | scratch3 |
| 3. Shipped | labels and full output sent to Marc; full output parked on O: and checked | scratch3 + Marc + O: |
| 4. Slimmed, only if scratch3 gets tight | wavefunctions removed from scratch3, everything else stays | scratch3 without wavefunctions + Marc + O: complete |

### Rules

1. **Home never holds raw output.** Home holds code, scripts, notes and the small label archives only.
2. **New batches write to scratch3 from the start.**
3. **Nothing is deleted** until it exists in two other places, each checked, and Benedikt has said yes.
4. **Large batches are shipped in parts** (for example every 100 finished structures). A part holds only finished
   structures, so a shipped part never changes.
5. **Every shipment is recorded** in `results/paw_datagen/shipments.csv`, every parked copy in
   `results/paw_datagen/parked.csv`, and each structure's row in the ledger names the label archive it went out in.
6. **One batch per folder, everywhere.** Batch 1 and batch 2 number their structures differently (11 names clash),
   so they are never merged into one folder, here or at Marc's.

### The places

| Place | Path | Size | Jobs can use it | Backed up | Holds |
|---|---|---|---|---|---|
| Home | `~/OFDFT` | 1,000 GB soft, 1,200 GB hard | yes | yes | code, scripts, notes, label archives |
| scratch3 | `/home/scratch3/s242862/ofdft_paw_datagen/` | 1,000 GB soft | yes | probably not | full output of running and recent batches (working copy) |
| O: drive (DTU Energy) | `O:\Sections\ASM - Atomic Scale Materials Modelling\bepab_niflheim_archive` | department share | no | yes | complete archive of finished batches |
| Marc, Heidelberg | his | his | no | his | labels and full output of every batch |

### Per structure

Each structure is one folder of about 42 files, about 0.45 GB on average for the 54-64 atom cells of batch 2.

| Part | Files | Size | Needed for |
|---|---|---|---|
| Labels and records | `cell.json`, `gs/gs.json`, `kmesh/*.json`, `labels/*/labels.npz`, `qc.json` | about 4 MB | training |
| Samples | `samples_*/zero.npz`, `p000.npz` ... | about 17 MB | checks, refitting |
| Grid density | `gs/density.chgcar` | about 50 MB | refitting in another basis |
| Logs | `logs/` | about 1.5 MB | provenance |
| Wavefunction | `gs/wavecar` | 0.2 to 1 GB | only continuing a calculation |

### Shipping a batch or a part

1. `python3 pipeline/paw_datagen/export_labels.py <batch> <name>`: label archive plus `.sha256`, in home.
2. Full output: one uncompressed tar of the structure folders on scratch3, plus `.sha256` and a short README.
3. Both to Marc and Tobias with `~/bin/fs_send.py` (FileSender: at most 512 GB and 30 files per transfer,
   links valid 8 days). Recorded in `shipments.csv`.
4. The full-output tar to O: with `rclone copy`, checked with `rclone check --download`. Recorded in `parked.csv`.
5. When Marc has confirmed and O: is checked: the tar on scratch3 is deleted (Benedikt's yes).

## Inventory

<!-- inventory start -->
_Built 2026-12-07 05:40 by `pipeline/paw_datagen/inventory.py`; do not edit by hand._

Every structure folder holds its own labels next to its full output, so "full output" always includes the
labels. "Label archive" is the small packed file of labels only, the one that goes to Marc.

### Labels

| | Labelled (complete) | Label archive in home | At Marc | On O: |
|---|---|---|---|---|
| Batch 1 | 260 of 263 | `export/benni_batch1_labels_20261204_1542.tar.gz` (260 structures) | labels: 260 complete cells (2026-12-04); full output (76 GB) (2026-12-04) | no |
| Batch 2 | 501 of 1000 | `export/benni_batch2_part1_labels_20261206_1925.tar.gz` (500 structures) | labels: 500 complete cells (part 1) (2026-12-06); full output part 1 (500 cells; 226 GB) (2026-12-06) | no |

### Full output

| | Size | Working copy | At Marc | On O: |
|---|---|---|---|---|
| Batch 1 | 76 GB | scratch3: `/home/scratch3/s242862/ofdft_paw_datagen/gap20_fit500` | 2026-12-04 | 2026-12-04 |
| Batch 2 | 461 GB | scratch3: `/home/scratch3/s242862/ofdft_paw_datagen/gap20_batch1000` | 2026-12-06 | 2026-12-07 |

### Progress

| | Structures | Complete | In progress | Not started | Failed |
|---|---|---|---|---|---|
| Batch 1 | 263 | 260 | 0 | 2 | 1 |
| Batch 2 | 1000 | 501 | 499 | 0 | 0 |

### Storage

| Store | Used | Soft limit | Hard limit |
|---|---|---|---|
| home | 558G | 1000G | 1200G |
| scratch3 | 906G | 1000G | 1200G |

### Shipments and parked copies

| Date | Batch | Content | Route | To | Reference | Status |
|---|---|---|---|---|---|---|
| 2026-12-01 | fit500 | labels: 57 full sets + 239 ground-state sets | scp to Benedikt's laptop | Benedikt (forwarding to Marc not recorded) |  | superseded by 2026-12-04 |
| 2026-12-04 | fit500 | labels: 260 complete cells | DeiC FileSender | Marc Ickler; Tobias Rieger | transfer 153475 (expires 2026-12-12) | sent; confirmation pending |
| 2026-12-04 | fit500 | full output (76 GB) | DeiC FileSender | Marc Ickler; Tobias Rieger | transfer 153483 (expires 2026-12-12) | sent; confirmation pending |
| 2026-12-06 | batch1000 | labels: 500 complete cells (part 1) | DeiC FileSender | Marc Ickler; Tobias Rieger | transfer 153530 (expires 2026-12-14) | sent; confirmation pending |
| 2026-12-06 | batch1000 | full output part 1 (500 cells; 226 GB) | DeiC FileSender | Marc Ickler; Tobias Rieger | transfers 153530+153531 (expires 2026-12-14) | sent; confirmation pending |
| 2026-12-04 | fit500 | full output (76 GB) | rclone to O: | O: ASM bepab_niflheim_archive/ofdft_paw_datagen | benni_batch1_full.tar + .sha256 | checked byte by byte |
| 2026-12-07 | batch1000 | full output part 1 (500 cells; 226 GB) + labels | rclone to O: | O: ASM bepab_niflheim_archive/ofdft_paw_datagen/batch2 | benni_batch2_part1_full_a/b.tar + benni_batch2_part1_labels_20261206_1925.tar.gz | checked byte by byte |

### Label archives in home (`data/paw_datagen/export`)

| File | Size |
|---|---|
| `benni_batch1_labels_20261204_1542.tar.gz` | 858 MB |
| `benni_batch2_part1_labels_20261206_1925.tar.gz` | 1852 MB |
| `benni_complete_20261202_1758.tar.gz` | 761 MB |
| `benni_complete_20261204_1443.tar.gz` | 1218 MB |
| `benni_full_labels_20261201_1038.tar.gz` | 84 MB |
| `benni_ground_state_labels_20261201_1038.tar.gz` | 66 MB |
<!-- inventory end -->
