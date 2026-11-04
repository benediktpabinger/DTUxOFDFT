# OF-DFT on larger structures

Orbital-free density functional theory (OF-DFT) applied to structures too large for Kohn-Sham DFT.
Started 2026-11-04 (Benedikt Pabinger, DTU Energy, Atomic Scale Materials Modelling, supervisor Arghya Bhowmik).
Not related to the Transition1x repo; do not read or modify anything under `~/Transition1x`.

## Layout (to be filled as the project grows)

- `docs/`: notes, decisions (`docs/decisions.md`: every method decision with its reading fixed before the runs).
- `pipeline/`: all scripts. Job scripts next to the Python they run.
- `results/`: small CSV/JSON summaries that every reported number comes from.
- `data/`: large inputs, not in git.

## Cluster (Niflheim, DTU)

- User `bepab`, home `/home/energy/bepab`, login node `thul.fysik.dtu.dk` (`slid` rejects sessions).
- Login nodes are not reachable from outside the DTU network; from elsewhere use the DTU VPN first.
- Do not open many SSH sessions in a row: a dozen rapid connections trip a port-22 ban on all login nodes for hours.
- Login nodes enforce a hard limit of 20 min CPU time per process. Anything heavier than a few seconds goes into a SLURM job.
- SLURM: max 20 concurrent jobs. Jobs must request whole nodes: `--ntasks 24` on xeon24el8/xeon24el9, 40 on xeon40el8/xeon40el9;
  do not mix partitions with different core counts. GPU partitions: `h200el9`, `a100`. `h200` without suffix is invalid.
  `xeon24el9_test` has a 10-minute limit. `#SBATCH --output=~/logs/...` writes to a literal `~/logs`; use `$HOME/logs`.
- Environment: `source /etc/profile; module load Python/3.13.5-GCCcore-14.3.0` (ase 3.28, torch 2.8, pyscf 2.12.1, fairchem-core 2.20.0).
  Node: `module load nodejs/22.17.1-GCCcore-14.3.0`.
- Module trees are per CPU type and OS: the login node sees `skylake_el9`, xeon24 nodes `broadwell_el9`, el8 nodes `xeonv4_el8`.
  What `module avail` shows on the login node is not what a compute node sees; check with a short job on `xeon24el9_test`.
- ORCA: 5.0.4 as a module only on el8 partitions; ORCA 6.0.1 privately in `~/opt/orca_6.0.1` for el9 nodes
  (`source $HOME/opt/orca6.env`, call `$ORCADIR/orca`). Details in `~/Transition1x/docs/cluster_orca.md`.
- Home quota: 1000k files soft / 1500k hard. Let job scripts delete temporary files; check with `quota -s`.
- Claude Code on the cluster: `~/.npm-global/bin/claude`, Remote Control server for this project in tmux session `ofdft`
  (`claude remote-control --name OFDFT` in `~/OFDFT`). The Transition1x server runs separately in tmux session `claude`.

## Conventions

- Every number stated in a report or paper is asserted by a checker script against a results file.
- Commit with the attribution line `Co-Authored-By: Claude Fable 5.1 <noreply@anthropic.com>` and push to `origin main`.
  Pull before starting work on another machine.
- Files are CRLF on the Windows copy; the cluster clone uses LF. Do not reformat line endings in commits.
- British spelling in all text.
