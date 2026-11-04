# Reading note: Hamprecht group (IWR Heidelberg) on machine-learned OF-DFT

Read 2026-11-04. Fred Hamprecht's group (with Andreas Dreuw for the chemistry) has published a
line of five papers from 2023 to 2026 on orbital-free DFT with learned functionals for molecules
and, most recently, periodic crystals. All of it is all-electron, PBE-referenced, Gaussian-basis
(LCAB: density as a linear combination of atom-centred even-tempered Gaussians fitted from
6-31G(2df,p) references computed with PySCF), and the learned quantity is T_s + E_xc with the
Hartree and external terms computed analytically.

## Papers

| Year | Paper | What it adds |
|---|---|---|
| 2023 | KineticNet, JCP 159, 144113, [arXiv:2305.13316](https://arxiv.org/abs/2305.13316) (Remme, Kaczun, Scheurer, Dreuw, Hamprecht) | Equivariant point-convolution net on quadrature grids learning T_s. Chemical accuracy on tiny molecules; density optimisation only worked for two-electron systems. |
| 2025 | STRUCTURES25, JACS 147, 28851, [arXiv:2503.00443](https://arxiv.org/abs/2503.00443) (Remme et al.) | First stable variational OF-DFT on QM9: 0.644 mHa MAE (0.038 mHa/atom), 100 % convergence on ~13k test molecules, ~13 s/molecule vs 183 s for M-OFDFT. Key ingredient is training data from *perturbed* SCF iterations plus gradient supervision. Extrapolates to QMugs (up to ~1400 Da) with per-atom error flat in size, ~10x faster than KS on the same GPU. |
| 2026 | Surrogate functionals, [arXiv:2604.20458](https://arxiv.org/abs/2604.20458) (Remme, Hamprecht) | A "surrogate" functional need not match physical energies away from the minimum; it only has to make fixed gradient descent land on the true ground-state density. Gradient-descent-improvement (GDI) loss with contraction beta = 0.9 and a persistent per-molecule density cache. Drops the O(N^3) Loewdin reparametrisation ("no-natrep"). QM9 density error 1.2e-2 in 7-8 s; QMugs 8.2e-2 (12.0e-2 without natrep) in 20 s. |
| 2026 | Strong surrogates, [arXiv:2609.21882](https://arxiv.org/abs/2609.21882) (Wagner, Ickler, Klockow, Hamprecht, Remme) | Surrogates that also give the right energy: anchor on ground-state samples, quadratic energy bounds off-equilibrium, eSEN / EquiformerV2 backbones (fairchem). QM9: 0.125 mHa, density 0.15e-2 (10x better than STRUCTURES25). QMugs up to 100 heavy atoms, trained on <= 15: 3.4 mHa total (0.026 mHa/atom), 4x better than the best MLIP (14.2 mHa). Code: github.com/sciai-lab/surrogate-functionals ("available soon" as of today). |
| 2026 | STRUCTURES-P, [arXiv:2610.17975](https://arxiv.org/abs/2610.17975) (Ickler, Hermann, Hamprecht) | First all-electron variational OF-DFT under 3D PBC. Periodic eSEN (4 layers, 6 a0 cutoff) for T_s + E_xc; Hartree/nuclear terms via PySCF GDF, no k-point sampling needed for the density. Trained on 49.7k AIRSS CHNO cells at 1 GPa (1-9 atoms). Test: 1.58 mHa/cell, 0.254 mHa/atom, 99.9 % converged, median ~2000 GD iterations. OOD 10-24 atom cells: 0.41 mHa/atom, 100 % converged. 74-140 s per structure on an A100 for up to 135 electrons; dense regulariser is O(N^3). Code "on publication". |
| 2026 | Density-informed property prediction, [arXiv:2610.13649](https://arxiv.org/abs/2610.13649) (Klockow et al.) | Side branch: use surrogate framework to feed ground-state densities into property predictors; beats SOTA on 6/7 extensive QM9 properties. Not OF-DFT per se. |

Related but not theirs: M-OFDFT (Microsoft, Nat. Comput. Sci. 2024, [arXiv:2309.16578](https://arxiv.org/abs/2309.16578)) is the
main competitor and their standard baseline.

## Software: `mldft` (STRUCTURES25)

- Repo github.com/sciai-lab/structures25, docs sciai-lab.github.io/structures25, PyPI `mldft`, Zenodo 14940433.
- Inference: `pip install mldft` plus PyG extensions built for **torch 2.4.1 + cu124** and a pinned commit of
  `sciai-lab/tensor_frames`; then `mldft_setup` to download checkpoints `str25_qm9`, `str25_qmugs` and SAD statistics.
- Run: `mldft molecule.xyz --model <dir>`; output `.pt` + `.log`. Model dir needs `hparams.yaml` and `checkpoints/last.ckpt`.
- Only elements in the training set (QM9/QMugs: H, C, N, O, F) are supported. Initial guess `sad` needs dataset statistics;
  `minao`/`hueckel` need density fitting, which is costly for large molecules.
- Niflheim caveat: the module stack has torch 2.8, so the PyG cu124 wheels will not match; needs a venv with torch 2.4.1 or
  a rebuild of torch-scatter/-sparse/-cluster against 2.8. Test on `xeon24el9_test` or a short `h200el9` job, not the login node.

## What matters for "OF-DFT on larger structures"

1. **Scaling claims are mostly empirical and modest.** STRUCTURES25 message passing is linear (6 Bohr cutoff) but the natural
   reparametrisation is O(N^3) and Hartree is O(N_basis^2). The no-natrep surrogate removes the cubic step but costs accuracy on
   QMugs. STRUCTURES-P's regulariser is still O(N^3); an O(qN^2) matrix-free variant is described, not implemented. Nobody has
   published a runtime-vs-size curve. Largest systems actually run: ~100 heavy atoms / ~1400 Da molecules, 24-atom cells.
2. **Transfer in size works per atom.** Training on <= 15 heavy atoms gives 0.026 mHa/atom at 100 heavy atoms (strong
   surrogates). Total error still grows linearly, 3.4 mHa at 100 heavy atoms, so for relative energies of large structures the
   question is error cancellation, which none of the papers test.
3. **Chemistry is narrow.** CHNOF organics at equilibrium geometry (molecules) or CHNO at 1 GPa (crystals), closed-shell,
   PBE. No metals, no spin, no off-equilibrium geometries for forces (strong surrogates mention forces in the title but report
   no force errors). A 6 Bohr cutoff was found to generalise better than a larger one.
4. **Convergence is the real breakthrough**, not accuracy: 100 % convergence of density optimisation from a cheap SAD guess is
   what earlier learned KEFs (incl. their own KineticNet) lacked. Perturbed-SCF training data and gradient supervision (2025),
   then the GDI loss with a density cache (2026), are the two ideas worth reusing.
5. **Density optimisation needs many iterations**: median ~2000 GD steps for crystals, each a GNN forward+backward. This is
   where wall-clock goes for large systems, and where a better optimiser (not gradient descent with momentum) would pay off.
6. **Data is the bottleneck for extending**: ~2M perturbed density samples for 50k cells, 500 GB, not public. The training
   recipe (PySCF PBE/6-31G(2df,p), 40 perturbations per structure) is reproducible on Niflheim CPU nodes for new chemistry.

## Open questions to settle before our runs (candidate decisions for docs/decisions.md)

- Do we build on `mldft` (Gaussian LCAB, all-electron, organics) or on a plane-wave OF-DFT code (DFTpy/PROFESS, pseudopotential,
  metals) with a learned or classical nonlocal KEF? This depends entirely on the target structures.
- If `mldft`: which pretrained model, which element coverage gap, and whether we fine-tune with our own perturbed-SCF data.
- Benchmark must include a runtime-vs-size curve, which the literature lacks.
