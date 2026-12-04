#!/bin/bash
#SBATCH --job-name=paw_check
#SBATCH --partition=xeon24el9
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --time=06:00:00
#SBATCH --output=/home/energy/bepab/logs/paw_check_%j.out
# Marc's version 8088d5a7c (2026-12-04) against the running 0bea0e1dc, on two complete batch-2 cells:
#   1. the perturbation terms of their samples (vasp_side.perturbation_terms), old and new, 24 threads each
#   2. the final label step (valence_labels) rerun with the new code, against the saved labels.npz
# Builds the new venv first. Writes only into $W; the cells are read, not changed.
source /etc/profile
module purge; module use /home/modules/energy/modules/all; module load foss/2025b
OLD=$HOME/opt/paw_datagen/bundle_20261202_0bea0e1dc/sciai-dft
NEW=$HOME/opt/paw_datagen/bundle_20261204_8088d5a7c/sciai-dft-paw-unified-8088d5a7c
V=$HOME/opt/paw_datagen/vasp.6.5.1
C=$HOME/OFDFT/data/paw_datagen/gap20_batch1000/paw/vasp_r2scan_rvv10_pw800_fd1mha
S=$C/settings_vasp.json
H=$HOME/OFDFT/pipeline/paw_datagen/check_8088d5a7c
W=/home/scratch3/s242862/ofdft_paw_datagen/check_8088d5a7c; mkdir -p $W
export TMPDIR=$(mktemp -d -p /scratch/$USER 2>/dev/null || mktemp -d); trap 'rm -rf $TMPDIR' EXIT
cd $NEW && $HOME/.local/bin/uv sync --extra vasp --python 3.12 --managed-python -q || { echo "uv sync FAILED"; exit 1; }
.venv/bin/python -c "import pyscf, threadpoolctl, mldft.datagen.paw.vasp_side; print('new venv OK, PySCF', pyscf.__version__)"
export OMP_NUM_THREADS=24 OPENBLAS_NUM_THREADS=24 MKL_NUM_THREADS=24 PYSCF_MAX_MEMORY=60000
for c in gap20_00714_SACADA gap20_02484_Crystalline_RSS; do
    echo "=== $c  $(date +%H:%M)"
    (cd $NEW && .venv/bin/python $H/terms_dump.py $C/cells/$c $S $W/${c}_terms_new.npz)
    (cd $OLD && .venv/bin/python $H/terms_dump.py $C/cells/$c $S $W/${c}_terms_old.npz)
    $NEW/.venv/bin/python $H/compare.py $W/${c}_terms_old.npz $W/${c}_terms_new.npz $c
    echo "--- label step, new code  $(date +%H:%M)"
    rm -rf $W/${c}_labels
    t0=$(date +%s)
    (cd $NEW && .venv/bin/python -m mldft.datagen.paw.valence_labels $C/cells/$c $W/${c}_labels \
        --set $C/cells/$c/samples_whiten_v4f4s1 --n-pert 5 --basis $V/oflabels/bases/vf2.npz \
        --core $V/oflabels/core_vasp_v2.json --orbital-basis x2c-SVPall > $W/${c}_labels.log 2>&1)
    echo "label step $(( $(date +%s) - t0 )) s (rc $?); old: $(grep -o '"t_label_total_s": [0-9.]*' $C/cells/$c/labels/vf2_whiten_v4f4s1_n5/qc.json)"
    $NEW/.venv/bin/python $H/compare.py $C/cells/$c/labels/vf2_whiten_v4f4s1_n5/labels.npz $W/${c}_labels/labels.npz $c
done
echo "=== end $(date +%H:%M)"
