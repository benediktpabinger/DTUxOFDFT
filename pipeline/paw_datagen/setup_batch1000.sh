#!/bin/bash
#SBATCH --job-name=paw_setup
#SBATCH --partition=xeon24el9_test
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --time=00:10:00
#SBATCH --output=/home/energy/bepab/logs/paw_setup_%j.out
# Marc's bundle of 2026-12-02 (mldft at 0bea0e1dc, extracted to ~/opt/paw_datagen/bundle_20261202_0bea0e1dc):
# its own venv (PySCF 2.15.1; the old install stays for the running fit500 jobs) and the dataset directory of the
# 1,000 cells. No VASP rebuild.
B=$HOME/opt/paw_datagen/bundle_20261202_0bea0e1dc
cd $B/sciai-dft
$HOME/.local/bin/uv sync --extra vasp --python 3.12 --managed-python || { echo "uv sync FAILED"; exit 1; }
.venv/bin/python -c "import pyscf, spglib, ase, mldft.datagen.paw.vasp_side; print('PySCF', pyscf.__version__, 'OK')"
.venv/bin/python $HOME/OFDFT/pipeline/paw_datagen/prep_batch1000.py $B
