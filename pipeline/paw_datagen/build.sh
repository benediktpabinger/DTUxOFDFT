#!/bin/bash
#SBATCH --job-name=paw_build
#SBATCH --partition=epyc96el9
#SBATCH --nodes=1
#SBATCH --ntasks=96
#SBATCH --time=03:00:00
#SBATCH --output=/home/energy/bepab/logs/paw_build_%j.out
# Builds Marc's handoff (data/incoming/2026-11-30/paw_datagen_handoff_2026-11-30, extracted to ~/opt/paw_datagen):
#   1. the mldft venv (uv sync --extra vasp; uv-managed Python, so it does not depend on a module tree)
#   2. VASP 6.5.1 with the oflabels patch: bin/vasp_std_omp (MPI+OpenMP, the GAP-20 preset's binary), then bin/vasp_std
# Toolchain foss/2025b instead of compgpu's system GNU 13: only the FFTW include path of makefile.include changes.
source /etc/profile
module purge
module use /home/modules/energy/modules/all
module load foss/2025b
ROOT=$HOME/opt/paw_datagen
echo "node $(hostname)  $(gfortran --version | head -1)  $(mpirun --version | head -1)"
echo "FFTW $EBROOTFFTW  OpenBLAS $EBROOTOPENBLAS"

echo "=== 1. mldft venv"
cd $ROOT/mldft
if $HOME/.local/bin/uv sync --extra vasp --python 3.12 --managed-python; then
    .venv/bin/python -c "import pyscf, spglib, ase, mldft.datagen.paw.vasp_side; print('PySCF', pyscf.__version__, 'OK')"
else
    echo "uv sync FAILED (no network on the compute node?)"
fi

echo "=== 2. VASP"
cd $ROOT/vasp.6.5.1
for f in makefile.include makefile.include.omp makefile.include.serial; do
    [ -f $f.compgpu ] || cp $f $f.compgpu                 # Marc's originals
    sed 's|-I/usr/include|-I$(EBROOTFFTW)/include|' $f.compgpu > $f
done
cp makefile.include makefile.include.mpi
mkdir -p bin

cp makefile.include.omp makefile.include
make veryclean > /dev/null 2>&1
make DEPS=1 -j 48 std > build_omp.log 2>&1; echo "omp build exit $?"
mv bin/vasp_std bin/vasp_std_omp && ls -l bin/vasp_std_omp

cp makefile.include.mpi makefile.include
make veryclean > /dev/null 2>&1
make DEPS=1 -j 48 std > build_mpi.log 2>&1; echo "mpi build exit $?"
ls -l bin/
ldd bin/vasp_std_omp | grep -E "openblas|fftw|mpi|not found"
