#!/bin/bash
#SBATCH --job-name=paw_e2e
#SBATCH --partition=xeon24el9
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --time=08:00:00
#SBATCH --output=/home/energy/bepab/logs/paw_e2e_%j.out
# End-to-end pass 2 with Marc's 8088d5a7c on two complete batch-2 cells (the two of check.sh): their ground state and
# k-mesh are copied into a fresh out_dir on scratch3, without samples and labels, and pass 2 runs there as in
# production (whiten, replay_zero, perturbation terms, 5 perturbed VASP SCFs, label). Then the new samples and labels
# are compared with the saved ones. The perturbation seed comes from the cell name, so the samples are the same ones.
# Writes only into $E; the production cells are read, not changed.
source /etc/profile
module purge; module use /home/modules/energy/modules/all; module load foss/2025b
NEW=$HOME/opt/paw_datagen/bundle_20261204_8088d5a7c/sciai-dft-paw-unified-8088d5a7c
V=$HOME/opt/paw_datagen/vasp.6.5.1
SRCD=$HOME/OFDFT/data/paw_datagen/gap20_batch1000
SRC=$SRCD/paw/vasp_r2scan_rvv10_pw800_fd1mha
H=$HOME/OFDFT/pipeline/paw_datagen/check_8088d5a7c
E=/home/scratch3/s242862/ofdft_paw_datagen/check_8088d5a7c/e2e/gap20_batch1000
OUT=$E/paw/vasp_r2scan_rvv10_pw800_fd1mha
CELLS="gap20_00714_SACADA gap20_02484_Crystalline_RSS"
export TMPDIR=$(mktemp -d -p /scratch/$USER 2>/dev/null || mktemp -d); trap 'rm -rf $TMPDIR' EXIT

rm -rf $E; mkdir -p $OUT/cells
cp -r $SRCD/meta.json $SRCD/raw $E/
cp $SRC/*.yaml $SRC/settings_vasp.json $OUT/
sed -i "s#$SRCD#$E#g" $OUT/config.yaml
for c in $CELLS; do
    mkdir -p $OUT/cells/$c
    cp -r $SRC/cells/$c/{cell.json,gs,kmesh} $OUT/cells/$c/
    mkdir -p $OUT/cells/$c/labels; cp -r $SRC/cells/$c/labels/vf2_gs $OUT/cells/$c/labels/   # pass-1 label, whitening needs it
    sed -i "s#$SRCD#$E#g" $OUT/cells/$c/cell.json
done
grep -l "$SRCD/" $OUT/*.yaml $OUT/cells/*/cell.json && { echo "PATH NOT REWRITTEN"; exit 1; }
printf "38\n275\n" > $E/sel.txt   # dataset ids (meta.json index) of the two cells

export OMP_NUM_THREADS=1
t0=$(date +%s)
echo "=== pass 2, new code, 2 workers x 12 ranks  $(date +%H:%M)"
(cd $NEW && .venv/bin/python -m mldft.datagen.paw.datagen \
    preset=gap20_vasp_r2scan_rvv10 dataset.dataset_root=$E \
    machine.mpi_omp.binary=$V/bin/vasp_std_omp \
    machine.potcar_dir=/home/energy/modules/software/VASP/vasp-potpaw-64/potpaw_PBE \
    label.core=$V/oflabels/core_vasp_v2.json label.basis=$V/oflabels/bases/vf2.npz \
    selection=$E/sel.txt num_processes=2 pyscf_threads=12 mem_mb=48000 \
    "machine.mpi_omp.launcher=[mpirun,-np,\"12\",--bind-to,none]" filequeue.retry_failed=true \
    machine.mpi_omp.incar.NCORE=4 machine.mpi_omp.incar.KPAR=2 \
    scf=false n_pert=5 samples.tag=whiten_v4f4s1 samples.n_soft=1) > $E/datagen.log 2>&1
echo "datagen rc $?, $(( ($(date +%s) - t0) / 60 )) min"

for c in $CELLS; do
    a=$SRC/cells/$c; b=$OUT/cells/$c
    echo "=== $c"
    ls $b/samples_whiten_v4f4s1 $b/labels 2>&1 | tr '\n' ' '; echo
    for f in zero p000 p001 p002 p003 p004; do
        $NEW/.venv/bin/python $H/compare.py $a/samples_whiten_v4f4s1/$f.npz $b/samples_whiten_v4f4s1/$f.npz $c/$f \
            | sort -k6 -g | tail -2
    done
    $NEW/.venv/bin/python $H/compare.py $a/labels/vf2_whiten_v4f4s1_n5/labels.npz $b/labels/vf2_whiten_v4f4s1_n5/labels.npz $c/labels
    for q in $a $b; do
        python3 -c "import json,sys; q=json.load(open(sys.argv[1])); print({k: q.get(k) for k in ['e_pert_abs_mismatch_max_ha','e_pert_rel_mismatch_max','zero_replay_de_ha','fit_l2_rel_pct_max','t_label_total_s']})" \
            $q/labels/vf2_whiten_v4f4s1_n5/qc.json
    done
    grep -h -i -E "took|seconds|elapsed" $b/logs/*.log 2>/dev/null | tail -8
done
echo "=== end $(date +%H:%M)"
