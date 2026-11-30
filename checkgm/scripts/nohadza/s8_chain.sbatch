#!/bin/bash
#SBATCH --job-name=nhz_s8
#SBATCH --partition=normal
#SBATCH --exclude=barley-01,oat-03
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --output=/home/classes/bios/270/khoa/meta2/project/logs_nohadza/slurm/s8chain_%j.out
# The assembly checkGM-WI chain on the no-Hadza score tables:
#   1 s8_evaluate (MODEL=l1)         -> results_nohadza/s8/loso_{predictions,auroc}_l1.*      (n_missing at 0.70)
#   2 s8_export_assembly_model       -> results_nohadza/s8/health_score_A_model.json          (asserts against step 1)
#   3 s8_refit_missing975            -> overwrites the 3 reference_relative sets at 0.975, backs up *_pre975
set -uo pipefail
P=/home/classes/bios/270/khoa/meta2/project; PY=/home/classes/bios/270/khoa/envs/refmb/bin/python
export PYTHONHASHSEED=0 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
export CHECKGM_PROJECT=/home/classes/bios/270/khoa/meta2/project_nohadza
export REFMB_PROJECT=$CHECKGM_PROJECT
echo "=== 1 s8_evaluate $(date -u +%FT%TZ)"
$PY $P/scripts_nohadza/run_s8_evaluate.py || exit 1
echo "=== 2 export model $(date -u +%FT%TZ)"
$PY $P/scripts_nohadza/run_s8_export.py --package-dir $P/scripts_nohadza/pkg/checkgm || exit 1
echo "=== 3 refit at 0.975 $(date -u +%FT%TZ)"
$PY $P/scripts_nohadza/run_s8_refit975.py || exit 1
echo "=== done $(date -u +%FT%TZ)"
