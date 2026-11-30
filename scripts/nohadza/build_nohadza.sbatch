#!/bin/bash
#SBATCH --job-name=nhz_build
#SBATCH --partition=normal
#SBATCH --exclude=barley-01,oat-03
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=/home/classes/bios/270/khoa/meta2/project/logs_nohadza/slurm/build_%A_%a.out
# Assembly reference bundles with PRJEB49206 (Hadza study) NEVER in the pool.
#   task 0        : base, Hadza excluded, bootstrap 500  -> refs_nohadza/...-v0.8-lenient-loso-PRJEB49206 (renamed after)
#   task 1..25    : leave-two-out, study i + PRJEB49206, bootstrap 0
set -uo pipefail
P=/home/classes/bios/270/khoa/meta2/project; PY=/home/classes/bios/270/khoa/envs/refmb/bin/python
export PYTHONHASHSEED=0 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
OUT=$P/refs_nohadza
i=$SLURM_ARRAY_TASK_ID
if [ "$i" = "0" ]; then
  $PY $P/scripts/s5_build_reference.py --tier lenient --bootstrap 500 --exclude-study PRJEB49206 --out-root $OUT
else
  S=$(sed -n "${i}p" $P/scripts_nohadza/pool_studies_nohadza.txt); [ -n "$S" ] || exit 0
  $PY $P/scripts/s5_build_reference.py --tier lenient --bootstrap 0 --exclude-study $S PRJEB49206 --out-root $OUT
fi
echo "exit $? task $i $(date -u +%FT%TZ)"
