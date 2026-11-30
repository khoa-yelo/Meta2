#!/bin/bash
#SBATCH --job-name=nhz_score
#SBATCH --partition=normal
#SBATCH --exclude=barley-01,oat-03
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=/home/classes/bios/270/khoa/meta2/project/logs_nohadza/slurm/score_%A_%a.out
# S7 scoring against the no-Hadza bundles. JOBS=<tsv: name  bundle_key  n>  OUT=<dir>
#   bundle_key BASE -> the base bundle, else refs_nohadza/...-v0.8-lenient-loso-<key>
set -uo pipefail
P=/home/classes/bios/270/khoa/meta2/project; PY=/home/classes/bios/270/khoa/envs/refmb/bin/python
export PYTHONHASHSEED=0 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
T=gut-assembly-adult-global-v0.8-lenient
L=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$JOBS"); [ -n "$L" ] || exit 0
NAME=$(echo "$L" | cut -f1); KEY=$(echo "$L" | cut -f2)
if [ "$KEY" = "BASE" ]; then B=$P/refs_nohadza/$T; else B=$P/refs_nohadza/$T-loso-$KEY; fi
[ -f "$B/manifest.json" ] || { echo "no bundle $B"; exit 1; }
$PY $P/scripts/s7_score.py --bundle "$B" --ids-file "$IDS/$NAME.txt" --name "$NAME" --out "$OUT"
echo "exit $? $NAME $(date -u +%FT%TZ)"
