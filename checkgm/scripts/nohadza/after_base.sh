#!/bin/bash
# Wait for the no-Hadza base bundle, name it, score the samples that need it, merge the s12 A tables.
P=/home/classes/bios/270/khoa/meta2/project
PY=/home/classes/bios/270/khoa/envs/refmb/bin/python
T=gut-assembly-adult-global-v0.8-lenient
LOG=$P/logs_nohadza/after_base.log
exec >> $LOG 2>&1
echo "=== waiting for base $(date -u +%FT%TZ)"
until [ -f "$P/refs_nohadza/$T-loso-PRJEB49206/manifest.json" ] || [ -f "$P/refs_nohadza/$T/manifest.json" ]; do sleep 60; done
sleep 20
bash $P/scripts_nohadza/fixup_refs.sh || exit 1
echo "=== base named $(date -u +%FT%TZ)"
$PY -c "
import json; m=json.load(open('$P/refs_nohadza/$T/manifest.json'))
print('BASE', m['bundle_id'], m['n_samples'], m['n_studies'], m['band_counts'])"
J=$(sbatch --parsable --array=14,26,27 \
    --export=ALL,JOBS=$P/scripts_nohadza/s12A_jobs.tsv,IDS=$P/work_nohadza/s12/A/ids,OUT=$P/work_nohadza/s12/A/parts \
    $P/scripts_nohadza/score_nohadza.sbatch)
echo "=== submitted base scoring $J"
while squeue -j "$J" -h 2>/dev/null | grep -q .; do sleep 30; done
echo "=== base scoring done $(date -u +%FT%TZ)"
$PY $P/scripts_nohadza/s12A_merge.py || exit 1
echo "=== MERGE DONE $(date -u +%FT%TZ)"
