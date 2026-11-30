#!/bin/bash
# Regenerate the seven final figures from the no-Hadza reference.
#   CHECKGM_PROJECT = the shadow root, so every script reads refs_nohadza / work_nohadza / results_nohadza
#   figure data -> figures/final_nohadza/data, figures -> figures/final_nohadza
# prep_fig3 and prep_figS2 read each other's output, so fig3_rows9.csv is seeded from the shipped set once and both
# are then run twice; the second pass must leave fig3_rows9.csv unchanged (checked below).
set -uo pipefail
P=/home/classes/bios/270/khoa/meta2/project
N=/home/classes/bios/270/khoa/meta2/project_nohadza
VF=$P/scripts_nohadza/viz_final
PY=/home/classes/bios/270/khoa/envs/refmb/bin/python
RS=/home/classes/bios/270/khoa/envs/refmb_r/bin/Rscript
D=$P/figures/final_nohadza/data
export CHECKGM_PROJECT=$N REFMB_PROJECT=$N PYTHONHASHSEED=0
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
SCRATCH=${SCRATCH_DIR:-/tmp/claude-430805/-home-classes-bios-270-khoa-meta2/c04119ad-0daf-4fac-9ba3-5644d25b6970/scratchpad/rwork}
mkdir -p "$SCRATCH"
run() { echo "########## $* $(date -u +%FT%TZ)"; "$@" || { echo "!!!!!!!!!! FAILED $*"; return 1; }; }

STAGE=${1:-all}

if [ "$STAGE" = all ] || [ "$STAGE" = prep ]; then
  [ -f $D/fig3_rows9.csv ] || cp $P/figures/final/data/fig3_rows9.csv $D/fig3_rows9.csv   # seed, pass 1 only
  run $PY $VF/prep_fig2.py     || exit 1
  run $PY $VF/prep_fig1.py     || exit 1
  run $PY $VF/prep_fig4.py     || exit 1
  run $PY $VF/prep_fig5.py     || exit 1
  run $PY $VF/prep_figS2.py    || exit 1
  run $PY $VF/prep_fig3.py     || exit 1
  cp $D/fig3_rows9.csv $SCRATCH/fig3_rows9.pass1.csv
  run $PY $VF/prep_figS2.py    || exit 1
  run $PY $VF/prep_fig3.py     || exit 1
  if cmp -s $SCRATCH/fig3_rows9.pass1.csv $D/fig3_rows9.csv; then echo "fig3 rows converged"; else echo "WARNING fig3 rows changed on pass 2"; fi
  run $PY $P/scripts_nohadza/run_s20_wi.py || exit 1   # checkGM-WI percentile reference; needs fig3_samples.csv
  run $PY $VF/prep_tables.py   || exit 1
  run $PY $VF/prep_tests.py    || exit 1
  run $PY $VF/audit_final.py   || echo 'audit_final returned nonzero (expected: pinned paper numbers now disagree)'
fi

if [ "$STAGE" = all ] || [ "$STAGE" = draw ]; then
  cd "$SCRATCH"                       # keep Rplots.pdf out of the project
  for f in fig1 fig2 fig3 fig4 fig5 figS1 figS2; do
    run $RS $P/scripts/viz_final/$f.R || exit 1
  done
  ls -la $P/figures/final_nohadza/*.pdf
fi
echo "ALL DONE $(date -u +%FT%TZ)"
