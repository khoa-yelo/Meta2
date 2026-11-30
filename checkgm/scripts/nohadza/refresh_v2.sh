#!/bin/bash
# Regenerate the v2 tidy tables that prep_fig{1,2,3} and prep_tables read as fixed cross-checks, from the no-Hadza
# reference. prep.py honours CHECKGM_PROJECT and CHECKGM_FIGDATA, but its LOSO bundle-name assert needed relaxing, so
# output goes to figures/v2_nohadza/data and is overlaid onto figures_nohadza/v2/data by overlay_v2.sh.
set -uo pipefail
P=/home/classes/bios/270/khoa/meta2/project
N=/home/classes/bios/270/khoa/meta2/project_nohadza
export CHECKGM_PROJECT=$N REFMB_PROJECT=$N PYTHONHASHSEED=0
export CHECKGM_FIGDATA=$P/figures/v2_nohadza/data
mkdir -p "$CHECKGM_FIGDATA"
/home/classes/bios/270/khoa/envs/refmb/bin/python $P/scripts_nohadza/viz2/prep.py
echo "viz2 prep exit $?"
bash $P/scripts_nohadza/overlay_v2.sh
