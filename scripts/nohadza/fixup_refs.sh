#!/bin/bash
# Give the no-Hadza bundles the names the scoring / figure code looks up.
#   refs_nohadza/gut-assembly-adult-global-v0.8-lenient          = the base, real dir (built as -loso-PRJEB49206)
#   refs_nohadza/...-lenient-loso-PRJEB49206   -> the base   (so the Hadza are scored against a Hadza-free baseline)
#   refs_nohadza/...-lenient-loso-<ST>         -> ...-loso-<ST>_PRJEB49206   (leave-two-out)
# The manifests keep the bundle_id they were built with, so loso_excluded_studies always names both studies.
set -eu
P=/home/classes/bios/270/khoa/meta2/project; R=$P/refs_nohadza; T=gut-assembly-adult-global-v0.8-lenient
if [ -f "$R/$T-loso-PRJEB49206/manifest.json" ] && [ ! -L "$R/$T-loso-PRJEB49206" ]; then
  mv "$R/$T-loso-PRJEB49206" "$R/$T"
  ln -sfn "$T" "$R/$T-loso-PRJEB49206"
fi
while read -r S; do
  [ -n "$S" ] || continue
  [ -d "$R/$T-loso-${S}_PRJEB49206" ] || { echo "MISSING $S"; continue; }
  ln -sfn "$T-loso-${S}_PRJEB49206" "$R/$T-loso-$S"
done < $P/scripts_nohadza/pool_studies_nohadza.txt
# work_nohadza/s8: the 11 fold bundles are the same leave-two-out builds; ids are the unchanged analysis lists
mkdir -p $P/work_nohadza/s8/refs $P/work_nohadza/s8/scores $P/work_nohadza/s8/ids
while read -r S; do
  [ -n "$S" ] || continue
  ln -sfn "$R/$T-loso-$S" "$P/work_nohadza/s8/refs/$T-loso-$S"
  ln -sfn "$P/work/s8/ids/$S.txt" "$P/work_nohadza/s8/ids/$S.txt"
done < $P/work/s8_fold_studies.txt
echo OK
