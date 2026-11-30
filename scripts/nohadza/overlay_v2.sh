#!/bin/bash
# Point figures_nohadza/v2/data at the regenerated v2 tidy tables where they exist, at the frozen ones otherwise.
# Prints which files are the no-Hadza rebuild and which are still the shipped ones.
P=/home/classes/bios/270/khoa/meta2/project
NEW=$P/figures/v2_nohadza/data; OV=$P/figures_nohadza/v2/data
n=0
for f in "$NEW"/*; do
  b=$(basename "$f"); ln -sfn "$f" "$OV/$b"; n=$((n+1))
done
echo "overlaid $n regenerated files"
echo "--- still frozen (shipped v2) ---"
for f in "$OV"/*; do
  t=$(readlink -f "$f"); case "$t" in *figures/v2_nohadza/*) ;; *) basename "$f";; esac
done | tr '\n' ' '; echo
