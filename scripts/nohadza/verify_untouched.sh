#!/bin/bash
# Re-list the pre-existing project trees and diff against the snapshot taken before any work started.
# Directory entries are dropped from the comparison: a directory's own mtime changes when a NEW sibling output
# directory is created inside it, which is expected. Files and symlinks must match exactly (path, size, mtime).
P=/home/classes/bios/270/khoa/meta2/project
SNAP=$1
for d in refs work figures results release distribution configs scripts resources staging inputs refmb; do
  find $P/$d -printf '%p\t%y\t%s\t%T@\n' 2>/dev/null
done | sort > $SNAP/tree_after.tsv
nf() { awk -F'\t' '$2!="d"' "$1" | sort; }
nf $SNAP/tree_before.tsv > $SNAP/b.f; nf $SNAP/tree_after.tsv > $SNAP/a.f
echo "files+symlinks before $(wc -l < $SNAP/b.f)  after $(wc -l < $SNAP/a.f)"
echo "--- present before, now changed or gone (MUST be empty) ---"
comm -23 $SNAP/b.f $SNAP/a.f
echo "--- new files, grouped by top-level location (expected: only the new output roots) ---"
comm -13 $SNAP/b.f $SNAP/a.f | cut -f1 | sed "s|^$P/||" | cut -d/ -f1-2 | sort | uniq -c | sort -rn
echo "--- directories that existed before and are gone (MUST be empty) ---"
comm -23 <(awk -F'\t' '$2=="d"{print $1}' $SNAP/tree_before.tsv | sort) <(awk -F'\t' '$2=="d"{print $1}' $SNAP/tree_after.tsv | sort)
echo "--- content checksums of the files that matter ---"
md5sum -c $SNAP/md5_before.txt 2>&1 | grep -v ": OK$" || echo "all match"
