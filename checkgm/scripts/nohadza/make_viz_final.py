#!/usr/bin/env python3
"""Build scripts_nohadza/viz_final: patched copies of the prep scripts, symlinks for everything else.

Every patch is listed here with its reason. Nothing in scripts/viz_final is touched.
  * counts pinned to the old reference (1,941 adults / 26 studies, 1,927 / 25 in a LOSO bundle) become the new ones;
  * the bundle_id written into the score tables is now ...-loso-<ST>_PRJEB49206 (leave-two-out), so the three
    assertions that pin it are widened to accept the second excluded study;
  * checks that pin bundle feature counts and the release archive size become prints, because the feature set may
    shrink when 365 samples leave the pool and no release archive is built for this variant;
  * prep_fig5 reads the refitted model from the shadow package copy instead of the shipped package.
"""
import os, shutil, sys

P = "/home/classes/bios/270/khoa/meta2/project"
SRC, DST = f"{P}/scripts/viz_final", f"{P}/scripts_nohadza/viz_final"
os.makedirs(DST, exist_ok=True)

PATCHES = {
 "prep_fig1.py": [
  ('assert (mA["n_samples"], mA["n_studies"], mB["n_samples"], mB["n_studies"]) == (1941, 26, 6494, 19)',
   'assert (mA["n_samples"], mA["n_studies"], mB["n_samples"], mB["n_studies"]) == (1576, 25, 6494, 19)   # no-Hadza: 1941-365, 26-1'),
  ('assert (LA["taxonomy_family"], LA["taxonomy_genus"]) == (584, 1687)',
   'print("layer feature counts A:", LA, "| was family 584, genus 1687")   # may shrink once 365 samples leave the pool'),
  ('assert LA["ko_eggnog"] + LA["ko_kofam"] + LA["pfam"] + LA["module"] == 44897',
   'print("assembly functional features:", LA["ko_eggnog"] + LA["ko_kofam"] + LA["pfam"] + LA["module"], "| was 44897")'),
  ('assert round(coh.archive_mib[0]) == 52 and round(coh.archive_mib[1]) == 62',
   'print("archive MiB (A is the shipped v0.8 tarball; no archive is built for the no-Hadza variant):", list(coh.archive_mib))'),
  ('assert fun.query("step == 5").n.tolist() == [1941, 6494]',
   'assert fun.query("step == 5").n.tolist() == [1576, 6494]   # no-Hadza assembly baseline'),
  ('assert len(dens) == dm["n"] == 1919   # Blautia carriers of the 1,927 pool samples (was Oscillospiraceae, 1,922)',
   'assert len(dens) == dm["n"]; print("Blautia carriers drawn:", dm["n"], "of", dm["n_pool"], "pool adults (was 1,919 of 1,927)")'),
  ('assert (mL["n_samples"], mL["n_studies"]) == (dm["n_pool"], dm["n_pool_studies"]) == (1927, 25)',
   'assert (mL["n_samples"], mL["n_studies"]) == (dm["n_pool"], dm["n_pool_studies"]) == (1562, 24)   # 1576-14, 25-1'),
 ],
 "prep_fig2.py": [
  ('assert set(sm.bundle_id) == {f"gut-assembly-adult-global-v0.8-lenient-loso-{st}"}',
   'assert set(sm.bundle_id) == {f"gut-assembly-adult-global-v0.8-lenient-loso-{st}_PRJEB49206"}   # leave-two-out'),
 ],
 "prep_fig3.py": [
  ('assert set(sm.bundle_id) == {f"gut-assembly-adult-global-v0.8-lenient-loso-{CDI}"}',
   'assert set(sm.bundle_id) == {f"gut-assembly-adult-global-v0.8-lenient-loso-{CDI}_PRJEB49206"}   # leave-two-out'),
 ],
 "prep_tables.py": [
  ('assert set(sm.bundle_id) == {f"gut-assembly-adult-global-v0.8-lenient-loso-{st}"}',
   'assert set(sm.bundle_id) == {f"gut-assembly-adult-global-v0.8-lenient-loso-{st}_PRJEB49206"}   # leave-two-out'),
 ],
 "prep_fig5.py": [
  ('PKG = "/home/classes/bios/270/khoa/meta2/Meta2/checkgm/src"',
   'PKG = "/home/classes/bios/270/khoa/meta2/project/scripts_nohadza/pkg"   # shadow package: holds the refitted assembly model'),
 ],
}

for f in sorted(os.listdir(SRC)):
    s, d = f"{SRC}/{f}", f"{DST}/{f}"
    if f in PATCHES:
        src = open(s).read()
        for old, new in PATCHES[f]:
            if src.count(old) != 1:
                sys.exit(f"{f}: patch anchor found {src.count(old)} times:\n{old}")
            src = src.replace(old, new)
        if os.path.islink(d):
            os.unlink(d)
        open(d, "w").write(src)
        print("patched", f, f"({len(PATCHES[f])} edits)")
    else:
        if os.path.exists(d) or os.path.islink(d):
            continue
        os.symlink(s, d)
print("ok ->", DST)
