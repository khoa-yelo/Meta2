#!/usr/bin/env python3
"""Build the id lists for the no-Hadza pipeline-A re-scoring, and copy the (unchanged) s12 A metadata.

The sample set and the `role` labels are deliberately NOT recomputed: Figure 5 compares the same 2,174 healthy adults
(1,941 pool + 233 held-out healthy) as before, and only the baseline each is scored against changes. So meta.parquet is
copied verbatim from work/s12/A and `role == reference_pool` keeps its old meaning "member of the healthy-adult
comparison population", even though PRJEB49206 is no longer in any reference pool.

Bundles used:
  pool study ST != PRJEB49206  ->  refs_nohadza/...-v0.8-lenient-loso-ST         (= leave-two-out: ST + PRJEB49206)
  PRJEB49206                   ->  refs_nohadza/...-v0.8-lenient                 (the base; already has no Hadza)
  heldout_healthy              ->  refs_nohadza/...-v0.8-lenient
"""
import os, shutil, pandas as pd
P = "/home/classes/bios/270/khoa/meta2/project"
SRC, DST = f"{P}/work/s12/A", f"{P}/work_nohadza/s12/A"
os.makedirs(f"{DST}/ids", exist_ok=True)
shutil.copy2(f"{SRC}/meta.parquet", f"{DST}/meta.parquet")
m = pd.read_parquet(f"{DST}/meta.parquet").drop_duplicates("sample")
jobs = []
for st, g in m[m.role == "reference_pool"].groupby("study"):
    ids = sorted(g["sample"]); open(f"{DST}/ids/loso_{st}.txt", "w").write("\n".join(ids) + "\n")
    jobs.append((f"loso_{st}", "PRJEB49206" if st == "PRJEB49206" else st, len(ids)))
ho = sorted(m.loc[m.role == "heldout_healthy", "sample"])
CH = 120
for i in range(0, len(ho), CH):
    nm = f"base_{i // CH:02d}"; open(f"{DST}/ids/{nm}.txt", "w").write("\n".join(ho[i:i + CH]) + "\n")
    jobs.append((nm, "BASE", len(ho[i:i + CH])))
with open(f"{P}/scripts_nohadza/s12A_jobs.tsv", "w") as fh:
    for nm, which, n in jobs:
        fh.write(f"{nm}\t{which}\t{n}\n")
print(len(jobs), "jobs,", sum(j[2] for j in jobs), "samples;", len(ho), "held-out healthy")
