#!/usr/bin/env python3
"""Merge the per-job S7 parts into work_nohadza/s12/A/{oos_scores,oos_summaries}.parquet.

Same schema as work/s12/A written by scripts/s12_oos_scores.py (which concatenated the LOSO parts with the base scores
of results/s7). excess_outside_p/q are not produced by s7_score.py and are not read by any final figure, so they are
written as nulls. Streaming through pyarrow keeps the 2,174-sample table off the heap."""
import glob, os, sys
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq

P = "/home/classes/bios/270/khoa/meta2/project"
D = f"{P}/work_nohadza/s12/A"; PARTS = f"{D}/parts"
names = [l.split("\t")[0] for l in open(f"{P}/scripts_nohadza/s12A_jobs.tsv")]
missing = [n for n in names if not os.path.exists(f"{PARTS}/{n}.parquet")]
if missing:
    sys.exit("missing score parts: " + " ".join(missing))

SC_COLS = ["sample", "layer", "feature_id", "band", "value", "percentile", "call"]
# the parts disagree on string width (polars writes large_string, pandas string), so pin one schema and cast every part
SCHEMA = pa.schema([(c, pa.float64() if c in ("value", "percentile") else pa.large_string()) for c in SC_COLS])
w = pq.ParquetWriter(f"{D}/oos_scores.parquet", SCHEMA)
for n in names:
    t = pq.read_table(f"{PARTS}/{n}.parquet", columns=["analysis_id", "layer", "feature_id", "band", "value", "percentile", "call"])
    t = t.rename_columns(SC_COLS).select(SC_COLS).cast(SCHEMA)
    w.write_table(t)
    print("scores", n, t.num_rows, flush=True)
w.close()

SM = ["sample", "layer", "n_assessed", "n_low_raw", "n_high_raw", "n_missing", "frac_outside_raw",
      "excess_outside_p", "excess_outside_q", "core_distance_pct", "quality_band"]
rows = []
for n in names:
    d = pd.read_parquet(f"{PARTS}/{n}_summaries.parquet").rename(columns={"analysis_id": "sample"})
    for c in ("excess_outside_p", "excess_outside_q"):
        d[c] = np.nan
    rows.append(d[SM])
S = pd.concat(rows, ignore_index=True)
S.to_parquet(f"{D}/oos_summaries.parquet", index=False)
print("summaries", len(S), S["sample"].nunique(), "samples")
