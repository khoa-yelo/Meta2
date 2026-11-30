"""The healthy reference of checkGM-WI: where a sample's score falls among healthy and control samples, as a percentile.

Source: the out-of-sample scores of the evaluation, in which each study was scored by a model fitted without it, so that they
stand for what the shipped model gives a new sample. read: results/s16/loso_predictions_B_pct.parquet; assembly:
results/s8/loso_predictions_l1.parquet, feature set reference_relative. The reference is every y = 0 sample.

Writes checkgm/health_score_reference.json (the 0th..100th percentiles of checkGM-WI, higher = healthier, per pipeline, tied to
the shipped model by its intercept and feature count) and results/s20/wi_percentile_calibration.{tsv,md}: each study placed
against the y = 0 samples of the other studies, which is what a new study would get.
"""
import json, os
import numpy as np, pandas as pd
P = (os.environ.get("CHECKGM_PROJECT") or "/home/classes/bios/270/khoa/meta2/project").rstrip("/")
PKG = "/home/classes/bios/270/khoa/meta2/project/scripts_nohadza/pkg/checkgm"   # shadow package copy; the shipped package is never written
OUT = f"{P}/results/s20"; os.makedirs(OUT, exist_ok=True)
A = pd.read_parquet(f"{P}/results/s8/loso_predictions_l1.parquet").query("feature_set == 'reference_relative'")
R = pd.read_parquet(f"{P}/results/s16/loso_predictions_B_pct.parquet").rename(columns={"sample": "analysis_id"})
SETS = {"reads": (R, "health_score_model.json", "results/s16/loso_predictions_B_pct.parquet"),
        "assembly": (A, "health_score_model_assembly.json", "results/s8/loso_predictions_l1.parquet (reference_relative)")}
# the assembly set must be the one the figures call checkGM-WI
f3 = pd.read_csv(f"{P}/figures/final/data/fig3_samples.csv").set_index("sample").dev_score
assert np.allclose(A.set_index("analysis_id").score.reindex(f3.index), f3)

ref, cal, summ = {}, [], []
for pl, (d, mf, src) in SETS.items():
    d = d.assign(wi=-d.score)
    h = d[d.y == 0]
    m = json.load(open(f"{PKG}/{mf}"))
    ref[pl] = {"quantiles": [round(float(q), 5) for q in np.percentile(h.wi, np.arange(101))], "n": int(len(h)), "n_studies": int(h.study.nunique()),
               "source": src, "model_intercept": float(m["intercept"]), "model_n_features": len(m["features"])}
    rows = []
    for st, g in d.groupby("study"):
        other = np.sort(h[h.study != st].wi.to_numpy())
        rows.append(pd.DataFrame({"pipeline": pl, "study": st, "analysis_id": g.analysis_id.to_numpy(), "wi": g.wi.to_numpy(), "y": g.y.to_numpy(), "p": 100 * np.searchsorted(other, g.wi.to_numpy(), side="left") / len(other)}))
    T = pd.concat(rows)
    T.to_csv(f"{OUT}/wi_percentile_samples_{pl}.csv", index=False)
    for st, g in T.groupby("study"):
        c, k = g[g.y == 0].p, g[g.y == 1].p
        cal.append(dict(pipeline=pl, study=st, n_controls=len(c), n_cases=len(k), control_median=c.median(), case_median=k.median() if len(k) else np.nan,
                        control_below5=100 * (c < 5).mean() if len(c) else np.nan, case_below5=100 * (k < 5).mean() if len(k) else np.nan))
    c, k = T[T.y == 0].p, T[T.y == 1].p
    by = T[T.y == 0].groupby("study").p.median()
    summ.append(dict(pipeline=pl, n_reference=len(h), n_studies=h.study.nunique(), control_median=c.median(), case_median=k.median(),
                     control_below5=100 * (c < 5).mean(), case_below5=100 * (k < 5).mean(), control_below25=100 * (c < 25).mean(), case_below25=100 * (k < 25).mean(),
                     study_control_median_min=by.min(), study_control_median_max=by.max()))
json.dump(ref, open(f"{PKG}/health_score_reference.json", "w"), indent=1)
C = pd.DataFrame(cal).round(1); S = pd.DataFrame(summ).round(1)
C.to_csv(f"{OUT}/wi_percentile_calibration.tsv", sep="\t", index=False)
open(f"{OUT}/wi_percentile_calibration.md", "w").write("# checkGM-WI as a percentile of healthy and control samples\n\nEach study against the y = 0 samples of the other studies.\n\n"
    + S.to_markdown(index=False) + "\n\n" + C.to_markdown(index=False) + "\n")
print(S.T.to_string())
