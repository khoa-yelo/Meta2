#!/usr/bin/env python3
"""Per-sample leave-one-study-out predictions of the read-pipeline deviation score (percentile-only model).

s16_health_score_B.py (LAYERS=rawcmp, feature_set pct) reports one AUROC per held-out study but keeps no per-sample
scores. This re-runs exactly that fold for the percentile-only feature set -- same samples, same features (family,
genus and species percentiles against the out-of-sample baseline, work/s12/B/oos_scores.parquet; undetected = 0),
same model (StandardScaler + L1 logistic regression, liblinear, balanced weights), same C grid chosen by grouped
5-fold CV over the training studies, same handling of cross-study duplicates -- and writes the decision function of
every held-out sample.

Held-out studies: the 14 case/control evaluation studies (results/s11/pipelineB_case_control.tsv), whose AUROCs are
checked against results/s16/health_score_B_rawcmp.tsv, plus the healthy-only studies used by the ageing analysis
(s19: >= 20 reference adults aged 18-39 and >= 20 aged 65+), so that every one of their samples is scored by a model
that never saw its study. Writes results/s16/loso_predictions_B_pct.parquet (sample, study, y, score, C).
"""
import os, sys, time
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

P = os.environ.get("CHECKGM_PROJECT") or "/home/classes/bios/270/khoa/meta2/project"
sys.path.insert(0, f"{P}/scripts")
import s19_age_signature as S19   # noqa: E402  (the ageing cohort rule, imported rather than restated)

t0 = time.time(); NJ = int(os.environ.get("SLURM_CPUS_PER_TASK", 1)); CS = [0.003, 0.01, 0.03, 0.1]; SEED = 20261020   # as s8_evaluate.SEED
S = pd.read_csv(f"{P}/work/s11/pipeB/samples.tsv", sep="\t", low_memory=False)
S = S[S.role.isin(["reference_pool", "heldout_healthy", "case_control"]) & S.status.isin(["included", "NOT_CONTROL"])].copy()
S["y"] = S.condition.ne("control").astype(int)
EVAL = pd.read_csv(f"{P}/results/s11/pipelineB_case_control.tsv", sep="\t").study.tolist()
AGE = sorted(S19.cohort().study.unique())
X = pd.read_parquet(f"{P}/work/s12/B/oos_scores.parquet", columns=["sample", "layer", "feature_id", "percentile", "call"])
X = X[X.layer.str.startswith("taxonomy") & X["sample"].isin(set(S.sample_key))]
X["feature"] = X.layer.str.replace("taxonomy_", "") + ":" + X.feature_id.astype(str); X["v"] = X.percentile.fillna(0.0)
PCT = X.pivot_table(index="sample", columns="feature", values="v", aggfunc="first").reindex(S.sample_key).fillna(0.0)
del X
y = S.y.to_numpy(); st = S.study.to_numpy()
DUP = pd.read_csv(f"{P}/work/s11/pipeB/cross_study_duplicates.tsv", sep="\t"); grp = pd.Series(st, index=S.sample_key)
for a_, b_ in DUP[["study", "duplicate_study"]].drop_duplicates().itertuples(index=False):
    grp[grp == b_] = a_ if a_ < b_ else grp[grp == b_]; grp[grp == a_] = min(a_, b_)
grp = grp.to_numpy(); dup_of_study = DUP.groupby("duplicate_study").sample_key.apply(set).to_dict()
Xm = PCT.to_numpy(dtype=np.float32)
print(f"samples {len(S)}, features {Xm.shape[1]}; eval {len(EVAL)}, age studies {AGE}; {time.time()-t0:.0f}s", flush=True)


def model(C):
    return make_pipeline(StandardScaler(), LogisticRegression(penalty="l1", C=C, solver="liblinear", class_weight="balanced", max_iter=2000,
                                                              random_state=SEED))  # liblinear shuffles; seeded 2026-10-29


def fold(test_study):
    te = st == test_study; tr = ~te & ~S.sample_key.isin(dup_of_study.get(test_study, set())).to_numpy(); g = grp[tr]; best = (None, -1)
    for C in CS:
        sc = []
        for a, b in GroupKFold(5).split(Xm[tr], y[tr], g):
            if len(set(y[tr][b])) < 2:
                continue
            m = model(C).fit(Xm[tr][a], y[tr][a]); sc.append(roc_auc_score(y[tr][b], m.decision_function(Xm[tr][b])))
        if np.mean(sc) > best[1]:
            best = (C, np.mean(sc))
    m = model(best[0]).fit(Xm[tr], y[tr])
    print(f"  {test_study} C={best[0]} {time.time()-t0:.0f}s", flush=True)
    return pd.DataFrame({"sample": S.sample_key.to_numpy()[te], "study": test_study, "y": y[te],
                         "score": m.decision_function(Xm[te]), "C": best[0]})


R = pd.concat(Parallel(n_jobs=NJ)(delayed(fold)(s) for s in EVAL + [a for a in AGE if a not in EVAL]), ignore_index=True)
OUT = f"{P}/results/s16/loso_predictions_B_pct.parquet"; R.to_parquet(OUT, index=False)
ref = pd.read_csv(f"{P}/results/s16/health_score_B_rawcmp.tsv", sep="\t").query("feature_set == 'pct'").set_index("study").auroc
chk = R[R.study.isin(EVAL)].groupby("study").apply(lambda d: roc_auc_score(d.y, d.score)).rename("auroc_here").to_frame()
chk["auroc_rawcmp"] = ref.reindex(chk.index); chk["diff"] = chk.auroc_here - chk.auroc_rawcmp
print(chk.round(4).to_string()); print(f"mean here {chk.auroc_here.mean():.4f} vs rawcmp {chk.auroc_rawcmp.mean():.4f}; max |diff| {chk['diff'].abs().max():.4f}")
print(f"wrote {OUT} ({len(R)} rows); {time.time()-t0:.0f}s")
