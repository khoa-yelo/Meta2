#!/usr/bin/env python3
"""Refit the assembly checkGM-WI evaluation (s8_evaluate.py, MODEL=l1) with n_missing counted at >= 97.5 % (2026-10-29).

checkGM now calls a feature missing only when >= 97.5 % of reference samples of its depth band carry it (was 70 %). The
s8 score tables were written at 70 %, so n_missing is recounted from their expected_but_missing rows with the band
prevalence of each study's LOSO bundle (the bundle that scored it). Only the three feature sets that contain n_missing
(reference_relative, reference_relative_taxonomy_only, reference_relative_genes_only) are refitted, by s8_evaluate's own
feature_sets() and fit_predict(), the same folds, bootstrap and within-study ceiling; every other feature set keeps
its stored rows. Backups: results/s8/{loso_predictions_l1,loso_auroc_l1}_pre975.*.
The liblinear solver is seeded (s8_evaluate.l1, random_state=SEED) since 2026-10-29, so a rerun reproduces the predictions
exactly; the unseeded refit of v19/v0.55 is kept as results/s8/loso_*_l1_unseeded975.*.
"""
import os, sys, shutil, time
os.environ["MODEL"] = "l1"
P = "/home/classes/bios/270/khoa/meta2/project_nohadza"   # no-Hadza shadow root (scripts_nohadza)
sys.path.insert(0, f"{P}/scripts"); sys.path.insert(0, f"{P}/scripts/viz_final")
import numpy as np, pandas as pd, yaml, pyarrow.dataset as ds
import s8_evaluate as E, calls as CL
E.P = P; E.SCORES_DIR = f"{P}/work/s8/scores"   # redirect s8_evaluate to the no-Hadza tables
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

FS = ["reference_relative", "reference_relative_taxonomy_only", "reference_relative_genes_only"]
PRED, AUC = f"{P}/results/s8/loso_predictions_l1.parquet", f"{P}/results/s8/loso_auroc_l1.tsv"
for f, b in ((PRED, PRED.replace(".parquet", "_pre975.parquet")), (AUC, AUC.replace(".tsv", "_pre975.tsv"))):
    if not os.path.exists(b): shutil.copy2(f, b)

def load():
    """E.load() with the score tables restricted to the layers feature_sets() reads (memory), plus their missing rows."""
    folds = [l.strip() for l in open(f"{P}/work/s8_fold_studies.txt") if l.strip()]
    inv = pd.read_parquet(f"{P}/work/s0/inventory.parquet")
    st = yaml.safe_load(open(f"{P}/configs/inclusion.yaml"))["stratum"]
    meta = inv[inv["study_bioproject"].isin(folds) & inv["is_primary_analysis"]].copy()
    age = pd.to_numeric(meta["cur_Age_years"], errors="coerce"); age = age.where(age <= 110)
    oos = (age.notna() & (age < 18)) | meta["cur_Age_category"].fillna("").str.contains("|".join(st["age_category_disallow"]))
    meta = meta[~oos]
    meta["y"] = np.where(meta["cur_Health_status_group"].eq("Diseased"), 1,
                         np.where(meta["cur_Health_status_group"].isin(["Healthy", "Control"]) | meta["cmd3_study_condition"].eq("control"), 0, -1))
    meta = meta[meta["y"] >= 0]
    sc, eb = [], []
    for s in folds:
        f = f"{E.SCORES_DIR}/{s}.parquet"
        if not os.path.exists(f): continue
        d = ds.dataset(f)
        sc.append(d.to_table(columns=["analysis_id", "layer", "feature_id", "percentile", "call"], filter=ds.field("layer").isin(E.LAYERS_RR)).to_pandas())
        eb.append(d.to_table(columns=["analysis_id", "layer", "feature_id", "band", "call"], filter=ds.field("call") == "expected_but_missing").to_pandas())
    scores = pd.concat(sc, ignore_index=True); ebm = pd.concat(eb, ignore_index=True)
    summ = pd.concat([pd.read_parquet(f"{E.SCORES_DIR}/{s}_summaries.parquet") for s in folds if os.path.exists(f"{E.SCORES_DIR}/{s}_summaries.parquet")], ignore_index=True)
    meta = meta[meta["analysis_id"].isin(scores["analysis_id"])]
    return folds, meta.set_index("analysis_id"), scores, summ, ebm

t0 = time.time()
folds, meta, scores, summ, ebm = load()
st_of = meta["study_bioproject"].to_dict()
ebm = ebm.rename(columns={"analysis_id": "sample"}); ebm = ebm[ebm["sample"].isin(meta.index)]
cnt = []
for layer, t in ebm.groupby("layer"):
    t = CL.with_bundle_prevalence(t, {s: CL.bundle_s8(st_of[s]) for s in t["sample"].unique()}, layer)
    cnt.append(CL.n_missing(t).rename("n975").reset_index().assign(layer=layer))
cnt = pd.concat(cnt).rename(columns={"sample": "analysis_id"})
summ = summ.merge(cnt, on=["analysis_id", "layer"], how="left")
n70 = int(summ.n_missing.sum()); summ["n_missing"] = summ.n975.fillna(0).astype(int); summ = summ.drop(columns="n975")
print(f"n_missing total {n70} at 0.70 -> {int(summ.n_missing.sum())} at 0.975", flush=True)

X = E.feature_sets(meta, scores, summ)
y = meta["y"].to_numpy(); study = meta["study_bioproject"].to_numpy(); cond = meta["cur_Condition_group"].fillna("").to_numpy()
rows, preds = [], []
for fs in FS:
    M = X[fs].reindex(meta.index).fillna(0).to_numpy(dtype=float)
    pooled = np.full(len(y), np.nan)
    for s in folds:
        te = study == s; tr = ~te
        if te.sum() == 0 or len(set(y[te])) < 2 or len(set(y[tr])) < 2: continue
        p = E.fit_predict(M[tr], y[tr], study[tr], M[te]); pooled[te] = p
        rng = np.random.default_rng(E.SEED); yt = y[te]; boots = []
        for _ in range(300):
            ix = rng.integers(0, len(yt), len(yt))
            if len(set(yt[ix])) == 2: boots.append(roc_auc_score(yt[ix], p[ix]))
        rows.append(dict(feature_set=fs, study=s, n_test=int(te.sum()), n_cases=int(y[te].sum()),
                         condition=pd.Series(cond[te][y[te] == 1]).mode().iat[0] if (y[te] == 1).any() else "",
                         auroc_loso=roc_auc_score(y[te], p), ci_low=np.percentile(boots, 2.5), ci_high=np.percentile(boots, 97.5), n_features=M.shape[1]))
        if te.sum() >= 20 and min((y[te] == 1).sum(), (y[te] == 0).sum()) >= 5:
            skf = StratifiedKFold(5, shuffle=True, random_state=E.SEED); pw = np.zeros(te.sum()); Mt, yt = M[te], y[te]
            for a, b in skf.split(Mt, yt): pw[b] = E.rf().fit(Mt[a], yt[a]).predict_proba(Mt[b])[:, 1]
            rows[-1]["auroc_within_study_cv"] = roc_auc_score(yt, pw)
    ok = ~np.isnan(pooled)
    rows.append(dict(feature_set=fs, study="POOLED", n_test=int(ok.sum()), n_cases=int(y[ok].sum()), condition="all",
                     auroc_loso=roc_auc_score(y[ok], pooled[ok]), n_features=M.shape[1]))
    preds.append(pd.DataFrame({"analysis_id": meta.index[ok], "study": study[ok], "y": y[ok], "score": pooled[ok], "feature_set": fs}))
    print(fs, f"{time.time()-t0:.0f}s", flush=True)

old_p = pd.read_parquet(PRED.replace(".parquet", "_pre975.parquet")); old_a = pd.read_csv(AUC.replace(".tsv", "_pre975.tsv"), sep="\t")
new_p = pd.concat([old_p[~old_p.feature_set.isin(FS)]] + preds, ignore_index=True)
new_a = pd.concat([old_a[~old_a.feature_set.isin(FS)], pd.DataFrame(rows)], ignore_index=True)[old_a.columns]
# order as before (feature set, then study as stored)
new_a["_o"] = new_a.feature_set.map({f: i for i, f in enumerate(old_a.feature_set.unique())}); new_a = new_a.sort_values("_o", kind="stable").drop(columns="_o")
assert len(new_p) == len(old_p) and len(new_a) == len(old_a)
new_p.to_parquet(PRED, index=False); new_a.to_csv(AUC, sep="\t", index=False)
cmp = old_a.merge(new_a, on=["feature_set", "study"], suffixes=("_old", "_new"))
cmp = cmp[cmp.feature_set.isin(FS)][["feature_set", "study", "auroc_loso_old", "auroc_loso_new"]]
print(cmp.round(4).to_string(index=False))
print(cmp[cmp.study != "POOLED"].groupby("feature_set")[["auroc_loso_old", "auroc_loso_new"]].mean().round(4))
