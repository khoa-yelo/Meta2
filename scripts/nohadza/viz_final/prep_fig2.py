#!/usr/bin/env python3
"""Figure 2 (final set): pooled case/control benchmark of the per-sample scores, both pipelines.

Per-sample scores (all out of sample where a model is involved):
  Assembly (11 studies, samples of the s8 leave-one-study-out L1 evaluation):
    deviation score  results/s8/loso_predictions_l1.parquet, feature_set reference_relative (LOSO, log-odds)
    fraction outside work/s8/scores/<study>_summaries.parquet, layer taxonomy_genus, frac_outside_raw (LOSO bundle)
    Shannon          family proportions (work/s2/taxonomy_family_assembly.parquet, proportion_mapped), as
                     scripts/s8_evaluate.py feature_sets / s8_alpha_direct.py compute it
  Read (14 studies, results/s11/pipelineB_case_control.tsv):
    deviation score  results/s16/loso_predictions_B_pct.parquet (percentile-only model, refitted per fold)
    fraction outside work/s12/B/oos_summaries.parquet, layer taxonomy_species, frac_outside_raw
    GMHI, GMWI2, Shannon  recomputed exactly as scripts/s15_health_indices_B.py (its per-sample values are not saved)
Per-study AUROCs are recomputed on the samples used here and checked against figures/v2/data/f3_auroc.csv.
Pooled AUROC: one AUROC over all case/control samples of a pipeline (common sample set = intersection of methods).
CIs: 2000 bootstrap replicates resampling studies (cluster bootstrap, primary) and, for comparison, samples
stratified by study and class. Writes figures/final/data/fig2_*.csv."""
import os
import numpy as np, pandas as pd
from joblib import load
from scipy.stats import entropy
from sklearn.metrics import roc_auc_score, roc_curve

P = os.environ.get("CHECKGM_PROJECT") or "/home/classes/bios/270/khoa/meta2/project"; OUT = os.environ.get("CHECKGM_FIG_DATA") or f"{P}/figures/final/data"; os.makedirs(OUT, exist_ok=True)
B_REPS = 2000; RNG = np.random.default_rng(20261028)
DIRECTION = {"deviation score": 1, "fraction outside": 1, "Shannon": -1, "GMHI": -1, "GMWI2": -1}  # +1: higher = case

# ---------------- assembly ----------------
pa = pd.read_parquet(f"{P}/results/s8/loso_predictions_l1.parquet").query("feature_set == 'reference_relative'")
ids = pa.analysis_id.tolist()
fo = []
for st in sorted(pa.study.unique()):
    sm = pd.read_parquet(f"{P}/work/s8/scores/{st}_summaries.parquet", columns=["analysis_id", "layer", "frac_outside_raw", "bundle_id"],
                         filters=[("layer", "==", "taxonomy_genus")])
    assert set(sm.bundle_id) == {f"gut-assembly-adult-global-v0.8-lenient-loso-{st}_PRJEB49206"}   # leave-two-out
    fo.append(sm.drop_duplicates("analysis_id").set_index("analysis_id").frac_outside_raw)
fo = pd.concat(fo)
fam = pd.read_parquet(f"{P}/work/s2/taxonomy_family_assembly.parquet", columns=["analysis_id", "feature_id", "proportion_mapped"],
                      filters=[("analysis_id", "in", ids)])
fp = fam.pivot_table(index="analysis_id", columns="feature_id", values="proportion_mapped", aggfunc="first").reindex(ids).fillna(0)
sh = pd.Series(entropy(fp.to_numpy().T), index=ids)
A = pd.DataFrame({"pipeline": "assembly", "sample": ids, "study": pa.study.values, "y": pa.y.values,
                  "deviation score": pa.score.values, "fraction outside": fo.reindex(ids).values, "Shannon": sh.values})

# ---------------- read ----------------
G = f"{P}/staging/gmhi"
CC = pd.read_csv(f"{P}/results/s11/pipelineB_case_control.tsv", sep="\t"); studies = CC.study.tolist()
S = pd.read_csv(f"{P}/work/s11/pipeB/samples.tsv", sep="\t", low_memory=False)
S = S[S.study.isin(studies) & (S.role == "case_control")].copy(); S["y"] = S.condition.ne("control").astype(int)
sp = pd.read_parquet(f"{P}/work/s11/metaphlan/species_long.parquet", columns=["sample_key", "species", "rel_abundance"])
sp = sp[sp.sample_key.isin(set(S.sample_key))]
W = sp.pivot_table(index="sample_key", columns="species", values="rel_abundance", aggfunc="sum").fillna(0.0).reindex(S.sample_key).fillna(0.0)
W = W.div(W.sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
model = load(f"{G}/GMWI2_model.joblib"); coef = pd.Series(model.coef_[0], index=list(model.feature_names_in_))
lin = pd.read_csv(f"{G}/mpa_v30_species_lineage.tsv", sep="\t").set_index("species")["lineage"]
clade_ab = {}
for s in W.columns:
    L = lin.get(s)
    if L is None:
        continue
    parts = L.split("|")
    for k in range(1, len(parts) + 1):
        c = "|".join(parts[:k])
        if c in coef.index and coef[c] != 0:
            clade_ab.setdefault(c, []).append(s)
gmwi2 = sum(coef[c] * (W[clade_ab[c]].sum(axis=1) > 1e-5).astype(float) for c in coef[coef != 0].index if c in clade_ab) + float(model.intercept_[0])
MH = [l.strip() for l in open(f"{G}/MH_species.txt") if l.strip()]; MN = [l.strip() for l in open(f"{G}/MN_species.txt") if l.strip()]
Wg = W[[c for c in W.columns if "unclassified" not in c and "virus" not in c.lower()]]
Wg = Wg.div(Wg.sum(axis=1), axis=0).where(lambda d: d >= 1e-5, 0.0)
def psi(cols, prime):
    X = Wg[[c for c in cols if c in Wg.columns]]; h = -(X.where(X > 0) * np.log(X.where(X > 0))).sum(axis=1)
    return (X > 0).sum(axis=1) / prime * h
gmhi = np.log10((psi(MH, 7) + 1e-5) / (psi(MN, 31) + 1e-5))
shB = -(W.where(W > 0) * np.log(W.where(W > 0))).sum(axis=1)
R16 = pd.read_parquet(f"{P}/results/s16/loso_predictions_B_pct.parquet").set_index("sample")
foB = (pd.read_parquet(f"{P}/work/s12/B/oos_summaries.parquet", columns=["sample", "layer", "frac_outside_raw"],
                       filters=[("layer", "==", "taxonomy_species")]).drop_duplicates("sample").set_index("sample").frac_outside_raw)
Si = S.set_index("sample_key")
Bd = pd.DataFrame({"pipeline": "read", "sample": Si.index, "study": Si.study.values, "y": Si.y.values,
                   "deviation score": R16.score.reindex(Si.index).values, "fraction outside": foB.reindex(Si.index).values,
                   "Shannon": shB.reindex(Si.index).values, "GMHI": gmhi.reindex(Si.index).values, "GMWI2": gmwi2.reindex(Si.index).values})
# s16 labels must agree with s11 labels where both exist
chk = R16.y.reindex(Si.index); assert (chk.dropna() == Si.y[chk.notna()]).all()

ref = pd.read_csv(f"{P}/figures/v2/data/f3_auroc.csv")
REFLAB = {"deviation score": "checkGM deviation score", "fraction outside": "fraction outside", "Shannon": "Alpha diversity",
          "GMHI": "GMHI (published)", "GMWI2": "GMWI2 (published)"}
REFPIPE = {"assembly": "Assembly pipeline (11 studies)", "read": "Read pipeline (14 studies)"}


def auc_dir(y, x, d):
    return roc_auc_score(y, d * x)


samples_out, perstudy, pooled, rocs, nrows, diffs = [], [], [], [], [], []
for D in (A, Bd):
    pipe = D.pipeline.iloc[0]; methods = [m for m in DIRECTION if m in D.columns]
    n_all = len(D); miss = {f"missing_{m}": int(D[m].isna().sum()) for m in methods}
    if pipe == "read":   # which excluded samples: s11 status of every sample lacking a score
        st_ = S.set_index("sample_key").status; D[D[methods].isna().any(axis=1)].assign(status=lambda d: d["sample"].map(st_)) \
            .to_csv(f"{OUT}/fig2_read_excluded.csv", index=False)
    D = D.dropna(subset=methods).reset_index(drop=True)
    nrows.append({"pipeline": pipe, "n_candidates": n_all, "n_common": len(D), "n_cases": int(D.y.sum()), "n_controls": int((D.y == 0).sum()),
                  "n_studies": D.study.nunique(), **miss})
    samples_out.append(D)
    st_ix = {s: np.flatnonzero(D.study.values == s) for s in sorted(D.study.unique())}
    sts = list(st_ix)
    y = D.y.to_numpy()
    for m in methods:
        x = D[m].to_numpy(); d = DIRECTION[m]
        per = {s: auc_dir(y[i], x[i], d) for s, i in st_ix.items()}
        r = ref[(ref.pipeline == REFPIPE[pipe]) & (ref.method == REFLAB[m])].set_index("study").auroc
        for s, v in per.items():
            perstudy.append({"pipeline": pipe, "method": m, "study": s, "auroc": v, "auroc_f3": r.get(s, np.nan),
                             "n_cases": int(y[st_ix[s]].sum()), "n_controls": int((y[st_ix[s]] == 0).sum())})
        fpr, tpr, _ = roc_curve(y, d * x)
        rocs.append(pd.DataFrame({"pipeline": pipe, "method": m, "fpr": fpr, "tpr": tpr}))
        # bootstrap: studies (cluster) and samples (stratified within study x class)
        bs_st, bs_sa, bs_mean = [], [], []
        for _ in range(B_REPS):
            pick = RNG.choice(len(sts), len(sts), replace=True)
            ii = np.concatenate([st_ix[sts[k]] for k in pick])
            if y[ii].min() != y[ii].max():
                bs_st.append(auc_dir(y[ii], x[ii], d))
            bs_mean.append(np.mean([per[sts[k]] for k in pick]))
            jj = np.concatenate([RNG.choice(g, len(g), replace=True) for s, i in st_ix.items() for g in (i[y[i] == 0], i[y[i] == 1])])
            bs_sa.append(auc_dir(y[jj], x[jj], d))
        pv = np.array(list(per.values()))
        pooled.append({"pipeline": pipe, "method": m, "pooled_auroc": auc_dir(y, x, d),
                       "ci_study_lo": np.quantile(bs_st, .025), "ci_study_hi": np.quantile(bs_st, .975),
                       "ci_sample_lo": np.quantile(bs_sa, .025), "ci_sample_hi": np.quantile(bs_sa, .975),
                       "perstudy_mean": pv.mean(), "perstudy_mean_ci_lo": np.quantile(bs_mean, .025), "perstudy_mean_ci_hi": np.quantile(bs_mean, .975),
                       "perstudy_mean_f3": r.mean(), "n_studies": len(pv), "n_cases": int(y.sum()), "n_controls": int((y == 0).sum())})
    # paired pooled differences, deviation score minus each other method, study bootstrap
    for m in methods:
        if m == "deviation score":
            continue
        dd = []
        for _ in range(B_REPS):
            pick = RNG.choice(len(sts), len(sts), replace=True); ii = np.concatenate([st_ix[sts[k]] for k in pick])
            if y[ii].min() != y[ii].max():
                dd.append(auc_dir(y[ii], D["deviation score"].to_numpy()[ii], 1) - auc_dir(y[ii], D[m].to_numpy()[ii], DIRECTION[m]))
        diffs.append({"pipeline": pipe, "comparison": f"deviation score - {m}",
                      "pooled_diff": auc_dir(y, D["deviation score"].to_numpy(), 1) - auc_dir(y, D[m].to_numpy(), DIRECTION[m]),
                      "ci_study_lo": np.quantile(dd, .025), "ci_study_hi": np.quantile(dd, .975), "p_boot_le0": float(np.mean(np.array(dd) <= 0))})

smp = pd.concat(samples_out, ignore_index=True)
smp.to_csv(f"{OUT}/fig2_samples.csv", index=False)
ps = pd.DataFrame(perstudy); ps.to_csv(f"{OUT}/fig2_perstudy_auroc.csv", index=False)
po = pd.DataFrame(pooled); po.to_csv(f"{OUT}/fig2_pooled_auroc.csv", index=False)
pd.concat(rocs).to_csv(f"{OUT}/fig2_roc.csv", index=False)
pd.DataFrame(diffs).to_csv(f"{OUT}/fig2_pooled_diff.csv", index=False)
pd.DataFrame(nrows).to_csv(f"{OUT}/fig2_n.csv", index=False)
pd.set_option("display.width", 200)
print(pd.DataFrame(nrows))
print(po.round(3).to_string(index=False))
print(pd.DataFrame(diffs).round(3).to_string(index=False))
ps["dev"] = (ps.auroc - ps.auroc_f3).abs()
print("max |per-study AUROC - f3| by method:\n", ps.groupby(["pipeline", "method"]).dev.max().round(4))

# sensitivity: the published indices and Shannon on every s15 sample (adds the 24 controls, mostly children, that the
# checkGM scores exclude as out of stratum or low mapped fraction), pooled and per-study mean
sens = []
for m in ["Shannon", "GMHI", "GMWI2", "fraction outside"]:
    d = Bd.dropna(subset=[m])
    per = d.groupby("study").apply(lambda g: auc_dir(g.y, g[m], DIRECTION[m]))
    sens.append({"method": m, "n": len(d), "pooled_auroc_all_s15_samples": auc_dir(d.y, d[m], DIRECTION[m]), "perstudy_mean": per.mean()})
sens = pd.DataFrame(sens); sens.to_csv(f"{OUT}/fig2_read_sensitivity_all_samples.csv", index=False); print(sens.round(3))
