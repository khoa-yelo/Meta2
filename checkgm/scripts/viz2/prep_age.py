#!/usr/bin/env python3
"""Ageing figure data (journal Fig. 5, figures/v2/data/f6_age.csv) under the convention adopted on 2026-10-28.

Old convention (scripts/s19_age_signature.py, kept as f6_age_detectedonly.csv): percentiles of detected samples only,
per-study Mann-Whitney with BH, a study entering a feature only when >= 20 per arm detect it.

New convention (that of scripts/viz_final/prep_fig4.py, whose genus results this reproduces exactly and checks below):
every feature of the shipped read bundle carried by >= 30 % of the reference population (prevalence_weighted) and
named; every cohort sample counts, an undetected feature taking the 0th percentile; per study, shift = median
percentile of the 65+ arm minus that of the 18-39 arm; combined effect = median of the per-study shifts; combined test =
stratified Wilcoxon-Mann-Whitney (van Elteren), two-sided; BH q within each layer. Here the family and species layers
are added to the genera, since the journal figure draws features from all three ranks.

A feature enters f6_age.csv when q <= 0.05 and |median shift| >= 2 points (smaller shifts at small q, e.g. Slackia and
Methanobrevibacter, are differences in detection rather than in level). Columns keep s19's names so that the journal
drawing code (figures.R fig6, unchanged) reads the file as before: `studies` is now the number of studies contrasted
(all six), `consistent` the bar above, and `p`/`q` the per-study Mann-Whitney p and the combined van Elteren q.
Also writes f6_age_compare.csv (one row per feature, all three ranks).
"""
import os, sys
import numpy as np, pandas as pd, pyarrow.dataset as ds
from scipy.stats import rankdata, norm, mannwhitneyu
from statsmodels.stats.multitest import multipletests

P = (os.environ.get("CHECKGM_PROJECT") or "/home/classes/bios/270/khoa/meta2/project").rstrip("/")
OUT = os.environ.get("CHECKGM_FIGDATA") or f"{P}/figures/v2/data"
BB = f"{P}/refs/gut-reads-adult-global-v0.2-lenient"
MIN_PREV, MIN_SHIFT, Q = 0.3, 2.0, 0.05
LAYERS = {"taxonomy_family": "Family", "taxonomy_genus": "Genus", "taxonomy_species": "Species"}
sys.path.insert(0, f"{P}/scripts"); import s19_age_signature as S19   # noqa: E402  (the cohort rule, not restated)

C = S19.cohort()
M = pd.DataFrame({"sample": C.sample_key.to_numpy(), "study": C.study.to_numpy(), "old": (C.arm == "old").to_numpy()})
assert len(M) == 1615 and M.study.nunique() == 6 and M.old.sum() == 269
tax = pd.read_parquet(f"{P}/resources/backbone/ncbi_taxonomy.parquet", columns=["taxid", "name", "domain_taxid"])
tax["taxid"] = tax.taxid.astype(str)
TNAME = dict(zip(tax.taxid, tax.name)); PROK = set(tax.taxid[tax.domain_taxid.isin([2, 2157])])


def van_elteren(x, grp, st):   # as scripts/viz_final/prep_fig4.py
    T = V = 0.0
    for s in np.unique(st):
        k = st == s; xs = x[k]; o = grp[k]
        m, n = o.sum(), (~o).sum(); N = m + n
        r = rankdata(xs); _, t = np.unique(xs, return_counts=True)
        T += (r[o].sum() - m * (N + 1) / 2.0) / (N + 1)
        V += m * n / 12.0 * ((N + 1) - (t ** 3 - t).sum() / (N * (N - 1))) / (N + 1) ** 2
    if V <= 0: return 0.0, 1.0
    z = T / np.sqrt(V); return z, 2 * norm.sf(abs(z))


DB = ds.dataset(f"{P}/work/s12/B/oos_scores.parquet")
feat, per = [], []
grp = M.old.to_numpy(); st = M.study.to_numpy(); STL = sorted(M.study.unique())
for layer, lab in LAYERS.items():
    ref = pd.read_parquet(f"{BB}/features/{layer}.parquet", columns=["feature_id", "prevalence_weighted"])
    ref["feature_id"] = ref.feature_id.astype(str)
    ref["name"] = [TNAME.get(f) if f in PROK else None for f in ref.feature_id]
    elig = ref[(ref.prevalence_weighted >= MIN_PREV) & ref.name.notna()]
    X = DB.to_table(columns=["sample", "feature_id", "percentile"],
                    filter=(ds.field("layer") == layer) & ds.field("sample").isin(list(M["sample"]))
                    & ds.field("feature_id").isin(list(elig.feature_id))).to_pandas()
    W = X.pivot_table(index="sample", columns="feature_id", values="percentile", aggfunc="first")
    W = W.reindex(index=M["sample"], columns=elig.feature_id).fillna(0.0)          # undetected -> 0th percentile
    for fid in W.columns:
        x = W[fid].to_numpy(); z, p = van_elteren(x, grp, st); sh = []
        for s in STL:
            k = st == s; o, y = x[k & grp], x[k & ~grp]
            d = float(np.median(o) - np.median(y)); sh.append(d)
            per.append({"layer": lab, "feature_id": fid, "study": s, "n_young": len(y), "n_old": len(o),
                        "med_young": float(np.median(y)), "med_old": float(np.median(o)), "shift": d,
                        "p": float(mannwhitneyu(o, y, alternative="two-sided").pvalue),
                        "det_young": float((y > 0).mean()), "det_old": float((o > 0).mean())})
        feat.append({"layer": lab, "feature_id": fid, "name": TNAME[fid], "studies": len(STL),
                     "median_shift": float(np.median(sh)), "n_up": int(np.sum(np.array(sh) > 0)),
                     "n_down": int(np.sum(np.array(sh) < 0)), "z": z, "p_vanelteren": p})
    print(f"{lab}: {len(elig)} eligible features")
F = pd.DataFrame(feat)
for lab, idx in F.groupby("layer").groups.items():
    F.loc[idx, "q"] = multipletests(F.loc[idx, "p_vanelteren"], method="fdr_bh")[1]
F["consistent"] = (F.q <= Q) & (F.median_shift.abs() >= MIN_SHIFT)
PS = pd.DataFrame(per)
car = PS[["layer", "feature_id", "det_young", "det_old"]].groupby(["layer", "feature_id"]).mean()
F = F.join(car, on=["layer", "feature_id"]).sort_values(["layer", "p_vanelteren"])

# the genus layer must reproduce figures/final/data/fig4_compare.csv exactly
G = pd.read_csv(f"{P}/figures/final/data/fig4_compare.csv", dtype={"feature_id": str}).query("layer == 'genera'")
chk = F[F.layer == "Genus"].merge(G, on="feature_id", suffixes=("", "_f4"))
assert len(chk) == len(G) == 60, len(chk)
assert (chk.median_shift - chk.median_shift_f4).abs().max() < 1e-9 and (chk.q - chk.q_vanelteren).abs().max() < 1e-12

F.to_csv(f"{OUT}/f6_age_compare.csv", index=False)
fig = PS[PS.set_index(["layer", "feature_id"]).index.isin(F[F.consistent].set_index(["layer", "feature_id"]).index)]
fig = fig.drop(columns=["det_young", "det_old"]).merge(
    F[["layer", "feature_id", "name", "median_shift", "consistent", "studies", "q"]], on=["layer", "feature_id"])
fig["sig"] = fig.consistent
fig = fig[["layer", "feature_id", "study", "n_young", "n_old", "med_young", "med_old", "shift", "p", "q", "sig", "name",
           "median_shift", "consistent", "studies"]]
fig.to_csv(f"{OUT}/f6_age.csv", index=False)
for lab, d in F.groupby("layer"):
    print(f"{lab}: {len(d)} features, q<=0.05: {(d.q <= Q).sum()}, of which |median shift| >= {MIN_SHIFT:.0f}: {d.consistent.sum()}")
print(F[F.consistent].sort_values("p_vanelteren").groupby("layer").head(8)
      [["layer", "name", "median_shift", "n_up", "n_down", "q", "det_young", "det_old"]].round(4).to_string(index=False))
