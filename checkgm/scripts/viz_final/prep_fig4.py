#!/usr/bin/env python3
"""Figure 4 data: ageing read against the read-pipeline reference (healthy adults 65+ vs 18-39).

Cohort. scripts/s19_age_signature.py cohort(): reference-pool and held-out healthy adults of the read pipeline with an
age, aged 18-39 ("young") or 65+ ("old"), in the studies carrying >= 20 of each: 6 studies, 1,615 adults (269 aged 65+).
Every sample is scored against a baseline rebuilt without its own study (work/s12/B/oos_scores.parquet, summaries
work/s12/B/oos_summaries.parquet) and its deviation score by the read model refitted without its study
(results/s16/loso_predictions_B_pct.parquet).

Panel A (per-sample reports). Call shares per sample (species: missing / below / within / above, over assessed +
missing features, as prep_select.py builds the Fig. 3 breakdowns), the species-level fraction outside
(frac_outside_raw) and the deviation score; reference levels: the medians of the 14 held-out case/control studies'
controls and cases (same s16 file). Heatmap: genus percentiles of the panel-B genera for every sample.

Panel B ("compare"). For every feature of a layer (genera, pathways, gene families = HUMAnN KOs) carried by >= 30 % of
the reference population (prevalence_weighted of the shipped read bundle) and named, the percentile of every cohort
sample, an undetected feature taking the 0th percentile (s16 / s8 convention). Within each study: median percentile of
the 65+ minus that of the 18-39 ("shift", percentile points), a two-sided Mann-Whitney p and the AUROC (65+ higher ->
> 0.5). Combined over the six studies: the median of the per-study shifts (paper convention) and a stratified
Wilcoxon-Mann-Whitney test (van Elteren 1960: per-study rank-sum of the 65+ arm, centred, weighted 1/(N_s + 1),
mid-ranks with tie-corrected variance, normal approximation, two-sided). Benjamini-Hochberg q within each layer.
Sensitivity: equal-weight Stouffer of the signed per-study Mann-Whitney z, and for genera the s19 convention
(detected samples only) taken from results/s19/age_signature.tsv.

Writes figures/final/data/fig4_*.csv.
"""
import glob, gzip, os, sys
import numpy as np, pandas as pd, pyarrow.dataset as ds
from scipy.stats import rankdata, norm, mannwhitneyu
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests

P = (os.environ.get("CHECKGM_PROJECT") or "/home/classes/bios/270/khoa/meta2/project").rstrip("/")
OUT = f"{P}/figures/final/data"; os.makedirs(OUT, exist_ok=True)
BB = f"{P}/refs/gut-reads-adult-global-v0.2-lenient"
MIN_PREV = 0.3
LAYERS = {"taxonomy_genus": "genera", "pathway_humann": "pathways", "ko_humann": "gene families"}

sys.path.insert(0, f"{P}/scripts"); import s19_age_signature as S19
C = S19.cohort()
M = pd.DataFrame({"sample": C.sample_key.to_numpy(), "study": C.study.to_numpy(), "age": C.age.to_numpy(),
                  "group": np.where(C.arm == "old", "65+", "18-39")})
assert len(M) == 1615 and M.study.nunique() == 6 and (M.group == "65+").sum() == 269 and M["sample"].is_unique
SAMPLES = set(M["sample"]); ARM = M.set_index("sample").group; STUDY = M.set_index("sample").study
STUDIES = sorted(M.study.unique())

# ---------------------------------------------------------------- names
tax = pd.read_parquet(f"{P}/resources/backbone/ncbi_taxonomy.parquet", columns=["taxid", "name", "domain_taxid"])
tax["taxid"] = tax.taxid.astype(str)
TNAME = dict(zip(tax.taxid, tax.name)); PROK = set(tax.taxid[tax.domain_taxid.isin([2, 2157])])
KNAME = {}
with gzip.open(f"{P}/staging/cmd3_humann/mapping/map_ko_name.txt.gz", "rt") as fh:
    for line in fh:
        q = line.rstrip("\n").split("\t")
        if len(q) > 1: KNAME[q[0]] = q[1]
PNAME = {}
for f_ in sorted(glob.glob(f"{P}/staging/cmd3_humann/pathway_abundance/*.parquet")):
    for v in pd.read_parquet(f_, columns=["feature_id"]).feature_id.unique():
        if ":" in str(v): PNAME.setdefault(str(v).split(":")[0].strip(), str(v).split(":", 1)[1].strip())


def name_of(layer, fid):
    if layer.startswith("taxonomy"): return TNAME.get(fid) if fid in PROK else None
    if layer.startswith("ko"):
        n = KNAME.get(fid)
        return None if (not n or any(w in n.lower() for w in ("uncharacterized", "hypothetical"))) else n
    return PNAME.get(fid)


# ---------------------------------------------------------------- panel A: per-sample summaries
S = pd.read_parquet(f"{P}/work/s12/B/oos_summaries.parquet",
                    filters=[("layer", "in", ["taxonomy_species", "taxonomy_genus"])])
S = S[S["sample"].isin(SAMPLES)]
# missing at >= 97.5 % (2026-10-29): the s12 tables were written at 0.70; n_missing is recounted with each sample's
# scoring bundle (calls.reads_bundle_of), and the heatmap's expected_but_missing rows below 0.975 are dropped (absent)
sys.path.insert(0, f"{P}/scripts/viz_final"); import calls as CL
BOF_B = CL.reads_bundle_of(pd.read_parquet(f"{P}/work/s12/B/meta.parquet").drop_duplicates("sample"))
_eb = ds.dataset(f"{P}/work/s12/B/oos_scores.parquet").to_table(columns=["sample", "layer", "feature_id", "band", "call"],
      filter=(ds.field("call") == "expected_but_missing") & ds.field("layer").isin(["taxonomy_species", "taxonomy_genus"])
      & ds.field("sample").isin(list(SAMPLES))).to_pandas()
S = CL.summaries975(S, _eb, BOF_B)
R16 = pd.read_parquet(f"{P}/results/s16/loso_predictions_B_pct.parquet")
r16 = R16.set_index("sample")
assert set(M["sample"]) <= set(r16.index) and (r16.reindex(M["sample"]).study.to_numpy() == M.study.to_numpy()).all()
rows = []
for layer, lab in (("taxonomy_species", "species"), ("taxonomy_genus", "genera")):
    d = S[S.layer == layer].set_index("sample").reindex(M["sample"])
    assert d.n_assessed.notna().all(), layer
    tot = d.n_assessed + d.n_missing
    rows.append(pd.DataFrame({"sample": M["sample"].to_numpy(), "layer": lab,
                              "n_features": tot.to_numpy(), "n_assessed": d.n_assessed.to_numpy(),
                              "missing": (d.n_missing / tot).to_numpy(), "below": (d.n_low_raw / tot).to_numpy(),
                              "within": ((d.n_assessed - d.n_low_raw - d.n_high_raw) / tot).to_numpy(),
                              "above": (d.n_high_raw / tot).to_numpy(),
                              "frac_outside": d.frac_outside_raw.to_numpy()}))
A = pd.concat(rows).merge(M, on="sample")
A["deviation_score"] = A["sample"].map(r16.score)
A.to_csv(f"{OUT}/fig4_samples.csv", index=False)
# reference levels for the deviation score: held-out case/control studies (role case_control) of the benchmark
mB = pd.read_parquet(f"{P}/work/s12/B/meta.parquet", columns=["sample", "role"]).drop_duplicates("sample").set_index("sample")
R16["role"] = R16["sample"].map(mB.role)
cc = R16[R16.role == "case_control"]
refl = pd.DataFrame([
    {"metric": "deviation score", "level": "controls", "value": cc.score[cc.y == 0].median(), "n": int((cc.y == 0).sum()),
     "n_studies": cc.study[cc.y == 0].nunique(), "source": "results/s16/loso_predictions_B_pct.parquet, role case_control, y=0"},
    {"metric": "deviation score", "level": "cases", "value": cc.score[cc.y == 1].median(), "n": int((cc.y == 1).sum()),
     "n_studies": cc.study[cc.y == 1].nunique(), "source": "results/s16/loso_predictions_B_pct.parquet, role case_control, y=1"},
    {"metric": "fraction outside", "level": "expected", "value": 0.05, "n": np.nan, "n_studies": np.nan,
     "source": "2.5th-97.5th percentile range: 5 % expected outside by construction"}])
refl.to_csv(f"{OUT}/fig4_reference_levels.csv", index=False)

# summary per group (and within-study AUROCs, as f6_metrics.csv)
summ = []
for lab in ("species", "genera"):
    a = A[A.layer == lab]
    for g, h in a.groupby("group"):
        summ.append({"layer": lab, "group": g, "n": len(h), "within_median": h.within.median(),
                     "within_mean": h.within.mean(), "frac_outside_median": h.frac_outside.median(),
                     "frac_outside_mean": h.frac_outside.mean(),
                     "share_le5pct_outside": (h.frac_outside <= 0.05).mean(),
                     "share_le10pct_outside": (h.frac_outside <= 0.10).mean(),
                     "deviation_median": h.deviation_score.median(),
                     "share_dev_below_cases_median": (h.deviation_score < refl.value[1]).mean()})
summ = pd.DataFrame(summ)
auc = []
for lab in ("species", "genera"):
    a = A[A.layer == lab]
    for met in ("frac_outside", "deviation_score", "within"):
        per = [roc_auc_score((g.group == "65+").astype(int), g[met]) for _, g in a.groupby("study")]
        auc.append({"layer": lab, "metric": met, "auroc_median_over_studies": np.median(per),
                    "auroc_min": min(per), "auroc_max": max(per)})
auc = pd.DataFrame(auc)
summ.to_csv(f"{OUT}/fig4_group_summary.csv", index=False); auc.to_csv(f"{OUT}/fig4_summary_auroc.csv", index=False)
print(summ.round(3).to_string(index=False)); print(auc.round(3).to_string(index=False))

# ---------------------------------------------------------------- panel B: compare
DB = ds.dataset(f"{P}/work/s12/B/oos_scores.parquet")


def van_elteren(x, grp, st):
    """Stratified WMW: returns (z, p) with the 65+ arm as the tested group (z > 0: higher with age)."""
    T = V = 0.0
    for s in np.unique(st):
        k = st == s; xs = x[k]; o = grp[k]
        m, n = o.sum(), (~o).sum(); N = m + n
        r = rankdata(xs)
        _, t = np.unique(xs, return_counts=True)
        var = m * n / 12.0 * ((N + 1) - (t ** 3 - t).sum() / (N * (N - 1)))
        T += (r[o].sum() - m * (N + 1) / 2.0) / (N + 1); V += var / (N + 1) ** 2
    if V <= 0: return 0.0, 1.0
    z = T / np.sqrt(V); return z, 2 * norm.sf(abs(z))


feat_rows, per_rows, heat_long = [], [], []
for layer, lab in LAYERS.items():
    ref = pd.read_parquet(f"{BB}/features/{layer}.parquet", columns=["feature_id", "prevalence_weighted", "p2_5", "p97_5"])
    ref["feature_id"] = ref.feature_id.astype(str)
    ref["name"] = [name_of(layer, f) for f in ref.feature_id]
    elig = ref[(ref.prevalence_weighted >= MIN_PREV) & ref.name.notna()]
    X = DB.to_table(columns=["sample", "feature_id", "band", "percentile", "call"],
                    filter=(ds.field("layer") == layer) & ds.field("sample").isin(list(SAMPLES))
                    & ds.field("feature_id").isin(list(elig.feature_id))).to_pandas()
    X = CL.drop_absent(X.assign(layer=layer), BOF_B).drop(columns=["layer", "band"])   # 0.975 rule (percentiles unaffected)
    W = X.pivot_table(index="sample", columns="feature_id", values="percentile", aggfunc="first")
    # samples profiled for this layer (MetaCardis_2020_a has no HUMAnN profiles: functional layers have 5 studies)
    prof = set(pd.read_parquet(f"{P}/work/s12/B/oos_summaries.parquet", columns=["sample"],
                               filters=[("layer", "==", layer)])["sample"])
    ML = M[M["sample"].isin(prof)]
    W = W.reindex(index=ML["sample"], columns=elig.feature_id).fillna(0.0)          # undetected -> 0th percentile
    grp = (ML.group == "65+").to_numpy(); st = ML.study.to_numpy(); STL = sorted(ML.study.unique())
    print(f"{lab}: {len(elig)} eligible features, {len(X):,} rows, {len(ML)} samples "
          f"({(ML.group == '65+').sum()} aged 65+) in {len(STL)} studies")
    for fid in W.columns:
        x = W[fid].to_numpy()
        z, p = van_elteren(x, grp, st)
        shifts, zs = [], []
        for s in STL:
            k = st == s; o, y = x[k & grp], x[k & ~grp]
            u = mannwhitneyu(o, y, alternative="two-sided")
            mm, nn = len(o), len(y)
            _, t = np.unique(x[k], return_counts=True); Nn = mm + nn
            sd = np.sqrt(mm * nn / 12.0 * ((Nn + 1) - (t ** 3 - t).sum() / (Nn * (Nn - 1))))
            zs.append((u.statistic - mm * nn / 2) / sd if sd > 0 else 0.0)
            sh = float(np.median(o) - np.median(y)); shifts.append(sh)
            per_rows.append({"layer": lab, "feature_id": fid, "study": s, "n_young": nn, "n_old": mm,
                             "med_young": float(np.median(y)), "med_old": float(np.median(o)), "shift": sh,
                             "auroc_old": u.statistic / (mm * nn), "p_mw": u.pvalue,
                             "det_young": float((y > 0).mean()), "det_old": float((o > 0).mean())})
        zst = float(np.sum(zs) / np.sqrt(len(zs)))
        e = elig.set_index("feature_id").loc[fid]
        feat_rows.append({"layer": lab, "feature_id": fid, "name": e["name"], "prevalence_ref": e.prevalence_weighted,
                          "n_studies": len(STL), "n_samples": len(ML), "n_old": int(grp.sum()), "median_shift": float(np.median(shifts)),
                          "mean_shift": float(np.mean(shifts)),
                          "n_studies_up": int(np.sum(np.array(shifts) > 0)), "n_studies_down": int(np.sum(np.array(shifts) < 0)),
                          "z_vanelteren": z, "p_vanelteren": p, "z_stouffer": zst, "p_stouffer": 2 * norm.sf(abs(zst)),
                          "med_young_pooled": float(np.median(x[~grp])), "med_old_pooled": float(np.median(x[grp]))})
    if layer == "taxonomy_genus":
        Wg, Xg = W.copy(), X.copy()
    del X, W

F = pd.DataFrame(feat_rows)
for lab, idx in F.groupby("layer").groups.items():
    F.loc[idx, "q_vanelteren"] = multipletests(F.loc[idx, "p_vanelteren"], method="fdr_bh")[1]
    F.loc[idx, "q_stouffer"] = multipletests(F.loc[idx, "p_stouffer"], method="fdr_bh")[1]
F["direction"] = np.where(F.median_shift > 0, "higher with age", np.where(F.median_shift < 0, "lower with age", "none"))
PS = pd.DataFrame(per_rows)
# per-study agreement with the combined direction
agree = PS.merge(F[["layer", "feature_id", "median_shift"]], on=["layer", "feature_id"])
agree = agree.assign(a=np.sign(agree["shift"]) == np.sign(agree.median_shift)).groupby(["layer", "feature_id"]).a.sum()
F["n_studies_agree"] = F.set_index(["layer", "feature_id"]).index.map(agree).astype(int)
# s19 sensitivity (detected samples only, genus rows of results/s19/age_signature.tsv)
s19 = pd.read_csv(f"{P}/results/s19/age_signature.tsv", sep="\t", dtype={"feature_id": str}).query("layer == 'Genus'")
F = F.merge(s19[["feature_id", "studies", "median_shift"]].rename(columns={"studies": "s19_studies", "median_shift": "s19_median_shift"})
            .assign(layer="genera"), on=["layer", "feature_id"], how="left")
F = F.sort_values(["layer", "p_vanelteren"])
F.to_csv(f"{OUT}/fig4_compare.csv", index=False)
PS.to_csv(f"{OUT}/fig4_compare_per_study.csv", index=False)
for lab, d in F.groupby("layer"):
    print(f"{lab}: {len(d)} features, q<=0.05: {(d.q_vanelteren <= 0.05).sum()} "
          f"(down {((d.q_vanelteren <= 0.05) & (d.median_shift < 0)).sum()}, up {((d.q_vanelteren <= 0.05) & (d.median_shift > 0)).sum()}); "
          f"Stouffer q<=0.05: {(d.q_stouffer <= 0.05).sum()}")
    print(d.head(15)[["name", "median_shift", "n_studies_agree", "z_vanelteren", "q_vanelteren", "q_stouffer"]].round(4).to_string(index=False))
KNOWN = ["Bifidobacterium", "Clostridium", "Akkermansia", "Christensenella", "Faecalibacterium", "Escherichia"]
print(F[F.name.isin(KNOWN)][["name", "median_shift", "n_studies_agree", "q_vanelteren", "s19_studies", "s19_median_shift"]].round(4).to_string(index=False))

# ---------------------------------------------------------------- heatmap: genus percentiles per sample
G = F[F.layer == "genera"]
hg = G[G.q_vanelteren <= 0.05].sort_values("median_shift")
hg = pd.concat([hg, G[G.name.isin(["Bifidobacterium", "Clostridium", "Akkermansia"]) & ~G.feature_id.isin(hg.feature_id)]])
calls = Xg.set_index(["sample", "feature_id"]).call
H = Wg[hg.feature_id].stack().rename("percentile").reset_index()
H.columns = ["sample", "feature_id", "percentile"]
H["call"] = [calls.get((s, f), "absent") for s, f in zip(H["sample"], H.feature_id)]
H = H.merge(hg[["feature_id", "name", "median_shift", "q_vanelteren"]], on="feature_id").merge(M, on="sample")
H.to_csv(f"{OUT}/fig4_heatmap.csv", index=False)
print("heatmap genera:", hg.name.tolist())
print(H.groupby("group").call.value_counts(normalize=True).round(3))
