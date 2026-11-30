#!/usr/bin/env python3
"""Tidy data for final Figure 5: Hadza hunter-gatherers (PRJEB49206, Carter et al. 2023) against US adults, assembly pipeline.

Groups (work/s12/A/meta.parquet, roles reference_pool or heldout_healthy, every sample scored out of sample: the pool
studies against the baseline rebuilt without their own study, the held-out healthy studies against the full baseline):
  Hadza          PRJEB49206, country Tanzania                            (350)
  US, same study PRJEB49206, country United States                       (12)   protocol-matched comparison
  US adults      other baseline studies, country United States          (638)  subset of "other adults"
  other adults   every other study (prep_select.py / prep.py definition) (1,809)
The 3 Nepali pool samples of PRJEB49206 are left out (prep.py does the same).

Outputs figures/final/data/fig5_*.csv:
  fig5_samples.csv      sample, group, src_study, country
  fig5_frac.csv         per sample x layer (family, genus, gene families = eggNOG KO) fraction outside, n_assessed, ...
  fig5_score.csv        per sample deviation score (shipped assembly model applied with checkgm.healthscore), n present
  fig5_score_ref.csv    leave-one-study-out scores of the 11 assembly case/control studies (results/s8, cases/controls)
  fig5_score_drivers.csv  mean contribution per model feature per group (what moves the Hadza score)
  fig5_score_check.csv  verification of the scoring path on the training studies (per-study AUROC, rho vs LOSO)
  fig5_calls.csv        per feature x group shares in the five calls for the drawn rows: genera, the 8 most often above
                        and the 4 most often below the range in the Hadza; gene families, 4 and 4
  fig5_rank.csv         every eligible feature with its Hadza shares (the ranking the top rows come from)
  fig5_range.csv        per sample percentile and call for the key genera (range glyphs)
"""
import gzip, json, os, sys
import numpy as np, pandas as pd, pyarrow.dataset as ds
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import calls as CL   # presence/absence calls at 0.975 (calls.py)
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

P = (os.environ.get("CHECKGM_PROJECT") or "/home/classes/bios/270/khoa/meta2/project").rstrip("/")
FO_MISSING = os.environ.get("CHECKGM_FO_MISSING") == "1"   # variant: checkGM-FO counts missing: unexpected
OUT = f"{P}/figures/final/data"; os.makedirs(OUT, exist_ok=True)
BA = f"{P}/refs/gut-assembly-adult-global-v0.8-lenient"
PKG = "/home/classes/bios/270/khoa/meta2/project/scripts_nohadza/pkg"   # shadow package: holds the refitted assembly model
sys.path.insert(0, PKG)
from checkgm import healthscore as HS   # noqa: E402

HADZA = "PRJEB49206"; MIN_PREV = 0.5
G_HZ, G_USS, G_USR, G_OT = "Hadza", "US, same study", "US adults", "other adults"

# ------------------------------------------------------------------ groups
mA = pd.read_parquet(f"{P}/work/s12/A/meta.parquet").drop_duplicates("sample")
ok = mA.role.isin(["reference_pool", "heldout_healthy"])
hz = mA[ok & (mA.study == HADZA) & (mA.country == "Tanzania")]
us = mA[ok & (mA.study == HADZA) & (mA.country == "United States")]
ot = mA[ok & (mA.study != HADZA)]
usr = ot[ot.country == "United States"]
assert (len(hz), len(us), len(ot), len(usr)) == (350, 12, 1809, 638), (len(hz), len(us), len(ot), len(usr))

# One sample per individual.  cur_Subject_ID (work/s0/inventory.parquet) is the curated per-person key; where a study
# left it blank or filled it with a timepoint label it identifies nobody, so those samples are kept as they are rather
# than collapsed into one.  PRJEB49206 carries a per-specimen qiita id in that field, so the Hadza and the US
# participants of their study cannot be de-duplicated here and are kept whole.  Within a (study, subject) the kept
# sample is the first analysis id, which does not depend on the measurement.
PLACEHOLDER = {"", "baseline", "NA", "na", "unknown", "none"}
SUBJ = pd.read_parquet(f"{P}/work/s0/inventory.parquet").drop_duplicates("analysis_id").set_index("analysis_id").cur_Subject_ID
# PRJEB49206 is longitudinal and its curated field holds a per-specimen id, so the person comes from elsewhere:
# the Tanzanian samples through qiita study 11358's host_subject_id (staging/qiita/, see its README), the US
# participants through the fefifo_<participant>_<timepoint> alias.  Same rule in scripts/viz2/prep{,_select}.py.
QIITA = pd.read_csv(f"{P}/staging/qiita/qiita_11358_sample_information.txt", sep="\t", dtype=str,
                    low_memory=False).drop_duplicates("sample_name").set_index("sample_name").host_subject_id


def subject_key(samples):
    raw = pd.Series(samples, index=samples).map(SUBJ).fillna("")
    qid = raw.str.replace("^qiita_sid_11358:", "", regex=True)
    key = raw.where(~raw.str.startswith("qiita_sid_11358:"), qid.map(QIITA).fillna(""))
    key = key.where(~raw.str.startswith("fefifo_"), raw.str.extract(r"^(fefifo_\d+)", expand=False))
    return key.fillna("")


def one_per_subject(df, label, drop_unidentified=False):
    """One sample per individual.  A sample whose subject id is a placeholder normally identifies nobody and is kept as
    itself, which is right for a cross-sectional study.  For PRJEB49206 it is not: the study is longitudinal, so a
    sample whose person cannot be established may well be a second sample of someone already counted, and keeping it
    overstates the number of individuals.  Four Tanzanian samples are in that position (ERS9106181-ERS9106184, a later
    submission to the bioproject, absent from qiita 11358's public sample information, which enumerates only 955 of the
    study's samples), so the Hadza group drops them: 169 rows -> 165 established individuals."""
    d = df.assign(subj=subject_key(df["sample"].to_numpy()).to_numpy())
    named = ~d.subj.isin(PLACEHOLDER)
    keep = set(d[named].sort_values("sample").groupby(["study", "subj"])["sample"].first())
    if not drop_unidentified:
        keep |= set(d.loc[~named, "sample"])
    out = df[df["sample"].isin(keep)]
    print(f"  dedup {label}: {len(df)} -> {len(out)} ({len(df) - len(out)} removed; {int((~named).sum())} without a"
          f" usable subject id, {'dropped' if drop_unidentified else 'kept'})")
    return out


hz = one_per_subject(hz, G_HZ, drop_unidentified=True)
us = one_per_subject(us, G_USS)
ot = one_per_subject(ot, G_OT)
usr = one_per_subject(usr, G_USR)
S = pd.concat([hz.assign(group=G_HZ), us.assign(group=G_USS), usr.assign(group=G_USR), ot.assign(group=G_OT)])
S = S[["sample", "group", "study", "country", "role"]].rename(columns={"study": "src_study"})
S.to_csv(f"{OUT}/fig5_samples.csv", index=False)
ALL = sorted(set(S["sample"]))   # 2,171 distinct samples (US adults are also other adults)
NG = S.groupby("group").size().to_dict(); print("groups", NG)

# ------------------------------------------------------------------ fraction outside
LAY = {"taxonomy_family": "family", "taxonomy_genus": "genus", "ko_eggnog": "gene families"}
sm = pd.read_parquet(f"{P}/work/s12/A/oos_summaries.parquet")
sm = sm[sm["sample"].isin(set(ALL))]
fr = S[["sample", "group"]].merge(sm[sm.layer.isin(LAY)], on="sample")
fr["layer"] = fr.layer.map(LAY)
fr[["sample", "group", "layer", "n_assessed", "n_low_raw", "n_high_raw", "n_missing", "frac_outside_raw"]] \
    .to_csv(f"{OUT}/fig5_frac.csv", index=False)
print((fr.groupby(["layer", "group"]).frac_outside_raw.median() * 100).round(2).unstack())

# ------------------------------------------------------------------ deviation score (shipped assembly model)
mp_pkg = f"{PKG}/checkgm/health_score_model_assembly.json"; mp_ws = f"{P}/results/s8/health_score_A_model.json"
assert json.load(open(mp_pkg)) == json.load(open(mp_ws)), "package and workspace assembly models differ"
model = HS.load_model(mp_pkg)
assert model["pipeline"] == "assembly"
pct_keys = {}
for (kind, lay, key) in model["parsed"]:
    if kind == "pct": pct_keys.setdefault(lay, set()).add(str(key))
DA = ds.dataset(f"{P}/work/s12/A/oos_scores.parquet")


def model_inputs(samples):
    parts = []
    for lay, keys in pct_keys.items():
        parts.append(DA.to_table(columns=["sample", "layer", "feature_id", "percentile"],
                                 filter=(ds.field("layer") == lay) & ds.field("sample").isin(list(samples))
                                 & ds.field("feature_id").isin(sorted(keys))).to_pandas())
    sc = pd.concat(parts).rename(columns={"sample": "analysis_id"})
    su = sm_all[sm_all["sample"].isin(set(samples))].rename(columns={"sample": "analysis_id"})
    return sc, su


sm_all = pd.read_parquet(f"{P}/work/s12/A/oos_summaries.parquet")


def score(samples):
    sc, su = model_inputs(samples)
    V, present = HS.matrix(sc, su, model)
    C, s = HS._contributions(V, model)
    return V, present, C, s


V, present, C, s = score(ALL)
sc_df = pd.DataFrame({"sample": V.index, "score": s, "n_features_present": present.sum(1), "n_features": present.shape[1]})
sco = S[["sample", "group"]].merge(sc_df, on="sample")
sco.to_csv(f"{OUT}/fig5_score.csv", index=False)
print("score medians", sco.groupby("group").score.median().round(3).to_dict())

# drivers: mean contribution per feature per group, and the Hadza-minus-other-adults difference
Cd = pd.DataFrame(C, index=V.index, columns=V.columns)
rows = []
for g, ids in S.groupby("group")["sample"]:
    m = Cd.loc[list(ids)].mean()
    rows.append(pd.DataFrame({"feature": m.index, "group": g, "mean_contribution": m.values}))
drv = pd.concat(rows).pivot(index="feature", columns="group", values="mean_contribution").reset_index()
drv["hadza_minus_other"] = drv[G_HZ] - drv[G_OT]
coef = {f["name"]: f["coef"] for f in model["features"]}; drv["coef"] = drv.feature.map(coef)
tax = pd.read_parquet(f"{P}/resources/backbone/ncbi_taxonomy.parquet", columns=["taxid", "name", "domain_taxid"])
tax["taxid"] = tax.taxid.astype(str); NAME = dict(zip(tax.taxid, tax.name)); PROK = set(tax.taxid[tax.domain_taxid.isin([2, 2157])])
KNAME = {}
with gzip.open(f"{P}/staging/cmd3_humann/mapping/map_ko_name.txt.gz", "rt") as fh:
    for line in fh:
        q = line.rstrip("\n").split("\t")
        if len(q) > 1: KNAME[q[0]] = q[1]


def label(f):
    a, b = f.split(":", 1)
    if a in ("family", "genus"): return f"{a} {NAME.get(b, b)}"
    if a == "ko_eggnog": return f"KO {b} {KNAME.get(b, '')}".strip()
    return f
drv["label"] = drv.feature.map(label)
drv.sort_values("hadza_minus_other", key=abs, ascending=False).to_csv(f"{OUT}/fig5_score_drivers.csv", index=False)

# reference: leave-one-study-out scores of the 11 case/control studies (each scored by the model refitted without it)
lo = pd.read_parquet(f"{P}/results/s8/loso_predictions_l1.parquet").query("feature_set == 'reference_relative'")
lo.assign(group=np.where(lo.y == 1, "cases", "controls"))[["analysis_id", "study", "group", "score"]] \
    .to_csv(f"{OUT}/fig5_score_ref.csv", index=False)

# verification: the same scoring path applied to the 11 training studies (their s12 rows are the work/s8/scores
# percentiles, against the bundle without each study). In-sample, so per-study AUROC should sit near the within-study
# CV AUROC and above the LOSO AUROC, and the scores should rank-correlate with the LOSO scores.
tr = lo.analysis_id.unique()
Vt, pt_, Ct, st_ = score(tr)
chk = pd.DataFrame({"analysis_id": Vt.index, "score_full": st_}).merge(lo, on="analysis_id")
au = pd.read_csv(f"{P}/results/s8/loso_auroc_l1.tsv", sep="\t").query("feature_set == 'reference_relative' and study != 'POOLED'")
rows = []
for st, g in chk.groupby("study"):
    rows.append({"study": st, "n": len(g), "auroc_full_model_insample": roc_auc_score(g.y, g.score_full),
                 "auroc_loso_recomputed": roc_auc_score(g.y, g.score), "spearman_full_vs_loso": spearmanr(g.score_full, g.score)[0]})
ck = pd.DataFrame(rows).merge(au[["study", "auroc_loso", "auroc_within_study_cv"]], on="study")
ck.to_csv(f"{OUT}/fig5_score_check.csv", index=False)
print(ck.round(3).to_string(index=False))
print("pooled in-sample AUROC", round(roc_auc_score(chk.y, chk.score_full), 3), "n", len(chk),
      "| control median", round(chk[chk.y == 0].score_full.median(), 3), "case median", round(chk[chk.y == 1].score_full.median(), 3))

# ------------------------------------------------------------------ per-feature calls (prep_select.py eligibility)
def prevalent(layer):
    r = pd.read_parquet(f"{BA}/features/{layer}.parquet", columns=["feature_id", "prevalence_weighted"])
    return dict(zip(r.feature_id.astype(str), r.prevalence_weighted))


def name_of(layer, fid):
    if layer == "taxonomy_genus": return NAME.get(fid) if fid in PROK else None
    n = KNAME.get(fid)
    if not n or any(w in n.lower() for w in ("uncharacterized", "hypothetical")): return None
    return n


C4 = {"low": "below", "high": "above", "within": "within", "expected_but_missing": "missing"}
BOF = CL.assembly_bundle_of(mA[ok])
calls, ranks, rng = [], [], []
for layer, blk, k_up, k_dn in [("taxonomy_genus", "genera", 8, 4), ("ko_eggnog", "gene families", 6, 6)]:   # 12 rows each, so c and d fill equally
    pv = prevalent(layer); keep = sorted(f for f, v in pv.items() if v >= MIN_PREV)
    X = DA.to_table(columns=["sample", "feature_id", "band", "percentile", "call"],
                    filter=(ds.field("layer") == layer) & ds.field("sample").isin(ALL) & ds.field("feature_id").isin(keep)).to_pandas()
    # eligibility as prep_select.py: named prokaryote / named KO, prevalence >= 0.5, assessed in the comparison (a row
    # with a percentile or a call in at least one Hadza sample and one other-adult sample)
    grp_of = S.groupby("sample").group.apply(set)
    seen_h = set(X[X["sample"].isin(set(hz["sample"]))].feature_id); seen_o = set(X[X["sample"].isin(set(ot["sample"]))].feature_id)
    elig = [f for f in keep if f in seen_h and f in seen_o and name_of(layer, f)]
    X = X[X.feature_id.isin(elig)]
    X["c"] = X.call.map(C4)
    # missing at 0.975 (calls.py): an expected_but_missing row (written at 0.70) stays missing only where >= 97.5 % of the
    # reference adults of the sample's depth band carry the feature, in the bundle that scored the sample (Hadza and other
    # pool studies: the bundle without their study; held-out: base); otherwise it is absent, as in reference (no row)
    X["bundle"] = X["sample"].map(BOF); pvb = np.full(len(X), np.nan)
    for b_, ix in X.groupby("bundle").indices.items():
        pvb[ix] = CL.band_prevalence(X.iloc[ix], b_, layer)
    X["prev_band"] = pvb
    X = X[~((X.call == "expected_but_missing") & ~CL.is_missing(X.call, pvb))].copy()
    sh = []
    for g, ids in S.groupby("group")["sample"]:
        xs = X[X["sample"].isin(set(ids))]
        t = xs.groupby("feature_id").c.value_counts().unstack(fill_value=0).reindex(index=elig, columns=["missing", "below", "within", "above"], fill_value=0) / len(ids)
        t["absent"] = 1 - t.sum(axis=1)   # no row: undetected and not expected, "absent, as in reference"
        sh.append(t.assign(group=g, n_group=len(ids)).reset_index())
    sh = pd.concat(sh); sh["layer"] = layer; sh["block"] = blk; sh["name"] = sh.feature_id.map(lambda f: name_of(layer, f))
    h = sh[sh.group == G_HZ].set_index("feature_id")
    o = sh[sh.group == G_OT].set_index("feature_id")
    R = pd.DataFrame({"name": h.name, "hz_below": h.below, "hz_above": h.above,
                      "hz_missing": h.missing, "ot_below": o.below, "ot_above": o.above, "ot_missing": o.missing,
                      "prevalence_weighted": [pv[f] for f in h.index]})
    R["hz_outside"] = R.hz_below + R.hz_above            # rank: share of Hadza above or below the range
    R["hz_low_or_missing"] = R.hz_below + R.hz_missing
    R["direction"] = np.where(R.hz_above >= R.hz_below, "above", "below")
    R = R.sort_values(["hz_outside", "name"], ascending=[False, True]); R["rank"] = np.arange(1, len(R) + 1)
    R = R.reset_index().assign(layer=layer, block=blk, n_eligible=len(R))
    ranks.append(R)
    # rows drawn: the k_up features most often above the range in the Hadza and the k_dn most often below it
    up = R[R.direction == "above"].sort_values(["hz_above", "name"], ascending=[False, True]).head(k_up)
    dn = R[R.direction == "below"].sort_values(["hz_below", "name"], ascending=[False, True]).head(k_dn)
    top = list(up.feature_id) + list(dn.feature_id)
    print(f"{blk}: {len(R)} eligible; drawn:"); print(R[R.feature_id.isin(top)][["name", "hz_above", "hz_below", "hz_missing", "ot_above", "ot_below"]].round(3).to_string(index=False))
    calls.append(sh[sh.feature_id.isin(top)].merge(R[["feature_id", "rank", "direction"]], on="feature_id"))
    if layer == "taxonomy_genus":
        key = {"157": "Treponema", "1266": "Sarcina", "29521": "Brachyspira", "838": "Prevotella", "1678": "Bifidobacterium"}
        assert all(f in elig for f in key), [f for f in key if f not in elig]
        xr = X[X.feature_id.isin(key)]
        for f, nm in key.items():
            for g, ids in S.groupby("group")["sample"]:
                d = pd.DataFrame({"sample": list(ids)}).merge(xr[xr.feature_id == f][["sample", "percentile", "c"]].rename(columns={"c": "call"}), on="sample", how="left")
                rng.append(d.assign(feature_id=f, name=nm, group=g, rank=int(R.loc[R.feature_id == f, "rank"].iloc[0])))
pd.concat(calls).to_csv(f"{OUT}/fig5_calls.csv", index=False)
pd.concat(ranks).to_csv(f"{OUT}/fig5_rank.csv", index=False)
rg = pd.concat(rng); rg["call"] = rg.call.fillna("absent")
rg.to_csv(f"{OUT}/fig5_range.csv", index=False)
print("written", sorted(f for f in os.listdir(OUT) if f.startswith("fig5_")))

# ------------------------------------------------------------------ missing at 0.975 per sample, all scored features
# (every bundle feature of the layer, not only the drawn rows), Hadza against the other groups, with the 0.70 counts of the
# score tables for the change log; checkGM-FO does not depend on the rule (recomputed from the package calls)
mm = []
for layer, lab in LAY.items():
    t = DA.to_table(columns=["sample", "feature_id", "band", "call"], filter=(ds.field("layer") == layer) & ds.field("sample").isin(ALL)).to_pandas()
    t = CL.with_bundle_prevalence(t, BOF, layer)
    t["m975"] = CL.is_missing(t.call, t.prev_band); t["m070"] = t.call == "expected_but_missing"
    t["out"] = t.call.isin(["low", "high"]); t["ass"] = t.call.isin(["low", "high", "within"])
    g = t.groupby("sample").agg(n_missing975=("m975", "sum"), n_missing070=("m070", "sum"), n_out=("out", "sum"), n_assessed=("ass", "sum")).reset_index()
    g["layer"] = lab; mm.append(g); del t
MS = pd.concat(mm)
MS["fo_recomputed"] = MS.n_out / MS.n_assessed
chk = MS.merge(fr[["sample", "layer", "frac_outside_raw", "n_missing"]].drop_duplicates(), on=["sample", "layer"])
if not FO_MISSING:   # in the variant definition it does, by design
    assert np.allclose(chk.fo_recomputed, chk.frac_outside_raw), "checkGM-FO must not depend on the missing rule"
assert (chk.n_missing070 == chk.n_missing).all(), "the 0.70 counts must be the score tables' n_missing"
MS = S[["sample", "group"]].merge(MS, on="sample")
MS.to_csv(f"{OUT}/fig5_missing.csv", index=False)
print("missing per sample (median, mean):\n", MS.groupby(["layer", "group"])[["n_missing975", "n_missing070"]].agg(["median", "mean"]).round(2).to_string())
