#!/usr/bin/env python3
"""Per-feature rows for the BICOB figures, chosen by one stated rule instead of by hand.

Rule. For each feature, its out-of-sample reference percentile is used as a score separating the two groups of a
comparison (group B = cases, Hadza, or adults aged 65+; group A = controls, the US participants of the same study, or
adults aged 18-39). The AUROC (B higher -> > 0.5) is computed within each study and averaged over studies with equal
weight, as the benchmark averages per-study AUROCs. Features are ranked by |mean AUROC - 0.5| (ties broken by the
absolute median percentile shift, then by name) and the top k of each layer are drawn.

Percentiles. A sample with no percentile for a feature (expected but absent, not detected, or not assessable) takes
the 0th percentile, as s8_evaluate.py and s8_known_biology.py ("Undetected = 0th percentile") treat absence. For the
functional layers (gene families, pathways) samples in which the feature is neither detected nor expected are left out
of that feature's AUROC instead (expected but absent still counts as 0), and at least 5 samples of each group must
remain in every study.

Hadza. Hadza (350) are compared with the other reference adults of the assembly baseline (the 1,809 of Fig. 5a), all
scored out of sample; this is one pooled AUROC, not a within-study contrast.

Eligible features. (i) Named: taxa with an NCBI name and in Bacteria or Archaea (contig-level hits to eukaryotes and
phages are assignment artifacts, see prep.py); KOs with a map_ko_name entry that is not "uncharacterized" or
"hypothetical"; pathways with a MetaCyc name in the HUMAnN tables. (ii) Carried by >= 50 % of the reference
population, study-weighted (prevalence_weighted of the shipped bundle of that pipeline). (iii) Assessed in every study
of the comparison: at least one sample of each study has a percentile or a call for it.

Per-sample tables: the ones the panels already use (s8 leave-one-study-out scores for C. difficile; s12
out-of-sample scores for colorectal cancer, the Hadza study and ageing).

Writes figures/v2/data/sel_*.csv. Only the *_bicob functions of figures.R read them.
"""
import glob, gzip, os, sys
import numpy as np, pandas as pd, pyarrow.dataset as ds
from sklearn.metrics import roc_auc_score

P = (os.environ.get("CHECKGM_PROJECT") or "/home/classes/bios/270/khoa/meta2/project").rstrip("/")
OUT = f"{P}/figures/v2/data"
BA = f"{P}/refs/gut-assembly-adult-global-v0.8-lenient"; BB = f"{P}/refs/gut-reads-adult-global-v0.2-lenient"
CDI = "PRJEB26165"; HADZA = "PRJEB49206"; MIN_PREV = 0.5; MIN_GRP = 5

tax = pd.read_parquet(f"{P}/resources/backbone/ncbi_taxonomy.parquet", columns=["taxid", "name", "domain_taxid"])
tax["taxid"] = tax.taxid.astype(str)
NAME = dict(zip(tax.taxid, tax.name)); PROK = set(tax.taxid[tax.domain_taxid.isin([2, 2157])])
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
    if layer.startswith("taxonomy"):
        return NAME.get(fid) if fid in PROK else None
    if layer.startswith("ko"):
        n = KNAME.get(fid)
        if not n or any(w in n.lower() for w in ("uncharacterized", "hypothetical")): return None
        return n
    return PNAME.get(fid)


def prevalent(bundle, layer):
    r = pd.read_parquet(f"{bundle}/features/{layer}.parquet", columns=["feature_id", "prevalence_weighted"])
    return dict(zip(r.feature_id.astype(str), r.prevalence_weighted))


def select(X, meta, layer, bundle, k, panel, block):
    """X: sample, feature_id, percentile, call (rows present); meta: sample, study, grp in {A, B}."""
    X = X.assign(feature_id=X.feature_id.astype(str))
    X = X[X["sample"].isin(set(meta["sample"]))]
    prev = prevalent(bundle, layer)
    studies = sorted(meta.study.unique())
    st_of = meta.set_index("sample").study
    seen = X.assign(study=X["sample"].map(st_of)).groupby("feature_id").study.nunique()
    feats = [f for f in seen.index if seen[f] == len(studies) and prev.get(f, 0) >= MIN_PREV and name_of(layer, f)]
    # a row present without a percentile (expected but absent, not assessable) -> 0th percentile
    W = X[X.feature_id.isin(feats)].assign(percentile=lambda d: d.percentile.fillna(0.0)) \
          .pivot_table(index="sample", columns="feature_id", values="percentile", aggfunc="first")
    W = W.reindex(index=meta["sample"], columns=feats)
    func = not layer.startswith("taxonomy")
    # taxonomy: no row (neither detected nor expected) -> 0th percentile too; functional layers: such samples are left
    # out of that feature's AUROC, and a feature needs >= MIN_GRP samples of each group left in every study
    if not func: W = W.fillna(0.0)
    rows = []
    for st, m in meta.groupby("study"):
        yy = (m.grp == "B").astype(int).to_numpy(); w = W.loc[m["sample"]]
        for f in feats:
            x = w[f].to_numpy(); ok = ~np.isnan(x); y = yy[ok]; x = x[ok]
            if (y == 1).sum() < MIN_GRP or (y == 0).sum() < MIN_GRP:
                continue
            rows.append({"study": st, "feature_id": f, "auroc": roc_auc_score(y, x),
                         "med_A": float(np.median(x[y == 0])), "med_B": float(np.median(x[y == 1])),
                         "n_A": int((y == 0).sum()), "n_B": int(y.sum())})
    R = pd.DataFrame(rows); R["shift"] = R.med_B - R.med_A
    nst = R.groupby("feature_id").study.nunique()
    R = R[R.feature_id.map(nst) == len(studies)]; feats = sorted(set(R.feature_id))
    S = R.groupby("feature_id").agg(mean_auroc=("auroc", "mean"), median_shift=("shift", "median"),
                                    n_studies=("study", "nunique")).reset_index()
    S["direction"] = np.where(S.mean_auroc >= 0.5, "higher", "lower")
    agree = R.merge(S[["feature_id", "mean_auroc"]], on="feature_id")
    agree = agree[np.sign(agree.auroc - 0.5) == np.sign(agree.mean_auroc - 0.5)].groupby("feature_id").size()
    S["n_agree"] = S.feature_id.map(agree).fillna(0).astype(int)
    S["name"] = [name_of(layer, f) for f in S.feature_id]; S["prevalence_weighted"] = S.feature_id.map(prev)
    S["strength"] = (S.mean_auroc - 0.5).abs()
    S = S.assign(_s=S.median_shift.abs()).sort_values(["strength", "_s", "name"], ascending=[False, False, True])
    S["rank"] = np.arange(1, len(S) + 1)
    top = S.head(k).copy()
    # row order: B-lower rows first (top of the panel), then B-higher; strongest first within each
    top = top.assign(_d=(top.direction == "higher").astype(int)).sort_values(["_d", "strength"], ascending=[True, False])
    top["order"] = np.arange(1, len(top) + 1)                           # 1 = top row
    top = top.drop(columns=["_s", "_d"]).assign(panel=panel, layer=layer, block=block, n_eligible=len(feats))
    per = X[X.feature_id.isin(set(top.feature_id))].merge(meta, on="sample")
    per = per.assign(block=block, name=per.feature_id.map(dict(zip(top.feature_id, top.name))))
    print(f"{panel}/{layer}: {len(feats)} eligible features in {len(studies)} studies; top {k}:")
    print(top[["name", "mean_auroc", "n_agree", "n_studies", "median_shift"]].round(3).to_string(index=False))
    RANK.append(S.drop(columns=["_s", "strength"]).assign(panel=panel, layer=layer))
    return top, per[["block", "name", "feature_id", "sample", "study", "group", "percentile", "call"]].rename(columns={"percentile": "pct"}), \
        R[R.feature_id.isin(set(top.feature_id))].assign(panel=panel, layer=layer)


def shares(per, meta, top):
    """share of each group's samples in each call per row; denominator every sample of the group, remainder undetected"""
    ng = meta.groupby("group").size(); out = []
    c4 = {"low": "below", "high": "above", "within": "within", "expected_but_missing": "absent"}
    for f, g in per.groupby("feature_id"):
        for grp, n in ng.items():
            c = g[(g.group == grp) & g.call.isin(c4)].call.map(c4).value_counts()
            d = {k: c.get(k, 0) / n for k in ["below", "absent", "within", "above"]}; d["undetected"] = 1 - sum(d.values())
            out.append({"feature_id": f, "group": grp, **{f"share_{k}": v for k, v in d.items()}})
    return pd.DataFrame(out)


FEAT, PER, AUC, RANK = [], [], [], []


def run(panel, Xs, meta, specs):
    for layer, bundle, k, block in specs:
        top, per, au = select(Xs[layer], meta, layer, bundle, k, panel, block)
        sh = shares(per, meta, top)
        gB, gA = meta.loc[meta.grp == "B", "group"].iloc[0], meta.loc[meta.grp == "A", "group"].iloc[0]
        for g_, tag in [(gB, "B"), (gA, "A")]:
            s_ = sh[sh.group == g_].drop(columns="group").set_index("feature_id").add_suffix(f"_{tag}")
            top = top.merge(s_, left_on="feature_id", right_index=True)
        top["group_B"], top["group_A"] = gB, gA
        FEAT.append(top); PER.append(per.assign(panel=panel)); AUC.append(au)


# ---- C. difficile: s8 leave-one-study-out scores, primary analyses, 56 cases vs 14 controls (as prep.py)
inv = pd.read_parquet(f"{P}/work/s0/inventory.parquet", columns=["analysis_id", "cur_Health_status_group", "is_primary_analysis"]).set_index("analysis_id")
sc = pd.read_parquet(f"{P}/work/s8/scores/{CDI}.parquet", columns=["analysis_id", "layer", "feature_id", "percentile", "call"],
                     filters=[("layer", "in", ["taxonomy_family", "ko_eggnog"])]).rename(columns={"analysis_id": "sample"})
ids = sc["sample"].unique()
mc = pd.DataFrame({"sample": ids}); mc = mc[mc["sample"].map(inv.is_primary_analysis).astype(bool)]
mc["group"] = mc["sample"].map(inv.cur_Health_status_group).map({"Diseased": "C. difficile cases", "Healthy": "controls", "Control": "controls"})
mc = mc.dropna(subset=["group"]).assign(study=CDI); mc["grp"] = np.where(mc.group == "controls", "A", "B")
assert mc.grp.value_counts().to_dict() == {"B": 56, "A": 14}, mc.grp.value_counts()
run("cdi", {l: sc[sc.layer == l] for l in ["taxonomy_family", "ko_eggnog"]}, mc,
    [("taxonomy_family", BA, 8, "bacterial families"), ("ko_eggnog", BA, 4, "gene families")])

# ---- colorectal cancer: the nine read-pipeline cohorts, s12 out-of-sample scores (as prep.py's f3_range_crc_samples)
mB = pd.read_parquet(f"{P}/work/s12/B/meta.parquet")
crc_st = sorted(pd.read_csv(f"{P}/results/s12/disease_atlas_B_features.tsv", sep="\t").query("condition == 'CRC'").study.unique())
assert len(crc_st) == 9
mr = mB[(mB.role == "case_control") & mB.study.isin(crc_st)][["sample", "study", "is_healthy"]].copy()
mr["group"] = np.where(mr.is_healthy, "controls", "CRC patients"); mr["grp"] = np.where(mr.is_healthy, "A", "B"); mr = mr.drop(columns="is_healthy")
DB = ds.dataset(f"{P}/work/s12/B/oos_scores.parquet")
def load(dset, samples, layer):
    return dset.to_table(columns=["sample", "feature_id", "percentile", "call"],
                         filter=(ds.field("layer") == layer) & ds.field("sample").isin(list(samples))).to_pandas()
run("crc", {l: load(DB, mr["sample"], l) for l in ["taxonomy_family", "pathway_humann"]}, mr,
    [("taxonomy_family", BB, 6, "bacterial families"), ("pathway_humann", BB, 6, "pathways")])

# ---- Hadza (350) vs the other reference adults of the assembly baseline (the "other adults" of Fig. 5a: reference-pool
# and held-out healthy adults of every study but PRJEB49206 and PRJEB26165), all scored out of sample (s12). Not a
# within-study contrast: one AUROC over the two pooled groups (the `study` column below is the comparison's label;
# `src_study` keeps each sample's own study).
mA = pd.read_parquet(f"{P}/work/s12/A/meta.parquet").drop_duplicates("sample")
ok_ = mA.role.isin(["reference_pool", "heldout_healthy"])
hz_ = mA[ok_ & (mA.study == HADZA) & (mA.country == "Tanzania")]
# Fig. 5a's "other adults" (prep.py f5_frac.csv) exclude only PRJEB49206; they include the 14 healthy controls of
# PRJEB26165, which are reference adults scored out of sample like the rest (excluding them as well gives 1,795)
ot_ = mA[ok_ & (mA.study != HADZA)]
assert ot_.study.eq(CDI).sum() == 14
mh = pd.concat([hz_.assign(group="Hadza (Tanzania)", grp="B"), ot_.assign(group="Other baseline studies", grp="A")])
mh = mh[["sample", "study", "group", "grp"]].rename(columns={"study": "src_study"}).assign(study="Hadza vs other adults")
assert mh.grp.value_counts().to_dict() == {"B": 350, "A": 1809}, mh.grp.value_counts()
DA = ds.dataset(f"{P}/work/s12/A/oos_scores.parquet")
K_H = int(os.environ.get("SEL_K_HADZA_KO", "3"))
def load_prev(dset, samples, layer, bundle):   # only features that can pass the prevalence filter, to keep memory small
    pv = prevalent(bundle, layer); keep = [f for f, v in pv.items() if v >= MIN_PREV]
    return dset.to_table(columns=["sample", "feature_id", "percentile", "call"],
                         filter=(ds.field("layer") == layer) & ds.field("sample").isin(list(samples)) & ds.field("feature_id").isin(keep)).to_pandas()
run("hadza", {l: load_prev(DA, mh["sample"], l, BA) for l in ["taxonomy_genus", "ko_eggnog"]}, mh,
    [("taxonomy_genus", BA, 6, "genera"), ("ko_eggnog", BA, K_H, "gene families")])

# ---- ageing: 65+ vs 18-39 reference adults within the six studies of s19 (read pipeline, s12 out-of-sample)
sys.path.insert(0, f"{P}/scripts"); import s19_age_signature as S19
ag = S19.cohort()
ma = pd.DataFrame({"sample": ag.sample_key, "study": ag.study, "group": np.where(ag.arm == "old", "65+", "18-39"),
                   "grp": np.where(ag.arm == "old", "B", "A")})
assert ma.study.nunique() == 6
run("age", {"taxonomy_genus": load(DB, ma["sample"], "taxonomy_genus")}, ma, [("taxonomy_genus", BB, 6, "genera")])

F = pd.concat(FEAT, ignore_index=True)
F.drop(columns=["strength"]).to_csv(f"{OUT}/sel_features.csv", index=False)
pd.concat(RANK, ignore_index=True).to_csv(f"{OUT}/sel_ranking.csv", index=False)   # every eligible feature, ranked
pd.concat(AUC, ignore_index=True).to_csv(f"{OUT}/sel_auroc_per_study.csv", index=False)
Pp = pd.concat(PER, ignore_index=True)
for pn in ["cdi", "crc", "hadza"]:
    Pp[Pp.panel == pn].drop(columns="panel").to_csv(f"{OUT}/sel_{pn}_samples.csv", index=False)
pd.concat([mc.assign(panel="cdi"), mr.assign(panel="crc"), mh.assign(panel="hadza"), ma.assign(panel="age")]) \
  .to_csv(f"{OUT}/sel_meta.csv", index=False)
print("written sel_features.csv, sel_auroc_per_study.csv, sel_{cdi,crc,hadza}_samples.csv, sel_meta.csv")
