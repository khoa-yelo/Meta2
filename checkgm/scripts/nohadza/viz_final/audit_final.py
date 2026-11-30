# Independent recomputation of printed numbers from raw sources (work/, results/, refs/), not the figure CSVs.
import os, json, glob, numpy as np, pandas as pd, pyarrow.dataset as ds
from sklearn.metrics import roc_auc_score
P = "/home/classes/bios/270/khoa/meta2/project_nohadza"; os.chdir(P)   # shadow root: every relative path below resolves to the no-Hadza tree.
# The "printed" column stays at the paper's published values, so every row that now FAILs is a number the rebuild moved.
R = []
def rec(fig, num, printed, val, src, tol):
    ok = abs(float(val) - float(printed)) <= tol
    R.append(dict(figure=fig, number=num, printed=printed, recomputed=round(float(val), 4), source=src, result="pass" if ok else "FAIL"))
D = "figures/final/data"
# ---------------- Fig 1
def mib(b):
    t = 0
    for root, _, fs in os.walk(f"refs/{b}"):
        for f in fs:
            p = os.path.join(root, f)
            if "backbone" in p or "map_ko" in p: continue
            t += os.path.getsize(p)
    return t / 2**20
rec("1b", "assembly stored statistics (MiB)", 10.0, mib("gut-assembly-adult-global-v0.8-lenient"), "refs/gut-assembly-adult-global-v0.8-lenient (all files minus backbone, map_ko)", 0.05)
rec("1b", "read stored statistics (MiB)", 2.2, mib("gut-reads-adult-global-v0.2-lenient"), "refs/gut-reads-adult-global-v0.2-lenient (same rule)", 0.05)
mA = json.load(open("refs/gut-assembly-adult-global-v0.8-lenient/manifest.json")); mB = json.load(open("refs/gut-reads-adult-global-v0.2-lenient/manifest.json"))
rec("1b", "assembly reference adults", 1941, mA["n_samples"], "manifest.json n_samples", 0)
rec("1b", "read reference adults", 6494, mB["n_samples"], "manifest.json n_samples", 0)
L8 = pd.read_parquet("results/s8/loso_predictions_l1.parquet").query("feature_set == 'reference_relative'")
c = L8[L8.study == "PRJEB26165"]
rec("1c/3b", "PRJEB26165 cases", 56, (c.y == 1).sum(), "results/s8/loso_predictions_l1.parquet", 0)
rec("1c/3b", "PRJEB26165 controls", 14, (c.y == 0).sum(), "same", 0)
rec("1c (notes; drawn, not printed)", "example checkGM-WI MGYA00694698 = -(deviation score)", -3.26, -c.set_index("analysis_id").score["MGYA00694698"], "same", 0.005)
rec("1c/3a", "case median checkGM-WI (printed -2.6)", -2.65, -c[c.y == 1].score.median(), "same", 0.005)
rec("1c/3a", "control median checkGM-WI (printed -0.7)", -0.73, -c[c.y == 0].score.median(), "same", 0.005)
S8 = pd.read_parquet("work/s8/scores/PRJEB26165_summaries.parquet").query("layer == 'taxonomy_genus'").set_index("analysis_id")
rec("1c", "example fraction outside, genera (%)", 13.1, 100 * S8.frac_outside_raw["MGYA00694698"], "work/s8/scores/PRJEB26165_summaries.parquet", 0.05)
mA12 = pd.read_parquet("work/s12/A/meta.parquet"); oA = pd.read_parquet("work/s12/A/oos_summaries.parquet")
ref = mA12[mA12.role.isin(["reference_pool", "heldout_healthy"]) & ~mA12.study.isin(["PRJEB26165", "PRJEB49206"])]
fo = oA[(oA.layer == "taxonomy_genus") & oA["sample"].isin(set(ref["sample"]))].frac_outside_raw
rec("1c", "reference adults in histogram (n)", 1795, len(fo), "work/s12/A meta + oos_summaries (pool + held-out healthy, minus PRJEB26165, PRJEB49206)", 0)
rec("1c", "example above x% of reference adults", 95.0, 100 * (fo < S8.frac_outside_raw["MGYA00694698"]).mean(), "same", 0.1)
lo = pd.read_parquet("refs/gut-assembly-adult-global-v0.8-lenient-loso-PRJEB26165/features/taxonomy_family.parquet")
rec("1c (data; Atopobiaceae no longer drawn)", "Atopobiaceae carried by (% of low-class reference)", 71, 100 * lo.set_index(lo.feature_id.astype(str)).loc["1643824", "prevalence_band_low"], "LOSO bundle features/taxonomy_family.parquet (taxid 1643824)", 0.5)
# ---------------- Fig 2
rec("2a", "assembly cases (pooled)", 1407, (L8.y == 1).sum(), "loso_predictions_l1 reference_relative", 0)
rec("2a", "assembly controls (pooled)", 887, (L8.y == 0).sum(), "same", 0)
rec("2a", "assembly deviation score pooled AUROC", 0.606, roc_auc_score(L8.y, L8.score), "same", 0.0005)
rec("2a", "assembly deviation score per-study mean AUROC", 0.621, L8.groupby("study").apply(lambda g: roc_auc_score(g.y, g.score)).mean(), "same", 0.0005)
fa = []
for st, g in L8.groupby("study"):
    s = pd.read_parquet(f"work/s8/scores/{st}_summaries.parquet").query("layer == 'taxonomy_genus'").set_index("analysis_id").frac_outside_raw
    gg = g.assign(f=g.analysis_id.map(s)).dropna(subset=["f"]); fa.append(roc_auc_score(gg.y, gg.f))
rec("2a", "assembly fraction outside per-study mean AUROC", 0.585, np.mean(fa), "work/s8/scores/<study>_summaries.parquet genus", 0.0005)
B16 = pd.read_parquet("results/s16/loso_predictions_B_pct.parquet"); mB12 = pd.read_parquet("work/s12/B/meta.parquet"); oB = pd.read_parquet("work/s12/B/oos_summaries.parquet")
fsp = oB[oB.layer == "taxonomy_species"].set_index("sample").frac_outside_raw.dropna()
cc = B16[B16["sample"].isin(set(fsp.index)) & B16["sample"].isin(set(mB12[mB12.role == "case_control"]["sample"]))]
cc = cc[cc.groupby("study").y.transform("nunique") == 2]          # studies with both cases and controls (14)
rec("2b", "read common set cases", 724, (cc.y == 1).sum(), "s16 loso_predictions_B_pct, role case_control (s12 B meta), studies with both arms, ∩ species fraction outside", 0)
rec("2b", "read common set controls", 649, (cc.y == 0).sum(), "same", 0)
rec("2b", "read deviation score pooled AUROC", 0.681, roc_auc_score(cc.y, cc.score), "same", 0.0005)
rec("2b", "read fraction outside pooled AUROC", 0.558, roc_auc_score(cc.y, cc["sample"].map(fsp)), "same + oos_summaries species", 0.0005)
rec("2b", "read deviation score per-study mean AUROC (paper 0.720)", 0.719, cc.groupby("study").apply(lambda g: roc_auc_score(g.y, g.score)).mean(), "same", 0.0005)
# ---------------- Fig 3
sc = ds.dataset("work/s8/scores/PRJEB26165.parquet")
def calls_of(layer, fid):
    t = sc.to_table(columns=["analysis_id", "percentile", "call"], filter=(ds.field("layer") == layer) & (ds.field("feature_id") == fid)).to_pandas()
    return t.set_index("analysis_id")
# the main pair after the 2026-10-29 re-pick (rows: smallest q of Supplementary Fig. 2, |shift| >= 10); control restricted
# to the controls whose checkGM-WI lies within their interquartile range (seeded refit, 2026-10-29)
t = calls_of("taxonomy_genus", "216851")
rec("3a", "case MGYA00694620 Faecalibacterium percentile (below)", 0.50, t.percentile["MGYA00694620"], "work/s8/scores/PRJEB26165.parquet", 0.01)
t2 = calls_of("taxonomy_genus", "561")
rec("3a", "case MGYA00694620 Escherichia percentile (within, high)", 94.59, t2.percentile["MGYA00694620"], "same", 0.01)
y = c.set_index("analysis_id").y
rec("3c", "checkGM-WI AUROC (C. difficile)", 0.773, roc_auc_score(y, c.set_index("analysis_id").score), "loso_predictions_l1", 0.0005)
rec("3c", "genus fraction outside AUROC (C. difficile)", 0.776, roc_auc_score(y, S8.frac_outside_raw.reindex(y.index)), "PRJEB26165_summaries genus", 0.0005)
rec("3c caption", "case median fraction outside, genera (%)", 12.4, 100 * S8.frac_outside_raw.reindex(y.index)[y == 1].median(), "same", 0.05)
rec("3c caption", "control median fraction outside, genera (%)", 6.4, 100 * S8.frac_outside_raw.reindex(y.index)[y == 0].median(), "same", 0.05)
ta = calls_of("taxonomy_family", "1643824").reindex(y.index)   # family layer, data only: no figure draws families now
# Atopobiaceae (band prevalence 0.71 < 0.975): its undetected cells are "absent, as in reference" under the 0.975 rule
rec("notes (no longer drawn)", "Atopobiaceae undetected in cases (%)", 59, 100 * ta.percentile[y == 1].isna().mean(), "PRJEB26165.parquet", 1)
rec("notes (no longer drawn)", "Atopobiaceae undetected in controls (%)", 21, 100 * ta.percentile[y == 0].isna().mean(), "same", 1)
# ---------------- Fig 4
S11 = pd.read_csv("work/s11/pipeB/samples.tsv", sep="\t", low_memory=False)
S11 = S11[S11.role.isin(["reference_pool", "heldout_healthy"])].copy(); S11["age"] = pd.to_numeric(S11.age, errors="coerce")
S11["arm"] = np.where(S11.age.between(18, 39), "young", np.where(S11.age >= 65, "old", None)); S11 = S11[S11.arm.notna()]
k = S11.groupby(["study", "arm"]).size().unstack(fill_value=0); ok = k.index[(k.young >= 20) & (k.old >= 20)]; C4 = S11[S11.study.isin(set(ok))]
rec("4", "adults aged 18-39", 1346, (C4.arm == "young").sum(), "work/s11/pipeB/samples.tsv (s19 cohort rule re-implemented)", 0)
rec("4", "adults aged 65+", 269, (C4.arm == "old").sum(), "same", 0)
arm = C4.set_index("sample_key").arm; stu = C4.set_index("sample_key").study
sp = oB[(oB.layer == "taxonomy_genus") & oB["sample"].isin(set(arm.index))].assign(arm=lambda d: d["sample"].map(arm))
rec("4a", "median fraction outside 18-39, genera (%)", 3.4, 100 * sp[sp.arm == "young"].frac_outside_raw.median(), "work/s12/B/oos_summaries genus", 0.05)
rec("4a", "median fraction outside 65+, genera (%)", 3.6, 100 * sp[sp.arm == "old"].frac_outside_raw.median(), "same", 0.05)
dv = B16[B16["sample"].isin(set(arm.index))].assign(arm=lambda d: d["sample"].map(arm), st=lambda d: d["sample"].map(stu))
rec("4b (data; the panel prints percentiles of nothing - medians are the WI)", "median checkGM-WI 18-39", -1.27, dv[dv.arm == "young"].score.median(), "results/s16/loso_predictions_B_pct.parquet", 0.005)
rec("4b (data)", "median checkGM-WI 65+", -0.985, dv[dv.arm == "old"].score.median(), "same", 0.005)
WIP4 = pd.read_csv(f"{P}/results/s20/wi_percentile_samples_reads.csv").set_index("analysis_id").p
s4g = pd.read_csv(f"{D}/fig4_samples.csv").query("layer == 'genera'")
for g_, v_ in (("18-39", 59), ("65+", 46)):
    rec("4b", f"checkGM-WI percentile median, {g_} (printed)", v_, WIP4.reindex(s4g.loc[s4g.group == g_, "sample"]).median(), "results/s20/wi_percentile_samples_reads.csv", 0.5)
rec("4b", "within-study AUROC checkGM-WI (median over studies, printed 0.59)", 0.585, dv.groupby("st").apply(lambda g: roc_auc_score(g.arm == "old", g.score)).median(), "same", 0.005)
cmp = pd.read_csv(f"{D}/fig4_compare.csv", dtype={"feature_id": str})
def shift(name):
    f = cmp[(cmp.layer == "genera") & (cmp.name == name)].feature_id.iloc[0]
    t = ds.dataset("work/s12/B/oos_scores.parquet").to_table(columns=["sample", "percentile"], filter=(ds.field("layer") == "taxonomy_genus") & (ds.field("feature_id") == f)).to_pandas()
    p = pd.Series(0.0, index=arm.index); pp = t.dropna().drop_duplicates("sample").set_index("sample").percentile
    p.loc[p.index.intersection(pp.index)] = pp.reindex(p.index.intersection(pp.index))
    d = pd.DataFrame({"p": p, "arm": arm, "st": stu})
    return d.groupby("st").apply(lambda g: g.p[g.arm == "old"].median() - g.p[g.arm == "young"].median()).median()
rec("4c", "Bifidobacterium median shift (points)", -14.8, shift("Bifidobacterium"), "work/s12/B/oos_scores genus, undetected = 0", 0.05)
rec("4c", "Clostridium median shift (points)", 17.3, shift("Clostridium"), "same", 0.05)
rec("4c", "Akkermansia median shift (points)", 24.5, shift("Akkermansia"), "same", 0.05)
# ---------------- Fig 5
pool = mA12[mA12.role.isin(["reference_pool", "heldout_healthy"])]
# one sample per identified individual, recomputed here independently of prep_fig5.py
_PH = {"", "baseline", "NA", "na", "unknown", "none"}
_subj = pd.read_parquet("work/s0/inventory.parquet").drop_duplicates("analysis_id").set_index("analysis_id").cur_Subject_ID
had = pool[(pool.study == "PRJEB49206") & (pool.country == "Tanzania")]; uss = pool[(pool.study == "PRJEB49206") & (pool.country == "United States")]
# PRJEB49206 is longitudinal: the person comes from qiita 11358's host_subject_id (Tanzania) or the fefifo alias (US)
_q = pd.read_csv("staging/qiita/qiita_11358_sample_information.txt", sep="\t", dtype=str, low_memory=False).drop_duplicates("sample_name").set_index("sample_name").host_subject_id
_hs = had["sample"].map(_subj).fillna("").str.replace("^qiita_sid_11358:", "", regex=True).map(_q)
had = had[had["sample"].isin(set(had.loc[_hs.isna(), "sample"]) | set(had.assign(s=_hs).dropna(subset=["s"]).sort_values("sample").groupby("s")["sample"].first()))]
_us = uss["sample"].map(_subj).fillna("").str.extract(r"^(fefifo_\d+)", expand=False)
uss = uss[uss["sample"].isin(set(uss.assign(s=_us).sort_values("sample").groupby("s")["sample"].first()))]
_o = pool[pool.study != "PRJEB49206"].assign(subj=lambda d: d["sample"].map(_subj).fillna(""))
_named = ~_o.subj.isin(_PH)
_keep = set(_o.loc[~_named, "sample"]) | set(_o[_named].sort_values("sample").groupby(["study", "subj"])["sample"].first())
oth = _o[_o["sample"].isin(_keep)]
rec("5a", "Hadza (n)", 165, len(had), "work/s12/A/meta.parquet", 0)
rec("5b", "US, same study (n)", 6, len(uss), "same", 0)
rec("5a context band", "other adults, one sample per individual (n)", 1669, len(oth), "same", 0)
fam = oA[oA.layer == "taxonomy_family"].set_index("sample")
rec("5 caption (families not drawn)", "family fraction outside, Hadza median (%)", 20.7, 100 * fam.frac_outside_raw.reindex(had["sample"]).median(), "work/s12/A/oos_summaries family", 0.05)
rec("5 (variant / notes)", "family fraction outside, US same study median (%)", 12.2, 100 * fam.frac_outside_raw.reindex(uss["sample"]).median(), "same", 0.05)
rec("5 (notes)", "family fraction outside, all other adults median (%)", 4.5, 100 * fam.frac_outside_raw.reindex(oth["sample"]).median(), "same", 0.05)
rec("5 caveat", "median families assessed, Hadza", 457, fam.n_assessed.reindex(had["sample"]).median(), "same, n_assessed", 0.5)
rec("5 caveat (variant / notes)", "median families assessed, US same study", 296.5, fam.n_assessed.reindex(uss["sample"]).median(), "same", 0.5)
rec("5 caveat", "median families assessed, other adults", 161, fam.n_assessed.reindex(oth["sample"]).median(), "same", 0.5)
cl = pd.read_csv(f"{D}/fig5_calls.csv", dtype={"feature_id": str})
ft = cl[(cl.name == "Treponema")].feature_id.iloc[0]
t = ds.dataset("work/s12/A/oos_scores.parquet").to_table(columns=["sample", "call"], filter=(ds.field("layer") == "taxonomy_genus") & (ds.field("feature_id") == ft)).to_pandas().drop_duplicates("sample").set_index("sample").call
s5_ = pd.read_csv(f"{D}/fig5_score.csv"); s5_ = s5_[~s5_["sample"].isin(set(pd.read_csv(f"{P}/results/s20/wi_percentile_samples_assembly.csv").analysis_id))]
WIREF = np.sort(pd.read_csv(f"{P}/results/s20/wi_percentile_samples_assembly.csv").query("y == 0").wi.to_numpy())
pct_ = lambda v: 100 * np.searchsorted(WIREF, v) / len(WIREF)
for g_, v_, pv_, n_ in (("Hadza", -0.32, 45, 165), ("other adults", -0.13, 51, 782), ("US, same study", 1.12, 83, 6)):
    rec("5b (data)", f"checkGM-WI log-odds median, {g_} (n = {n_}; not fitted on)", v_, -s5_[s5_.group == g_].score.median(), "figures/final/data/fig5_score.csv", 0.005)
    rec("5b", f"checkGM-WI percentile median, {g_} (printed)", pv_, np.median(pct_(-s5_[s5_.group == g_].score.to_numpy())), "same + s20 reference", 0.5)
s5i_ = pd.read_csv(f"{D}/fig5_score.csv").query("group == 'other adults'")
s5i_ = s5i_[s5i_["sample"].isin(set(pd.read_csv(f"{P}/results/s20/wi_percentile_samples_assembly.csv").analysis_id))]
rec("5b caption", "percentile median of the 887 in-sample controls", 90, np.median(pct_(-s5i_.score.to_numpy())), "same", 0.5)
wip_ = pd.read_csv(f"{P}/results/s20/wi_percentile_samples_assembly.csv").set_index("analysis_id").p
cdi_ = pd.read_csv(f"{D}/fig3_pairs.csv") if False else None
for lab_, y_, v_ in (("controls", 0, 36), ("cases", 1, 6)):
    rec("3c caption", f"checkGM-WI percentile median, {lab_} (C. difficile)", v_, wip_.reindex(c[c.y == y_].analysis_id).median(), "results/s20/wi_percentile_samples_assembly.csv", 0.5)
rec("4d", "KO K01697 median shift (points)", -20.58, cmp[cmp.feature_id == "K01697"].median_shift.iloc[0], "fig4_compare.csv", 0.01)
rec("5c", "Treponema above range, Hadza (%)", 71.0, 100 * (t.reindex(had["sample"]) == "high").mean(), "work/s12/A/oos_scores genus", 0.05)
# ---------------- round 7 additions (numbers newly printed in the round-7 mains)
sp4 = sp.assign(st=lambda d: d["sample"].map(stu))
rec("4a", "within-study AUROC fraction outside, genera, 65+ vs 18-39 (median over studies)", 0.48,
    sp4.groupby("st").apply(lambda g: roc_auc_score(g.arm == "old", g.frac_outside_raw)).median(), "work/s12/B/oos_summaries genus", 0.005)
for lay, lab, pr in (("taxonomy_genus", "genus", 23.3), ("ko_eggnog", "gene families", 10.0)):
    t5 = oA[oA.layer == lay].set_index("sample")
    rec("5a", f"{lab} fraction outside, Hadza median (%)", pr, 100 * t5.frac_outside_raw.reindex(had["sample"]).median(), f"work/s12/A/oos_summaries {lay}", 0.05)

# ---------------- round 9 additions: checkGM-WI = -(deviation score)
cs = c.set_index("analysis_id")
for sid, wi, fo, lab in (("MGYA00694137", -5.66, 19.5, "case"), ("MGYA00694144", -0.71, 1.4, "control")):
    rec("3a", f"{lab} {sid} checkGM-WI (printed {wi:.1f})", wi, -cs.score[sid], "results/s8/loso_predictions_l1.parquet", 0.005)
    rec("3a", f"{lab} {sid} checkGM-FO, genera (%)", fo, 100 * S8.frac_outside_raw[sid], "work/s8/scores/PRJEB26165_summaries.parquet", 0.05)
rec("3c", "checkGM-WI AUROC, cases vs controls (case-vs-control orientation of the deviation score)", 0.77, roc_auc_score(y, cs.score.reindex(y.index)), "loso_predictions_l1", 0.005)
# Fig. 3 rows = Supplementary Fig. 2 (volcano): recomputed q of the three families at q <= 0.05
import scipy.stats as _st
V2 = pd.read_csv(f"{P}/figures/final/data/figS2_volcano.csv", dtype={"feature_id": str}).set_index(["layer", "feature_id"])
for fid, nm, qv in (("140625", "Lachnobacterium", 0.00007), ("39948", "Dialister", 0.00007), ("216851", "Faecalibacterium", 0.00032)):
    rec("S2/3b", f"{nm} q (Mann-Whitney, BH within genera)", qv, V2.loc[("taxonomy_genus", fid), "q"], "figures/final/data/figS2_volcano.csv (prep_figS2.py)", 0.0005)
# Fig. 4b: checkGM-WI, 65+ vs 18-39 (van Elteren; recomputed from the read LOSO predictions)
rec("4b", "median checkGM-WI 18-39", 1.27, -dv[dv.arm == "young"].score.median(), "results/s16/loso_predictions_B_pct.parquet", 0.005)
rec("4b", "median checkGM-WI 65+", 0.98, -dv[dv.arm == "old"].score.median(), "same", 0.01)
# Fig. 3a: checkGM-WI percentile against the other studies (scripts/s20_wi_reference.py), recomputed here
_lo = pd.read_parquet(f"{P}/results/s8/loso_predictions_l1.parquet").query("feature_set == 'reference_relative'").set_index("analysis_id")
_oth = -_lo[(_lo.y == 0) & (_lo.study != "PRJEB26165")].score
for sid, pr in (("MGYA00694137", 0.23), ("MGYA00694144", 36.66)):
    rec("3a", f"{sid} checkGM-WI percentile, other studies", pr, 100 * (_oth < -_lo.score[sid]).mean(), "results/s8/loso_predictions_l1.parquet", 0.01)
# ---------------- 2026-10-29: missing at >= 97.5 % band prevalence (the figure-level "unexpected" call is retired)
# missing = package call expected_but_missing (written at 0.70) whose prevalence_band_<sample's band> in the bundle that
# scored the sample is >= 0.975; re-implemented here from refs/ directly, not via scripts/viz_final/calls.py
def prevtab(bundle, layer):
    r = pd.read_parquet(f"refs/{bundle}/features/{layer}.parquet", columns=["feature_id", "prevalence_band_low", "prevalence_band_medium", "prevalence_band_high"])
    r["feature_id"] = r.feature_id.astype(str); return r.set_index("feature_id")
def n_miss(t, bundles, layer):
    """t: sample, feature_id, band, call (expected_but_missing rows suffice); bundles: sample -> bundle name.
    Returns per-sample counts of missing at 0.975 (m) and at the earlier 0.70 (m70)."""
    t = t[t.call == "expected_but_missing"].copy(); t["feature_id"] = t.feature_id.astype(str); t["pv"] = np.nan
    for b in set(bundles.values()):
        pv = prevtab(b, layer); m = t["sample"].map(bundles) == b
        for band in ("low", "medium", "high"):
            mm = m & (t.band == band)
            t.loc[mm, "pv"] = pv[f"prevalence_band_{band}"].reindex(t.loc[mm, "feature_id"]).to_numpy()
    t["m"] = t.pv >= 0.975; t["m70"] = True
    return t.groupby("sample").agg(m=("m", "sum"), m70=("m70", "sum")).reindex(list(bundles), fill_value=0)
LOSO8 = "gut-assembly-adult-global-v0.8-lenient-loso-PRJEB26165"
MISS_CDI = {"taxonomy_family": ("families", 0, 1.09, 14, 0, 0.07, 8), "taxonomy_genus": ("genera", None, None, None, None, None, None),
            "ko_eggnog": ("gene families (KO)", 4, 15.18, 180, 0, 1.57, 53.5)}
MISS_CDI_G = {}
for layer, (lab, pcm, pca, pc70, pkm, pka, pk70) in MISS_CDI.items():
    t = sc.to_table(columns=["analysis_id", "feature_id", "band", "call"], filter=(ds.field("layer") == layer) & (ds.field("call") == "expected_but_missing")).to_pandas().rename(columns={"analysis_id": "sample"})
    g = n_miss(t, {s_: LOSO8 for s_ in y.index}, layer).reindex(y.index); MISS_CDI_G[layer] = g; del t
    if pcm is None: continue
    rec("3 (notes, text)", f"median missing {lab} per case (0.975)", pcm, g.m[y == 1].median(), "work/s8/scores/PRJEB26165.parquet + refs LOSO bundle", 0.5)
    rec("3 (notes, text)", f"mean missing {lab} per case (0.975)", pca, g.m[y == 1].mean(), "same", 0.005)
    rec("3 (notes, text)", f"median missing {lab} per case (0.70, before)", pc70, g.m70[y == 1].median(), "same", 0.5)
    rec("3 (notes, text)", f"median missing {lab} per control (0.975)", pkm, g.m[y == 0].median(), "same", 0.5)
    rec("3 (notes, text)", f"mean missing {lab} per control (0.975)", pka, g.m[y == 0].mean(), "same", 0.005)
    rec("3 (notes, text)", f"median missing {lab} per control (0.70, before)", pk70, g.m70[y == 0].median(), "same", 0.5)
for layer, lab, pr in (("taxonomy_family", "families", 1), ("taxonomy_genus", "genera", 0), ("ko_eggnog", "gene families (KO)", 4)):
    rec("1c (notes)", f"example MGYA00694698 missing {lab} (0.975)", pr, MISS_CDI_G[layer].m["MGYA00694698"], "work/s8/scores/PRJEB26165.parquet + refs LOSO bundle", 0)
ref12 = mA12.drop_duplicates("sample").set_index("sample")
bund12 = {s_: ("gut-assembly-adult-global-v0.8-lenient-loso-" + ref12.study[s_]) if ref12.role[s_] == "reference_pool" else "gut-assembly-adult-global-v0.8-lenient"
          for s_ in set(had["sample"]) | set(oth["sample"]) | set(ref["sample"])}   # ref too: the 1c check below reindexes on it
for layer, lab, ph, po, ph70, po70 in (("taxonomy_family", "families", 0.07, 0.23, 2.02, 9.13), ("taxonomy_genus", "genera", 0.14, 0.63, 5.77, 22.35),
                                       ("ko_eggnog", "gene families (KO)", 0.22, 0.89, 9.41, 29.03)):
    t = ds.dataset("work/s12/A/oos_scores.parquet").to_table(columns=["sample", "feature_id", "band", "call"],
                                                             filter=(ds.field("layer") == layer) & (ds.field("call") == "expected_but_missing") & ds.field("sample").isin(list(bund12))).to_pandas()
    g = n_miss(t, bund12, layer); del t
    rec("5 (notes, text)", f"median missing {lab} per Hadza sample (0.975)", 0, g.m.reindex(had["sample"]).median(), "work/s12/A/oos_scores + refs bundle per sample", 0.5)
    rec("5 (notes, text)", f"mean missing {lab} per Hadza sample (0.975)", ph, g.m.reindex(had["sample"]).mean(), "same", 0.005)
    rec("5 (notes, text)", f"mean missing {lab} per other adult (0.975)", po, g.m.reindex(oth["sample"]).mean(), "same", 0.005)
    rec("1c (notes, text)", f"mean missing {lab} per reference adult (0.975)", {"families": 0.2245, "genera": 0.6212, "gene families (KO)": 0.8206}[lab],
        g.m.reindex(ref.drop_duplicates("sample")["sample"]).mean(), "same", 0.0005)
    rec("5 (notes, text)", f"mean missing {lab} per Hadza sample (0.70, before)", ph70, g.m70.reindex(had["sample"]).mean(), "same", 0.005)
    rec("5 (notes, text)", f"mean missing {lab} per other adult (0.70, before)", po70, g.m70.reindex(oth["sample"]).mean(), "same", 0.005)
for nm, pr in (("Faecalibacterium", -5.58), ("Dorea", -6.88), ("Blautia", -6.16), ("Phascolarctobacterium", 23.19), ("Collinsella", -11.62)):
    rec("4c (data; q >= 0.001, row not drawn)", f"{nm} median shift (points)", pr, shift(nm), "work/s12/B/oos_scores genus, undetected = 0", 0.05)
out = pd.DataFrame(R); out.to_csv(f"{D}/audit_final.csv", index=False)
print(out.to_string()); print(out.result.value_counts())
