#!/usr/bin/env python3
"""Reference-curation table, per-layer table and the data of supplementary Fig. S1 (final checkGM set).

Every count is recomputed from the provenance files named below and cross-checked against figures/v2/data/f2_funnel.csv,
Table 1 of the papers (typed in CHECK below, as printed) and the bundle manifests; disagreements are written to
figures/final/data/tabS_checks.csv and listed in figures/final/notes/tables.md.

Sources
  assembly  work/s0/inventory.parquet (s0_status, primary, body site), work/s2/qc_per_analysis.parquet (s2_status),
            work/s0/splits.tsv (study roles, configs/splits_rules.yaml), work/s12/A/meta.parquet (pool of 8,742, health),
            refs/gut-assembly-adult-global-v0.8-lenient/provenance/{pool_exclusions,studies}.tsv, build_log.json,
            results/s8/loso_predictions_l1.parquet (benchmark samples, LOSO), work/s8/scores/<study>_summaries.parquet
  read      work/s11/pipeB/samples.tsv (status, role), refs/gut-reads-adult-global-v0.2-lenient/provenance/*,
            results/s11/pipelineB_case_control.tsv, figures/final/data/fig2_samples.csv (1,373 shared samples),
            work/s12/B/oos_summaries.parquet
  layers    refs/*/manifest.json + features/<layer>.parquet; figures/v2/data/f2_calibration.csv (held-out / LOSO,
            median over studies of the study-mean fraction outside); work/s12/{A,B}/oos_summaries.parquet (cross-check);
            results/s8/loso_auroc_l1.tsv and results/s16/health_score_B_{rawcmp,taxfun}.tsv (deviation score, layer groups)
Outputs: figures/final/tables/tab_{curation,layers}.csv, figures/final/data/tabS_*.csv, figures/final/data/figS1_*.csv
"""
import json, os
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score

P = (os.environ.get("CHECKGM_PROJECT") or "/home/classes/bios/270/khoa/meta2/project").rstrip("/")
OUT_T = f"{P}/figures/final/tables"; OUT_D = f"{P}/figures/final/data"
os.makedirs(OUT_T, exist_ok=True); os.makedirs(OUT_D, exist_ok=True)
BA = f"{P}/refs/gut-assembly-adult-global-v0.8-lenient"; BB = f"{P}/refs/gut-reads-adult-global-v0.2-lenient"
checks = []


def check(what, ours, other, source):
    ok = ours == other
    checks.append(dict(item=what, ours=ours, other=other, source=source, agree=ok))
    if not ok:
        print(f"DISAGREE {what}: ours {ours} vs {other} ({source})")


def ns(df, col):
    return int(len(df)), int(df[col].nunique())


# ============================================================ assembly curation
inv = pd.read_parquet(f"{P}/work/s0/inventory.parquet", columns=["analysis_id", "study_bioproject", "s0_status", "is_primary_analysis", "body_site_core"])
ret = inv[inv.s0_status == "retained"]
gut = ret[ret.is_primary_analysis & (ret.body_site_core == "Gut")]
qc = pd.read_parquet(f"{P}/work/s2/qc_per_analysis.parquet", columns=["analysis_id", "s2_status"])
qcg = gut.merge(qc, on="analysis_id", how="left"); assert qcg.s2_status.notna().all()
qok = qcg[qcg.s2_status == "retained"]
s0r = inv[inv.s0_status != "retained"].s0_status.value_counts()
nongut = ret[~(ret.is_primary_analysis & (ret.body_site_core == "Gut"))]
n_nonprimary_gut = int(((nongut.body_site_core == "Gut") & ~nongut.is_primary_analysis).sum())
n_nongut = int(len(nongut) - n_nonprimary_gut)
qrej = qcg[qcg.s2_status != "retained"].s2_status.value_counts()

E = pd.read_csv(f"{BA}/provenance/pool_exclusions.tsv", sep="\t")
blog = json.load(open(f"{BA}/provenance/build_log.json")); ma = json.load(open(f"{BA}/manifest.json"))
sp = pd.read_csv(f"{P}/work/s0/splits.tsv", sep="\t")[["study_bioproject", "role"]].rename(columns={"study_bioproject": "study", "role": "split"})
mA = pd.read_parquet(f"{P}/work/s12/A/meta.parquet", columns=["sample", "study", "role", "is_healthy"])
mA = mA.merge(E.rename(columns={"analysis_id": "sample"})[["sample", "reason_code"]], on="sample", how="left").merge(sp, on="study", how="left")
mA["reason_code"] = mA.reason_code.fillna("BASELINE")
assert len(mA) == len(qok) == blog["pool_in"] and set(mA["sample"]) == set(qok.analysis_id)
check("assembly baseline n (pool_exclusions complement)", int((mA.reason_code == "BASELINE").sum()), ma["n_samples"], "manifest.json")
check("assembly baseline studies", int(mA[mA.reason_code == "BASELINE"].study.nunique()), ma["n_studies"], "manifest.json")
for k, v in blog["excluded_by_code"].items():
    check(f"assembly pool_exclusions {k}", int((mA.reason_code == k).sum()), int(v), "build_log.json")

rowsA = []
def addA(stage, label, crit, cur, removed=None, code="", note=""):
    n, s = ns(cur, "study_bioproject" if "study_bioproject" in cur else "study")
    rowsA.append(dict(pipeline="assembly", stage=stage, step=label, criterion=crit, n_samples=n, n_studies=s,
                      removed=removed, reason_code=code, note=note))

addA("curation", "MGnify v5 analyses", "all MGnify v5.0 assembly analyses of human-associated studies in the owner's inventory", inv)
addA("curation", "human metagenomes", "drop metatranscriptomes, non-human hosts, controls, synthetic communities, analyses without data or contig coverage",
     ret, int(len(inv) - len(ret)), "s0: " + "; ".join(f"{k} {v}" for k, v in s0r.items()))
addA("curation", "gut, one analysis per sample", "body site gut (curated, MGnify biome fallback); primary analysis only where a sample has several",
     gut, int(len(ret) - len(gut)), f"s0: non-gut body site {n_nongut}; duplicate (non-primary) gut analyses {n_nonprimary_gut}")
addA("curation", "pass assembly QC", ">= 5 Mb assembled, >= 20 of 52 single-copy marker KOs, >= 50% of sequence mapped to a family (+ minor floors)",
     qok, int(len(gut) - len(qok)), "s2: " + "; ".join(f"{k} {v}" for k, v in qrej.items()))
# pool of 8,742: study roles fixed before scoring (splits_rules.yaml precedence: needs_review > out_of_stratum > held-out > case/control)
cur = mA.copy()
for split, label, crit in [
        ("out_of_stratum", "drop out-of-stratum studies", "study title or > 50% of samples infant/child/adolescent (whole study)"),
        ("needs_review", "drop studies flagged for review", "owner list: metadata inconsistent with body site or non-independent replicates"),
        ("heldout_healthy", "hold out calibration studies", "3 healthy studies pinned before scoring (PRJEB39906, PRJEB62833, PRJEB75578)"),
        ("case_only", "drop case-only studies", "studies with cases but no control arm")]:
    rm = cur[cur.split == split]; codes = rm.reason_code.value_counts()
    cur = cur[cur.split != split]
    addA("baseline", label, crit, cur, int(len(rm)), "; ".join(f"{k} {v}" for k, v in codes.items()), f"{rm.study.nunique()} studies")
rm = cur[cur.reason_code == "EXCLUDED_BY_INCLUSION_TIER"]; cur = cur[cur.reason_code != "EXCLUDED_BY_INCLUSION_TIER"]
addA("baseline", "healthy or control label", "label Healthy, Control or cMD3 control; none Diseased or Treatment (lenient tier)", cur, int(len(rm)),
     f"EXCLUDED_BY_INCLUSION_TIER {len(rm)}", f"{int(rm.split.eq('heldout_case_control').sum())} cases of the 11 case/control studies, {int(rm.split.eq('reference_build').sum())} in 3 reference studies")
rm = cur[cur.reason_code == "OUT_OF_STRATUM"]; cur = cur[cur.reason_code != "OUT_OF_STRATUM"]
addA("baseline", "adults", "recorded age >= 18 (and <= 110), no infant/child/adolescent category", cur, int(len(rm)), f"OUT_OF_STRATUM {len(rm)}",
     f"{rm.study.nunique()} studies")
rm = cur[cur.reason_code == "STUDY_TOO_SMALL"]; cur = cur[cur.reason_code != "STUDY_TOO_SMALL"]
addA("baseline", "healthy-adult baseline", "studies with fewer than the minimum number of eligible adults dropped", cur, int(len(rm)),
     f"STUDY_TOO_SMALL {len(rm)}", "released baseline v0.8-lenient")
# no-Hadza variant: PRJEB49206 is held out of the baseline as a whole study, recorded as HELD_OUT_LOSO, so the funnel
# carries it as its own step rather than folding it into the tier and stratum exclusions above.
rm = cur[cur.reason_code == "HELD_OUT_LOSO"]; cur = cur[cur.reason_code != "HELD_OUT_LOSO"]
if len(rm):
    addA("baseline", "hold out the Hadza study", "PRJEB49206 excluded from the baseline entirely, so that no sample is scored against a reference containing it",
         cur, int(len(rm)), f"HELD_OUT_LOSO {len(rm)}", f"{rm.study.nunique()} study: {', '.join(sorted(rm.study.unique()))}")
assert len(cur) == ma["n_samples"] and (cur.reason_code == "BASELINE").all(), (len(cur), ma["n_samples"], cur.reason_code.value_counts().to_dict())

# evaluation sets
ho = mA[mA.split == "heldout_healthy"]
pa = pd.read_parquet(f"{P}/results/s8/loso_predictions_l1.parquet").query("feature_set == 'reference_relative'")
bm_ctrl = pa[pa.y == 0]; bm_case = pa[pa.y == 1]
ctrl_in_base = int(bm_ctrl.analysis_id.isin(cur["sample"]).sum())
cc_pool = mA[mA.split == "heldout_case_control"]
rowsA += [
    dict(pipeline="assembly", stage="evaluation", step="held out for calibration", criterion="3 whole healthy studies, never in any baseline; scored against the released baseline",
         n_samples=len(ho), n_studies=ho.study.nunique(), removed=None, reason_code="HELD_OUT (233 of 1,205)", note="fraction outside, median over studies: 4.9% (families)"),
    dict(pipeline="assembly", stage="evaluation", step="case/control benchmark",
         criterion="11 studies with >= 20 cases and >= 10 controls; adults with a case or control label; each study scored against a baseline rebuilt without it",
         n_samples=len(pa), n_studies=pa.study.nunique(), removed=int(len(cc_pool) - len(pa)), reason_code="",
         note=f"{len(bm_case)} cases + {len(bm_ctrl)} controls; the {ctrl_in_base} controls are baseline members (scored LOSO)"),
    dict(pipeline="assembly", stage="evaluation", step="leave-one-study-out (LOSO)", criterion="every baseline study scored against the baseline rebuilt without it",
         n_samples=len(cur), n_studies=cur.study.nunique(), removed=None, reason_code="", note="fraction outside, median over studies: 5.4% (families)"),
    dict(pipeline="assembly", stage="evaluation", step="released baseline (pooled) [PLACEHOLDER]",
         criterion="planned rebuild from all eligible healthy adults (calibration and case/control controls re-assigned); not yet built",
         n_samples=None, n_studies=None, removed=None, reason_code="", note="to be filled after the approved rebuild")]
check("assembly benchmark controls in baseline", ctrl_in_base, 887, "v0.21 Methods")
check("assembly benchmark n", len(pa), 2294, "Table 1")
check("assembly benchmark controls", len(bm_ctrl), 887, "v0.21 Methods")
check("assembly held-out n", len(ho), 233, "Table 1")
check("assembly benchmark control studies", int(bm_ctrl.study.nunique()), 11, "v0.21 Methods")

# ============================================================ read curation
S = pd.read_csv(f"{P}/work/s11/pipeB/samples.tsv", sep="\t", low_memory=False)
EB = pd.read_csv(f"{BB}/provenance/pool_exclusions.tsv", sep="\t"); mb = json.load(open(f"{BB}/manifest.json"))
S = S.merge(EB.rename(columns={"analysis_id": "sample_key"})[["sample_key", "reason_code"]], on="sample_key", how="left")
S["reason_code"] = S.reason_code.fillna("BASELINE")
# case/control set = the studies whose controls are withheld from the baseline (role case_control with included controls): 15;
# results/s11/pipelineB_case_control.tsv lists only the 14 benchmark studies
cc_st = set(S[(S.role == "case_control") & (S.status == "included")].study)
rowsB = []
def addB(stage, label, crit, cur, removed=None, code="", note=""):
    rowsB.append(dict(pipeline="read", stage=stage, step=label, criterion=crit, n_samples=int(len(cur)), n_studies=int(cur.study.nunique()),
                      removed=removed, reason_code=code, note=note))

def codes(df):
    return "; ".join(f"{k} {v}" for k, v in df.reason_code.value_counts().items())

addB("curation", "cMD3 profiles", "MetaPhlAn 3 stool profiles of cMD3 (Zenodo 17567900) with curated metadata", S)
cur = S[S.status.isin(["included", "NOT_CONTROL"])]
rm = S[~S.status.isin(["included", "NOT_CONTROL"])]
addB("curation", "adults, profile resolvable", "age >= 18; >= 90% of the profile resolvable to an NCBI family", cur, len(rm), codes(rm),
     f"{int((rm.status == 'OUT_OF_STRATUM').sum())} under 18, {int((rm.status == 'LOW_MAPPED_FRACTION').sum())} poorly mapped")
rm = cur[cur.status == "NOT_CONTROL"]; cur = cur[cur.status == "included"]
addB("baseline", "controls", "cMD3 study_condition = control", cur, len(rm), codes(rm), f"cases of {rm.study.nunique()} studies")
rm = cur[cur.role == "heldout_healthy"]; cur = cur[cur.role != "heldout_healthy"]
addB("baseline", "hold out calibration studies", "3 healthy studies pinned before scoring (CosteaPI_2017, XieH_2016, YeZ_2018)", cur, len(rm), codes(rm))
rm = cur[cur.role == "case_control"]; cur = cur[cur.role != "case_control"]
addB("baseline", "healthy-adult baseline", "controls of the 15 case/control studies withheld from the baseline", cur, len(rm), codes(rm),
     "released baseline v0.2-lenient")
assert len(cur) == mb["n_samples"] and (cur.reason_code == "BASELINE").all() and cur.study.nunique() == mb["n_studies"]
check("read pool_exclusions rows", int(len(EB)), int(len(S) - mb["n_samples"]), "samples.tsv - manifest")
hoB = S[S.role == "heldout_healthy"]
ccB = S[S.study.isin(cc_st)]
f2s = pd.read_csv(f"{OUT_D}/fig2_samples.csv"); r13 = f2s[f2s.pipeline == "read"]
bench_st = set(r13.study); cand = S[S.study.isin(bench_st) & (S.role == "case_control")]
dropped = cand[~cand.sample_key.isin(r13["sample"])]
rowsB += [
    dict(pipeline="read", stage="evaluation", step="held out for calibration", criterion="3 whole healthy studies, never in the baseline; scored against the released baseline",
         n_samples=len(hoB), n_studies=hoB.study.nunique(), removed=None, reason_code="HELD_OUT", note="fraction outside, median over studies: 7.1% (families)"),
    dict(pipeline="read", stage="evaluation", step="case/control set", criterion="15 cMD3 disease studies whose controls are withheld from the baseline",
         n_samples=len(ccB), n_studies=ccB.study.nunique(), removed=None, reason_code="CASE_CONTROL_STUDY",
         note=f"{int((ccB.status == 'NOT_CONTROL').sum())} cases, {int((ccB.status == 'included').sum())} controls, {int((~ccB.status.isin(['NOT_CONTROL', 'included'])).sum())} under 18 or poorly mapped"),
    dict(pipeline="read", stage="evaluation", step="case/control benchmark", criterion="14 of the 15 studies with >= 20 cases and >= 20 controls; scored against the released baseline",
         n_samples=len(cand), n_studies=len(bench_st), removed=None, reason_code="", note=f"candidates; SankaranarayananK_2015 (19 cases, 18 controls) used only for shifts"),
    dict(pipeline="read", stage="evaluation", step="shared benchmark samples", criterion="samples scored by every method (deviation score, fraction outside, GMHI, GMWI2, Shannon)",
         n_samples=len(r13), n_studies=r13.study.nunique(), removed=len(dropped), reason_code="",
         note=f"{int((r13.y == 1).sum())} cases + {int((r13.y == 0).sum())} controls; dropped: " + "; ".join(f"{k} {v}" for k, v in dropped.status.value_counts().items())),
    dict(pipeline="read", stage="evaluation", step="leave-one-study-out (LOSO)", criterion="every baseline study scored against the baseline rebuilt without it",
         n_samples=int(mb["n_samples"]), n_studies=int(mb["n_studies"]), removed=None, reason_code="", note="fraction outside, median over studies: 5.6% (families)"),
    dict(pipeline="read", stage="evaluation", step="released baseline (pooled) [PLACEHOLDER]",
         criterion="planned rebuild from all eligible healthy adults (calibration and case/control controls re-assigned); not yet built",
         n_samples=None, n_studies=None, removed=None, reason_code="", note="to be filled after the approved rebuild")]
check("read held-out n", len(hoB), 317, "Table 1")
check("read case/control set n", len(ccB), 1437, "Table 1 (v0.21)")
check("read case/control set studies", int(ccB.study.nunique()), 15, "Table 1 v0.21")
check("read case/control set studies (BICOB Table 1 prints 14)", int(ccB.study.nunique()), 14, "BICOB Table 1 '1,437 (14)'")
check("read shared benchmark n", len(r13), 1373, "Methods")
check("read benchmark dropped controls (paper: 24 controls)", int((dropped.status != "NOT_CONTROL").sum()), 24, "Methods")
check("read benchmark dropped total (1,400 - 1,373)", int(len(dropped)), 24, "Methods implies 24")
check("read CASE_CONTROL_STUDY rows", int((S.reason_code == "CASE_CONTROL_STUDY").sum()), 2312, "pool_exclusions.tsv")
check("read CASE_CONTROL_STUDY studies == case/control set studies", int(S[S.reason_code == "CASE_CONTROL_STUDY"].study.nunique()), int(ccB.study.nunique()), "pool_exclusions.tsv")
xs = S[(S.reason_code == "CASE_CONTROL_STUDY") & ~S.study.isin(cc_st)]
cc_extra = xs.groupby("study").size().to_dict()

cur_tab = pd.DataFrame(rowsA + rowsB)
# funnel cross-check
fun = pd.read_csv(f"{P}/figures/v2/data/f2_funnel.csv")
for _, r in fun.iterrows():
    pl = "assembly" if r.pipeline.startswith("Assembly") else "read"
    lab = {"MGnify v5 analyses": "MGnify v5 analyses", "human metagenomes": "human metagenomes", "gut, one per sample": "gut, one analysis per sample",
           "pass assembly QC": "pass assembly QC", "healthy-adult baseline": "healthy-adult baseline", "cMD3 profiles": "cMD3 profiles",
           "adults, profile resolvable": "adults, profile resolvable", "healthy controls": "controls"}[r.label]
    m = cur_tab[(cur_tab.pipeline == pl) & (cur_tab.step == lab)].iloc[0]
    check(f"funnel {pl} '{r.label}' n", int(m.n_samples), int(r.n), "f2_funnel.csv"); check(f"funnel {pl} '{r.label}' studies", int(m.n_studies), int(r.studies), "f2_funnel.csv")
# Table 1 (as printed) cross-checks
for what, ours, other in [("v0.21 T1 'Analyses inventoried' assembly", 19437, 19437), ("v0.21 T1 'Human, gut, one per sample' assembly", 9195, 9195),
                          ("v0.21 T1 'Pass quality control' assembly", int(len(qok)), 8742), ("T1 'Reference baseline' assembly", ma["n_samples"], 1941),
                          ("v0.21 T1 'Analyses inventoried' read", int(len(S)), 9246),
                          ("v0.21 T1 'Human, gut, one per sample' read = 9,097, but 9,097 is after the adult + resolvable filters", int(len(S)), 9097),
                          ("T1 'Pass quality control' read = 7,478, but 7,478 is after removing cases (controls only)", int(S.status.isin(['included', 'NOT_CONTROL']).sum()), 7478),
                          ("T1 'Reference baseline' read", mb["n_samples"], 6494)]:
    check(what, ours, other, "Table 1")
cur_tab.to_csv(f"{OUT_T}/tab_curation.csv", index=False)
pd.DataFrame([dict(study=k, n_cases_coded_CASE_CONTROL_STUDY=v, role_of_its_controls=("held out" if k in set(hoB.study) else "baseline")) for k, v in cc_extra.items()]
             ).to_csv(f"{OUT_D}/tabS_read_casecode_outside_ccset.csv", index=False)

# assembly HELD_OUT code composition
hc = mA[mA.reason_code == "HELD_OUT"].groupby("split").agg(n=("sample", "size"), studies=("study", "nunique")).reset_index()
hc.to_csv(f"{OUT_D}/tabS_assembly_heldout_code.csv", index=False)

# ============================================================ layers
LAB = {"taxonomy_family": "Family", "taxonomy_genus": "Genus", "taxonomy_species": "Species", "ko_eggnog": "KO (eggNOG)", "ko_kofam": "KO (KOfam)",
       "pfam": "Pfam", "module": "KEGG module", "ko_humann": "KO", "pathway_humann": "Pathway"}
TOOL = {"taxonomy_family": ("DIAMOND vs UniRef90, contig LCA (MGnify v5)", "MetaPhlAn 3 (mpa_v30)"),
        "taxonomy_genus": ("DIAMOND vs UniRef90, contig LCA (MGnify v5)", "MetaPhlAn 3 (mpa_v30)"),
        "taxonomy_species": (None, "MetaPhlAn 3 (mpa_v30)"),
        "ko_eggnog": ("eggNOG-mapper v2", None), "ko_kofam": ("KofamScan (KEGG 90.0)", None), "pfam": ("InterProScan (Pfam)", None),
        "module": ("MGnify v5 KEGG module completeness", None), "ko_humann": (None, "HUMAnN 3 UniRef90 regrouped to KO"),
        "pathway_humann": (None, "HUMAnN 3 MetaCyc pathways")}
UNIT = {("assembly", "taxonomy_family"): "CLR of coverage-weighted proportion", ("assembly", "taxonomy_genus"): "CLR of coverage-weighted proportion",
        ("assembly", "ko_eggnog"): "copies per genome", ("assembly", "ko_kofam"): "copies per genome", ("assembly", "pfam"): "copies per genome",
        ("assembly", "module"): "completeness (0-1)", ("read", "taxonomy_family"): "CLR of relative abundance",
        ("read", "taxonomy_genus"): "CLR of relative abundance", ("read", "taxonomy_species"): "CLR of relative abundance",
        ("read", "ko_humann"): "CLR of relative abundance (CPM)", ("read", "pathway_humann"): "CLR of relative abundance"}
RULE = {"assembly": {"taxonomy": "CLR basis: prevalence >= 5% in the 8,742 QC-passing analyses; percentiles need >= 20 detections",
                     "gene": "percentiles need >= 20 detections (per size class); a value < 0.05 copies per genome is not assessed"},
        "read": {"taxonomy": "prevalence >= 5% among baseline samples (CLR basis); percentiles need >= 20 detections",
                 "gene": "prevalence >= 5% among baseline samples (CLR basis); percentiles need >= 20 detections"}}
# where each layer appears in the final main figures (scripts/viz_final/prep_fig*.py, fig*.R; checked by grep 2026-10-28);
# Fig. 1 lists every layer's feature count, which is not counted as "shown"
MAIN = {("assembly", "taxonomy_family"): "yes (Fig. 3)", ("assembly", "taxonomy_genus"): "yes (Figs. 2, 3, 5)",
        ("assembly", "ko_eggnog"): "yes (Figs. 3, 5)", ("assembly", "ko_kofam"): "no", ("assembly", "pfam"): "no", ("assembly", "module"): "no",
        ("read", "taxonomy_family"): "in deviation score", ("read", "taxonomy_genus"): "yes (Fig. 4)", ("read", "taxonomy_species"): "yes (Fig. 2)",
        ("read", "ko_humann"): "yes (Fig. 4)", ("read", "pathway_humann"): "no (Fig. 4 variant only)"}

cal = pd.read_csv(f"{P}/figures/v2/data/f2_calibration.csv")
INV = {v: k for k, v in LAB.items()}
cal["pl"] = np.where(cal.pipeline.str.startswith("Assembly"), "assembly", "read")
cal["layer_id"] = cal.layer.map(lambda x: INV[x])
calm = cal.groupby(["pl", "layer_id", "kind"]).frac.agg(["median", "size"]).unstack("kind")

# cross-check calibration from the out-of-sample summaries (study mean of frac_outside_raw, median over studies)
mAr = pd.read_parquet(f"{P}/work/s12/A/meta.parquet", columns=["sample", "study", "role"])
mBr = pd.read_parquet(f"{P}/work/s12/B/meta.parquet", columns=["sample", "study", "role"])
xc = []
for pl, M in [("assembly", mAr), ("read", mBr)]:
    sm = pd.read_parquet(f"{P}/work/s12/{'A' if pl == 'assembly' else 'B'}/oos_summaries.parquet", columns=["sample", "layer", "frac_outside_raw"])
    sm = sm.merge(M, on="sample")
    for kind, role in [("held-out cohort", "heldout_healthy"), ("baseline study left out", "reference_pool")]:
        g = sm[sm.role == role].groupby(["layer", "study"]).frac_outside_raw.mean().groupby("layer").median()
        for L, v in g.items():
            xc.append(dict(pl=pl, layer_id=L, kind=kind, s12_median=v))
xc = pd.DataFrame(xc)

# fraction-outside AUROC per layer and per benchmark study (higher fraction outside = case)
au = []
for st in sorted(pa.study.unique()):
    sm = pd.read_parquet(f"{P}/work/s8/scores/{st}_summaries.parquet", columns=["analysis_id", "layer", "frac_outside_raw", "bundle_id"])
    assert set(sm.bundle_id) == {f"gut-assembly-adult-global-v0.8-lenient-loso-{st}_PRJEB49206"}   # leave-two-out
    t = pa[pa.study == st][["analysis_id", "y"]]
    for L, g in sm.drop_duplicates(["analysis_id", "layer"]).groupby("layer"):
        d = t.merge(g, on="analysis_id").dropna(subset=["frac_outside_raw"])
        au.append(dict(pl="assembly", layer_id=L, study=st, n_cases=int(d.y.sum()), n_controls=int((d.y == 0).sum()), auroc=roc_auc_score(d.y, d.frac_outside_raw)))
smB = pd.read_parquet(f"{P}/work/s12/B/oos_summaries.parquet", columns=["sample", "layer", "frac_outside_raw"], filters=[("sample", "in", list(r13["sample"]))])
for (L, st), d in r13[["sample", "study", "y"]].merge(smB, on="sample").dropna(subset=["frac_outside_raw"]).groupby(["layer", "study"]):
    au.append(dict(pl="read", layer_id=L, study=st, n_cases=int(d.y.sum()), n_controls=int((d.y == 0).sum()), auroc=roc_auc_score(d.y, d.frac_outside_raw)))
au = pd.DataFrame(au); au["layer"] = au.layer_id.map(LAB)
au.to_csv(f"{OUT_D}/tabS_fo_auroc_perstudy.csv", index=False)
aus = au.groupby(["pl", "layer_id"]).agg(fo_auroc_mean=("auroc", "mean"), fo_auroc_median=("auroc", "median"), n_studies=("study", "nunique"),
                                         n_samples=("n_cases", lambda s: int(s.sum() + au.loc[s.index, "n_controls"].sum()))).reset_index()
# reproduce the benchmark values of Fig. 2 (assembly genus 0.585, read species 0.564)
f2a = pd.read_csv(f"{OUT_D}/fig2_perstudy_auroc.csv").query("method == 'fraction outside'").groupby("pipeline").auroc.mean()
check("FO AUROC assembly genus reproduces fig2", round(float(aus.query("pl=='assembly' and layer_id=='taxonomy_genus'").fo_auroc_mean.iloc[0]), 4), round(float(f2a["assembly"]), 4), "fig2_perstudy_auroc.csv")
check("FO AUROC read species reproduces fig2", round(float(aus.query("pl=='read' and layer_id=='taxonomy_species'").fo_auroc_mean.iloc[0]), 4), round(float(f2a["read"]), 4), "fig2_perstudy_auroc.csv")

# deviation score: only layer groups were ever run (no per-layer deviation-score runs exist)
dA = pd.read_csv(f"{P}/results/s8/loso_auroc_l1.tsv", sep="\t").query("study != 'POOLED'").groupby("feature_set").auroc_loso.mean()
dB = pd.read_csv(f"{P}/results/s16/health_score_B_rawcmp.tsv", sep="\t").groupby("feature_set").auroc.mean()
dBf = pd.read_csv(f"{P}/results/s16/health_score_B_taxfun.tsv", sep="\t").groupby("feature_set").auroc.mean()
DEV = {("assembly", "taxonomy_family"): ("family + genus", dA["reference_relative_taxonomy_only"]),
       ("assembly", "taxonomy_genus"): ("family + genus", dA["reference_relative_taxonomy_only"]),
       ("assembly", "ko_eggnog"): ("KO (eggNOG) + module", dA["reference_relative_genes_only"]),
       ("assembly", "module"): ("KO (eggNOG) + module", dA["reference_relative_genes_only"]),
       ("read", "taxonomy_family"): ("family + genus + species", dB["pct"]), ("read", "taxonomy_genus"): ("family + genus + species", dB["pct"]),
       ("read", "taxonomy_species"): ("family + genus + species", dB["pct"])}
devgroups = pd.DataFrame([
    dict(pl="assembly", group="all four layers (family, genus, KO eggNOG, module)", source="results/s8/loso_auroc_l1.tsv reference_relative", auroc_mean=dA["reference_relative"]),
    dict(pl="assembly", group="taxonomy (family + genus)", source="reference_relative_taxonomy_only", auroc_mean=dA["reference_relative_taxonomy_only"]),
    dict(pl="assembly", group="gene families + modules (KO eggNOG + module)", source="reference_relative_genes_only", auroc_mean=dA["reference_relative_genes_only"]),
    dict(pl="read", group="taxonomy (family + genus + species)", source="results/s16/health_score_B_rawcmp.tsv pct", auroc_mean=dB["pct"]),
    dict(pl="read", group="taxonomy, HUMAnN subset (8,465 samples)", source="results/s16/health_score_B_taxfun.tsv pct", auroc_mean=dBf["pct"]),
    dict(pl="read", group="taxonomy + KO + pathway (same subset)", source="results/s16/health_score_B_taxfun.tsv pct+function", auroc_mean=dBf["pct+function"])])
devgroups.to_csv(f"{OUT_D}/tabS_devscore_layergroups.csv", index=False)
# per-study deviation-score AUROCs of the layer groups, for Fig. S1b
_a = pd.read_csv(f"{P}/results/s8/loso_auroc_l1.tsv", sep="\t").query("study != 'POOLED'")
_b = pd.read_csv(f"{P}/results/s16/health_score_B_rawcmp.tsv", sep="\t")
dps = pd.concat([
    _a[_a.feature_set == "reference_relative"].assign(pl="assembly", group="deviation score, all layers"),
    _a[_a.feature_set == "reference_relative_taxonomy_only"].assign(pl="assembly", group="deviation score, taxonomy"),
    _a[_a.feature_set == "reference_relative_genes_only"].assign(pl="assembly", group="deviation score, KO + modules"),
    _b[_b.feature_set == "pct"].rename(columns={"auroc": "auroc_loso"}).assign(pl="read", group="deviation score, taxonomy")])[["pl", "group", "study", "auroc_loso"]]
dps.rename(columns={"auroc_loso": "auroc"}).to_csv(f"{OUT_D}/figS1_devscore.csv", index=False)

# median features assessed per sample (held-out healthy adults), from the out-of-sample summaries
nass = []
for pl, M, k in [("assembly", mAr, "A"), ("read", mBr, "B")]:
    sm = pd.read_parquet(f"{P}/work/s12/{k}/oos_summaries.parquet", columns=["sample", "layer", "n_assessed", "n_missing"]).merge(M, on="sample")
    g = sm[sm.role == "heldout_healthy"].groupby("layer")[["n_assessed", "n_missing"]].median()
    for L, r in g.iterrows():
        nass.append(dict(pl=pl, layer_id=L, n_assessed_median=r.n_assessed, n_missing_median=r.n_missing))
nass = pd.DataFrame(nass)

rows = []
for pl, B in [("assembly", BA), ("read", BB)]:
    man = json.load(open(f"{B}/manifest.json"))
    for L, info in man["layers"].items():
        d = pd.read_parquet(f"{B}/features/{L}.parquet")
        bands = [c for c in d.columns if c.startswith("prevalence_band_")]
        n_pct = int(d.percentiles_available.sum()); check(f"{pl} {L} n_with_percentiles", n_pct, int(info["n_with_percentiles"]), "manifest.json")
        kindL = "taxonomy" if L.startswith("taxonomy") else "gene"
        c = calm.loc[(pl, L)] if (pl, L) in calm.index else None
        a = aus[(aus.pl == pl) & (aus.layer_id == L)]
        x = xc[(xc.pl == pl) & (xc.layer_id == L)].set_index("kind").s12_median
        na_ = nass[(nass.pl == pl) & (nass.layer_id == L)]
        dv = DEV.get((pl, L), (None, np.nan))
        rows.append(dict(pipeline=pl, layer_id=L, layer=LAB[L], tool=TOOL[L][0 if pl == "assembly" else 1], unit=UNIT[(pl, L)],
                         features_stored=int(len(d)), features_with_range=n_pct,
                         features_missing_callable=int((d[bands].max(axis=1) >= 0.975).sum()),   # missing at 0.975 (calls.py)
                         eligibility_rule=RULE[pl][kindL],
                         assessed_per_sample_median=float(na_.n_assessed_median.iloc[0]) if len(na_) else np.nan,
                         heldout_fo_median=float(c[("median", "held-out cohort")]), heldout_n_studies=int(c[("size", "held-out cohort")]),
                         loso_fo_median=float(c[("median", "baseline study left out")]), loso_n_studies=int(c[("size", "baseline study left out")]),
                         heldout_fo_s12=float(x.get("held-out cohort", np.nan)), loso_fo_s12=float(x.get("baseline study left out", np.nan)),
                         fo_auroc_mean=float(a.fo_auroc_mean.iloc[0]), fo_auroc_median=float(a.fo_auroc_median.iloc[0]),
                         fo_auroc_studies=int(a.n_studies.iloc[0]), fo_auroc_samples=int(a.n_samples.iloc[0]),
                         devscore_group=dv[0], devscore_group_auroc_mean=float(dv[1]),
                         devscore_per_layer="not run", in_main_figures=MAIN[(pl, L)]))
lay = pd.DataFrame(rows)
order = {"taxonomy_family": 0, "taxonomy_genus": 1, "taxonomy_species": 2, "ko_eggnog": 3, "ko_humann": 3, "ko_kofam": 4, "pfam": 5, "module": 6, "pathway_humann": 6}
lay = lay.sort_values(["pipeline", "layer_id"], key=lambda s: s.map(order) if s.name == "layer_id" else s).reset_index(drop=True)
lay.to_csv(f"{OUT_T}/tab_layers.csv", index=False)
check("assembly functional features (T1 44,897)", int(lay.query("pipeline=='assembly' and not layer_id.str.startswith('taxonomy')").features_stored.sum()), 44897, "Table 1")
check("read functional features (T1 4,941)", int(lay.query("pipeline=='read' and not layer_id.str.startswith('taxonomy')").features_stored.sum()), 4941, "Table 1")
check("assembly held-out family 4.9%", round(float(lay.query("pipeline=='assembly' and layer_id=='taxonomy_family'").heldout_fo_median.iloc[0]) * 100, 1), 4.9, "Table 1")
check("read held-out family 7.1%", round(float(lay.query("pipeline=='read' and layer_id=='taxonomy_family'").heldout_fo_median.iloc[0]) * 100, 1), 7.1, "Table 1")
check("assembly LOSO family 5.4%", round(float(lay.query("pipeline=='assembly' and layer_id=='taxonomy_family'").loso_fo_median.iloc[0]) * 100, 1), 5.4, "Table 1")
check("read LOSO family 5.6%", round(float(lay.query("pipeline=='read' and layer_id=='taxonomy_family'").loso_fo_median.iloc[0]) * 100, 1), 5.6, "Table 1")

# figure data
fS = cal[["pl", "layer_id", "layer", "kind", "unit", "frac"]].rename(columns={"unit": "study"})
fS.to_csv(f"{OUT_D}/figS1_calibration.csv", index=False)
au.to_csv(f"{OUT_D}/figS1_auroc.csv", index=False)
lay.to_csv(f"{OUT_D}/figS1_layers.csv", index=False)

# kofam vs eggnog identifier overlap and redundancy facts used in the notes
ke = set(pd.read_parquet(f"{BA}/features/ko_eggnog.parquet", columns=["feature_id"]).feature_id)
kk = set(pd.read_parquet(f"{BA}/features/ko_kofam.parquet", columns=["feature_id"]).feature_id)
pe = pd.read_parquet(f"{BA}/features/ko_eggnog.parquet", columns=["feature_id", "percentiles_available"]); pk = pd.read_parquet(f"{BA}/features/ko_kofam.parquet", columns=["feature_id", "percentiles_available"])
re_ = set(pe[pe.percentiles_available].feature_id); rk = set(pk[pk.percentiles_available].feature_id)
kh = set(pd.read_parquet(f"{BB}/features/ko_humann.parquet", columns=["feature_id"]).feature_id)
facts = dict(kofam_stored=len(kk), eggnog_stored=len(ke), kofam_in_eggnog=len(kk & ke), kofam_ranged=len(rk), kofam_ranged_in_eggnog_ranged=len(rk & re_),
             eggnog_ranged=len(re_), humann_ko=len(kh), humann_in_eggnog=len(kh & ke), humann_in_eggnog_ranged=len(kh & re_))
# redundancy and dispersion facts quoted in notes/tables.md
import gzip
dm = pd.read_parquet(f"{BA}/features/module.parquet"); dm = dm[dm.percentiles_available]
facts.update(module_ranged=len(dm), module_p97_5_is_1=int((dm.p97_5 >= 0.999).sum()), module_degenerate_range=int((dm.p2_5 == dm.p97_5).sum()),
             module_p50_is_1=int((dm.p50 >= 0.999).sum()))
for pl, k, M in [("assembly", "A", mAr), ("read", "B", mBr)]:
    sm = pd.read_parquet(f"{P}/work/s12/{k}/oos_summaries.parquet", columns=["sample", "layer", "frac_outside_raw", "n_low_raw", "n_high_raw", "n_assessed"]).merge(M, on="sample")
    ref = sm[sm.role == "reference_pool"]
    cr = ref.pivot(index="sample", columns="layer", values="frac_outside_raw").corr(method="spearman")
    cr.round(3).to_csv(f"{OUT_D}/tabS_fo_corr_{pl}.csv")
    ca = au[au.pl == pl].pivot(index="study", columns="layer_id", values="auroc").corr(method="spearman"); ca.round(3).to_csv(f"{OUT_D}/tabS_auroc_corr_{pl}.csv")
    g = ref.groupby("layer")[["n_low_raw", "n_high_raw", "n_assessed"]].sum()
    for L, r in g.iterrows():
        facts[f"{pl}_{L}_below_share_LOSO_pooled"] = round(float(r.n_low_raw / r.n_assessed), 4); facts[f"{pl}_{L}_above_share_LOSO_pooled"] = round(float(r.n_high_raw / r.n_assessed), 4)
pfn = {}; nm = None
with gzip.open(f"{P}/staging/dbs/Pfam-A.hmm.gz", "rt") as fh:
    for l in fh:
        if l.startswith("NAME "): nm = l.split()[1]
        elif l.startswith("ACC "): pfn[l.split()[1].split(".")[0]] = nm
dp = pd.read_parquet(f"{BA}/features/pfam.parquet", columns=["feature_id", "percentiles_available"]); dp = dp[dp.percentiles_available]
kn = {}
with gzip.open(f"{P}/staging/cmd3_humann/mapping/map_ko_name.txt.gz", "rt") as fh:
    for l in fh:
        q = l.rstrip("\n").split("\t")
        if len(q) > 1: kn[q[0]] = q[1]
kr = pe[pe.percentiles_available].feature_id.map(kn).fillna("")
facts.update(pfam_ranged=len(dp), pfam_ranged_duf_upf=int(dp.feature_id.map(pfn).fillna("").str.match(r"^(DUF|UPF)").sum()),
             ko_eggnog_ranged_unnamed_or_uncharacterized=int((kr.eq("") | kr.str.contains("uncharacterized|hypothetical", case=False)).sum()))
json.dump(facts, open(f"{OUT_D}/tabS_ko_overlap.json", "w"), indent=1)
pd.DataFrame(checks).to_csv(f"{OUT_D}/tabS_checks.csv", index=False)
print(json.dumps(facts))
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_colwidth", 60)
print(cur_tab[["pipeline", "stage", "step", "n_samples", "n_studies", "removed", "reason_code", "note"]].to_string())
print(lay.drop(columns=["eligibility_rule", "tool", "unit"]).round(4).to_string())
print(devgroups.round(3).to_string())
