#!/usr/bin/env python3
"""Data for final Figure 1 (overview schematic). Every number printed in the figure is computed here from the shipped
bundles (refs/), the score tables (work/s8, work/s12, results/s8) or the read-only v2 tidy data, and written to
figures/final/data/fig1_*.csv. Assertions cross-check the values against the paper's Table 1 and figures/v2/data.
Run: /home/classes/bios/270/khoa/envs/refmb/bin/python scripts/viz_final/prep_fig1.py"""
import json, os, sys, tarfile
import numpy as np, pandas as pd, pyarrow.dataset as pds
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import calls as CL   # presence/absence calls at 0.975 (calls.py)

P = (os.environ.get("CHECKGM_PROJECT") or "/home/classes/bios/270/khoa/meta2/project").rstrip("/")
FO_MISSING = os.environ.get("CHECKGM_FO_MISSING") == "1"   # variant: checkGM-FO counts missing: unexpected
OUT = f"{P}/figures/final/data"; os.makedirs(OUT, exist_ok=True)
V2 = f"{P}/figures/v2/data"
BA = f"{P}/refs/gut-assembly-adult-global-v0.8-lenient"; BB = f"{P}/refs/gut-reads-adult-global-v0.2-lenient"
STUDY, CASE, HADZA = "PRJEB26165", "MGYA00694698", "PRJEB49206"
MiB = 2 ** 20

# ---------------------------------------------------------------- panel B: the two reference cohorts
mA = json.load(open(f"{BA}/manifest.json")); mB = json.load(open(f"{BB}/manifest.json"))
assert (mA["n_samples"], mA["n_studies"], mB["n_samples"], mB["n_studies"]) == (1576, 25, 6494, 19)   # no-Hadza: 1941-365, 26-1
meta = {p: pd.read_parquet(f"{P}/work/s12/{p}/meta.parquet") for p in "AB"}
FIX = {"TZA": "Tanzania", "ITA": "Italy", "LUX": "Luxembourg", "IND": "India"}            # mixed ISO codes in the A metadata
ISO = {"NLD": "Netherlands", "GBR": "UK", "ISR": "Israel", "DNK": "Denmark", "CHN": "China", "USA": "USA", "DEU": "Germany",
       "JPN": "Japan", "FRA": "France", "FJI": "Fiji", "IRL": "Ireland", "MDG": "Madagascar", "MNG": "Mongolia", "SWE": "Sweden",
       "IND": "India", "ESP": "Spain", "United States": "USA"}


def stored_mib(bundle):
    """Uncompressed size of what a bundle stores about its cohort: everything but the NCBI taxonomy backbone and HUMAnN's
    KO-to-UniRef90 map (both generic resources the normalizer needs)."""
    tot = 0
    for r, _, fs in os.walk(bundle):
        for f in fs:
            if "backbone" in r or f.startswith("map_ko"):
                continue
            tot += os.path.getsize(os.path.join(r, f))
    return tot / MiB


def pool_of(bundle, mm):
    """Who is actually in the shipped baseline.  meta.parquet's role column records the cohort a sample belongs to by
    curation, and for the no-Hadza variant that still counts PRJEB49206 as reference adults, because figure 5 needs
    them as its focus group.  Membership of the baseline itself is therefore read from the bundle's own provenance."""
    st = set(pd.read_csv(f"{bundle}/provenance/studies.tsv", sep="\t").study_bioproject)
    ex = set(pd.read_csv(f"{bundle}/provenance/pool_exclusions.tsv", sep="\t").analysis_id)
    return mm[mm.study.isin(st) & ~mm["sample"].isin(ex) & mm.is_healthy]


rows = []
for p, b, m, edges, unit in [("A", BA, mA, mA["assembly_quality_bands"], 1e6), ("B", BB, mB, mB["depth_bands_reads"], 1e6)]:
    ref = pool_of(b, meta[p])
    assert len(ref) == m["n_samples"] and ref.study.nunique() == m["n_studies"], (p, len(ref), ref.study.nunique())
    c = ref.country.replace(FIX).replace("", np.nan).map(lambda x: ISO.get(x, x) if isinstance(x, str) else x)
    vc = c.value_counts()
    arch = f"{P}/release/{os.path.basename(b)}.tar.gz"
    lay = {k: v["n_features"] for k, v in m["layers"].items()}
    rows.append({"pipeline": p, "n_adults": m["n_samples"], "n_studies": m["n_studies"], "n_countries": int(vc.size),
                 "n_country_unrecorded": int(c.isna().sum()),
                 "top_countries": "; ".join(f"{k} {v}" for k, v in vc.head(3).items()),
                 "class_lo_hi": f"{edges['low'][1] / unit:.1f}|{edges['medium'][1] / unit:.1f}",
                 "class_n": "|".join(str(m["band_counts"][k]) for k in ["low", "medium", "high"]),
                 "age_median": float(ref.age.median()), "age_n": int(ref.age.notna().sum()),
                 "layers": json.dumps(lay), "stored_mib": round(stored_mib(b), 2),
                 "features_mib": round(sum(os.path.getsize(f"{b}/features/{f}") for f in os.listdir(f"{b}/features")) / MiB, 2),
                 "archive_mib": round(os.path.getsize(arch) / MiB, 1)})
coh = pd.DataFrame(rows)
# Table 1 cross-checks (results/paper/v0.21/main.tex)
LA, LB = json.loads(coh.layers[0]), json.loads(coh.layers[1])
print("layer feature counts A:", LA, "| was family 584, genus 1687")   # may shrink once 365 samples leave the pool
print("assembly functional features:", LA["ko_eggnog"] + LA["ko_kofam"] + LA["pfam"] + LA["module"], "| was 44897")
assert (LB["taxonomy_family"], LB["taxonomy_genus"], LB["taxonomy_species"]) == (49, 119, 254)
assert LB["ko_humann"] + LB["pathway_humann"] == 4941
print("archive MiB (A is the shipped v0.8 tarball; no archive is built for the no-Hadza variant):", list(coh.archive_mib))
coh.to_csv(f"{OUT}/fig1_cohorts.csv", index=False)
print(coh.drop(columns="layers").T)

# curation funnel (Table 1), from the v2 tidy table
fun = pd.read_csv(f"{V2}/f2_funnel.csv")
assert fun.query("step == 5").n.tolist() == [1576, 6494]   # no-Hadza assembly baseline
fun.to_csv(f"{OUT}/fig1_funnel.csv", index=False)

# ---------------------------------------------------------------- panel B sketch: one real reference range
dens = pd.read_csv(f"{V2}/f1_density.csv"); dm = json.load(open(f"{V2}/f1_density_meta.json"))
assert len(dens) == dm["n"]; print("Blautia carriers drawn:", dm["n"], "of", dm["n_pool"], "pool adults (was 1,919 of 1,927)")
dens.to_csv(f"{OUT}/fig1_density.csv", index=False)
json.dump(dm, open(f"{OUT}/fig1_density_meta.json", "w"))

# ---------------------------------------------------------------- panel C: the worked example
sc = pd.read_parquet(f"{P}/work/s8/scores/{STUDY}.parquet", filters=[("analysis_id", "==", CASE)])
CALL = {"low": "below", "high": "above", "within": "within", "expected_but_missing": "missing"}
# (i) ranges: the v2 report rows, call names mapped to the paper's five, each percentile/call re-read from the scores
rep = pd.read_csv(f"{V2}/f1_report.csv")
rep["call5"] = rep.call.map({"low": "below", "high": "above", "within": "within", "absent": "missing"})
tax = pd.read_parquet(f"{P}/resources/backbone/ncbi_taxonomy.parquet", columns=["taxid", "name"])
nm2id = {n: str(t) for t, n in zip(tax.taxid, tax.name)}
for r in rep.itertuples():
    fid = r.label.split("(")[-1].rstrip(")") if r.layer == "Gene families" else nm2id[r.label]
    lay = "ko_eggnog" if r.layer == "Gene families" else "taxonomy_genus"
    s = sc[(sc.layer == lay) & (sc.feature_id == fid)]
    assert len(s) == 1 and CALL[s.call.iloc[0]] == r.call5, (r.label, s)   # the v2 rows, written with missing at 0.70
    assert pd.isna(r.pct) or abs(s.percentile.iloc[0] - r.pct) < 1e-6
rep["fold"] = 2.0 ** rep.x
# the named statement printed beside each row: call and percentile (0.5 / 99.5 are the scorer's codes for beyond the
# 1st / 99th percentile); for a missing feature, the share of reference adults of the sample's size class carrying it
LB = f"{P}/work/s8/refs/gut-assembly-adult-global-v0.8-lenient-loso-{STUDY}"; mL = json.load(open(f"{LB}/manifest.json"))
assert (mL["n_samples"], mL["n_studies"]) == (dm["n_pool"], dm["n_pool_studies"]) == (1562, 24)   # 1576-14, 25-1
band = sc.band.iloc[0]; fam_ref = pd.read_parquet(f"{LB}/features/taxonomy_genus.parquet").set_index("feature_id")
def ordinal(p):
    if p < 1: return "<1st"
    if p > 99: return ">99th"
    n = int(round(p)); return f"{n}{'th' if 10 <= n % 100 <= 20 else {1: 'st', 2: 'nd', 3: 'rd'}.get(n % 10, 'th')}"
CALLNAME = {"below": "below range", "above": "above range", "within": "within range", "missing": "missing"}
# missing at 0.975 (calls.py): a v2 "absent" row (package expected_but_missing at 0.70) stays missing only where >= 97.5 %
# of the reference adults of the sample's depth band carry the feature; otherwise it is "absent, as in reference"
rep["feature_id"] = [r.label.split("(")[-1].rstrip(")") if r.layer == "Gene families" else nm2id[r.label] for r in rep.itertuples()]
rep["layer_id"] = np.where(rep.layer == "Gene families", "ko_eggnog", "taxonomy_genus")
rep["prev_band"] = [CL.prevalence(LB, l).loc[f, f"prevalence_band_{band}"] for l, f in zip(rep.layer_id, rep.feature_id)]
rep.loc[(rep.call5 == "missing") & ~(rep.prev_band >= CL.MISSING_PREV), "call5"] = "absent"
st = []
for r in rep.itertuples():
    if r.call5 == "missing":
        st.append(f"missing: carried by {r.prev_band * 100:.0f}% of reference")
    elif r.call5 == "absent":
        st.append(f"absent (carried by {r.prev_band * 100:.0f}%)")
    else:
        st.append(f"{CALLNAME[r.call5]}, {ordinal(r.pct)} percentile")
rep["statement"] = st; rep["band"] = band
print("report rows: missing", int((rep.call5 == "missing").sum()), "absent", int((rep.call5 == "absent").sum()))
rep.to_csv(f"{OUT}/fig1_ranges.csv", index=False)
print(rep[["label", "call5", "pct", "fold", "statement"]])

# (ii) share of features in each call: this sample (s8 scores, baseline without its study) and reference adults scored
# leave-one-study-out (s12; baseline + held-out healthy, without this study and the Hadza study), computed as
# scripts/viz2/prep.py computes f3_breakdown_cdi.csv: shares over assessed + missing features, averaged over samples.
def shares(d, nmiss):
    tot = d.n_assessed + nmiss
    return pd.DataFrame({"below": d.n_low_raw / tot, "above": d.n_high_raw / tot, "missing": nmiss / tot,
                         "within": (d.n_assessed - d.n_low_raw - d.n_high_raw) / tot, "n_features": tot})


S8 = pd.read_parquet(f"{P}/work/s8/scores/{STUDY}_summaries.parquet").query("analysis_id == @CASE")
mA_ = meta["A"].set_index("sample")
R12 = pd.read_parquet(f"{P}/work/s12/A/oos_summaries.parquet")
R12 = R12[R12["sample"].map(mA_.role).isin(["reference_pool", "heldout_healthy"]) & ~R12["sample"].map(mA_.study).isin([STUDY, HADZA])]
# one sample per individual, the rule of prep_fig5.py and scripts/viz2/prep.py: cur_Subject_ID is the curated
# per-person key, and a study that left it blank or filled it with a timepoint label identifies nobody
_PH = {"", "baseline", "NA", "na", "unknown", "none"}
_sj = pd.read_parquet(f"{P}/work/s0/inventory.parquet", columns=["analysis_id", "cur_Subject_ID"]).drop_duplicates("analysis_id").set_index("analysis_id").cur_Subject_ID
_r = R12.drop_duplicates("sample").assign(subj=lambda d: d["sample"].map(_sj).fillna(""), st=lambda d: d["sample"].map(mA_.study))
_nm = ~_r.subj.isin(_PH)
_keep = set(_r.loc[~_nm, "sample"]) | set(_r[_nm].sort_values("sample").groupby(["st", "subj"])["sample"].first())
R12 = R12[R12["sample"].isin(_keep)]
# missing at 0.975, per sample: the package's expected_but_missing rows (written at 0.70) whose band prevalence in the
# bundle that scored the sample is >= 0.975 (this sample: LOSO-PRJEB26165; reference adults: LOSO-<study> for pool
# samples, the base bundle for held-out samples)
BOF1 = CL.assembly_bundle_of(meta["A"][meta["A"]["sample"].isin(set(R12["sample"]))])
DA1 = pds.dataset(f"{P}/work/s12/A/oos_scores.parquet")
bk, v2chk = [], []
for layer, lab in [("taxonomy_genus", "bacterial genera"), ("ko_eggnog", "gene families (KOs)")]:
    a = S8[S8.layer == layer]; assert len(a) == 1
    # per-feature recount from the scores table must equal the summary row
    c = sc[sc.layer == layer].call.value_counts()
    if not FO_MISSING:   # the variant summaries hold n_missing at 0.975, the score table rows at 0.70
        assert (c.get("low", 0), c.get("high", 0), c.get("expected_but_missing", 0)) == (a.n_low_raw.iloc[0], a.n_high_raw.iloc[0], a.n_missing.iloc[0])
    for grp, d in [("this sample", a), ("reference adults", R12[R12.layer == layer])]:
        if grp == "this sample":
            t = sc[(sc.layer == layer) & (sc.call == "expected_but_missing")][["analysis_id", "feature_id", "band", "call"]].rename(columns={"analysis_id": "sample"})
            t = CL.with_bundle_prevalence(t, {CASE: LB}, layer)
        else:
            t = DA1.to_table(columns=["sample", "feature_id", "band", "call"], filter=(pds.field("layer") == layer) & (pds.field("call") == "expected_but_missing")
                             & pds.field("sample").isin(list(BOF1))).to_pandas()
            t = CL.with_bundle_prevalence(t, BOF1, layer)
        # the 0.70 counts of the score tables are reproduced from the per-feature rows before the rule is applied
        assert (t.groupby("sample").size().reindex(d["sample"] if "sample" in d else [CASE], fill_value=0).to_numpy() == d.n_missing.to_numpy()).all()
        nm = CL.n_missing(t).reindex(d["sample"] if "sample" in d else [CASE], fill_value=0).to_numpy()
        sh = shares(d, nm); sh_old = shares(d, d.n_missing.to_numpy())
        for k in ["missing", "below", "within", "above"]:
            bk.append({"layer": lab, "group": grp, "call": k, "share": sh[k].mean(), "share_missing070": sh_old[k].mean(), "n_samples": len(d),
                       "n_features_median": float(sh.n_features.median()), "n_missing_median": float(np.median(nm)),
                       "n_missing070_median": float(d.n_missing.median()), "n_missing_mean": float(np.mean(nm)),
                       "frac_outside": float(d.frac_outside_raw.iloc[0]) if grp == "this sample" else np.nan})
bk = pd.DataFrame(bk)
# cross-check: the reference shares equal figures/v2/data/f3_breakdown_cdi.csv (scripts/viz2/prep.py, also at 0.975)
v2b = pd.read_csv(f"{V2}/f3_breakdown_cdi.csv").query("group == 'reference adults'")
for blk, lab in [("bacterial genera", "bacterial genera"), ("gene families", "gene families (KOs)")]:
    for k, k2 in [("below", "below"), ("above", "above"), ("absent", "missing"), ("within", "within")]:
        x = bk.query("layer == @lab and group == 'reference adults' and call == @k2").share.iloc[0]
        y_ = v2b.query("block == @blk and call == @k").share
        if len(y_): assert abs(x - y_.iloc[0]) < 1e-9, (lab, k, x, y_.iloc[0])
assert np.allclose(bk.groupby(["layer", "group"]).share.sum(), 1.0)
bk.to_csv(f"{OUT}/fig1_breakdown.csv", index=False)
print(bk.pivot_table(index=["layer", "group"], columns="call", values="share").round(4))

# (iii) the two per-sample summaries: fraction outside (genus) against reference adults; deviation score (assembly
# model of results/s8, leave-one-study-out) against the 14 controls and 56 cases of the same study
m3 = pd.read_csv(f"{V2}/f3_metrics.csv").query("dis == 'C. difficile'")
pa = pd.read_parquet(f"{P}/results/s8/loso_predictions_l1.parquet").query("feature_set == 'reference_relative' and study == @STUDY")
assert abs(pa.set_index("analysis_id").score[CASE] - m3.query("sample == @CASE and metric == 'deviation score'").value.iloc[0]) < 1e-9
fo = R12[R12.layer == "taxonomy_genus"].drop_duplicates("sample").frac_outside_raw
fo_case = float(S8.query("layer == 'taxonomy_genus'").frac_outside_raw.iloc[0])
assert len(fo) == (m3.group == "reference adults").sum() == 1655   # one sample per individual
sc3 = pd.concat([pd.DataFrame({"metric": "fraction outside", "group": "reference adults", "value": fo.to_numpy() * 100}),
                 pd.DataFrame({"metric": "deviation score", "group": pa.y.map({1: "cases", 0: "controls"}).to_numpy(), "value": pa.score.to_numpy(),
                               "sample": pa.analysis_id.to_numpy()})])
sc3["is_case_sample"] = sc3.get("sample").eq(CASE)
sc3 = pd.concat([sc3, pd.DataFrame([{"metric": "fraction outside", "group": "this sample", "value": fo_case * 100, "sample": CASE, "is_case_sample": True}])])
sc3.to_csv(f"{OUT}/fig1_scores.csv", index=False)
ds = pa.set_index("analysis_id").score; dcase = ds[CASE]
summ = {"frac_outside_genus_pct": fo_case * 100, "frac_outside_ref_pctile": float((fo < fo_case).mean() * 100),
        "frac_outside_ref_median_pct": float(fo.median() * 100), "n_ref": int(len(fo)),
        "dev_score": float(dcase), "dev_controls_max": float(ds[pa.set_index("analysis_id").y == 0].max()),
        "dev_controls_median": float(ds[pa.set_index("analysis_id").y == 0].median()),
        "dev_cases_median": float(ds[pa.set_index("analysis_id").y == 1].median()),
        "dev_n_controls": int((pa.y == 0).sum()), "dev_n_cases": int((pa.y == 1).sum()),
        "dev_frac_controls_below": float((ds[pa.set_index("analysis_id").y == 0] < dcase).mean())}
json.dump(summ, open(f"{OUT}/fig1_scores_summary.json", "w"), indent=1)
print(json.dumps(summ, indent=1))
