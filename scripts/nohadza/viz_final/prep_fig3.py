#!/usr/bin/env python3
"""Figure 3 data: the C. difficile cohort (PRJEB26165, assembly pipeline), s8 leave-one-study-out scores.

Samples. Primary analyses only, 56 C. difficile cases and 14 controls, split exactly as scripts/viz2/prep_select.py
does (work/s0/inventory.parquet: is_primary_analysis, cur_Health_status_group Diseased -> case, Healthy/Control ->
control). Every sample was scored against the bundle rebuilt without PRJEB26165
(refs/gut-assembly-adult-global-v0.8-lenient-loso-PRJEB26165, checked from bundle_id in the s8 summaries).

Layers. Taxonomy = bacterial genera (taxonomy_genus); gene families = KEGG orthologs from eggNOG (ko_eggnog).

Feature universe ("assessed features" of the per-sample call bars and the feature pool of every panel). Features of the
LOSO bundle carried by >= 50 % of reference adults (prevalence_weighted, study-weighted), the eligibility rule of
prep_select.py. Within it each sample's feature has one of the five calls: missing (expected_but_missing), below (low),
within, above (high), absent as in reference (no score row: neither detected nor expected). Gene families detected
below the 0.05 copies-per-genome floor (call not_assessable) are left out of that sample's denominator (counted in
fig3_calls.csv as n_not_assessable). Displayed features must also be named: families in Bacteria/Archaea with an NCBI
name, KOs with a map_ko_name entry that is not "uncharacterized"/"hypothetical" (prep_select.py rule).

Deviation from the median, used to rank a sample's features: |percentile - 50|, a missing feature counting as the 0th
percentile (distance 50), as s8_evaluate.py and prep_select.py treat absence. Absent-as-in-reference features are not
deviations and are never ranked.

Per-sample summaries. Deviation score: results/s8/loso_predictions_l1.parquet, feature_set reference_relative
(L1 logistic regression decision function = log-odds, model trained without PRJEB26165); fraction outside: genus
frac_outside_raw from work/s8/scores/PRJEB26165_summaries.parquet. Both are the values of figures/v2/data/f3_metrics.csv
(asserted below).

Writes figures/final/data/fig3_*.csv.
"""
import gzip, os, re, sys
import numpy as np, pandas as pd, pyarrow.dataset as ds
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import calls as CL   # presence/absence calls at 0.975 (calls.py)
from sklearn.metrics import roc_auc_score

P = (os.environ.get("CHECKGM_PROJECT") or "/home/classes/bios/270/khoa/meta2/project").rstrip("/")
FO_MISSING = os.environ.get("CHECKGM_FO_MISSING") == "1"   # variant: checkGM-FO counts missing: unexpected
OUT = os.environ.get("FIG3_OUT") or f"{P}/figures/final/data"; os.makedirs(OUT, exist_ok=True)   # FIG3_OUT: write a variant elsewhere
CDI = "PRJEB26165"; BL = f"{P}/refs/gut-assembly-adult-global-v0.8-lenient-loso-{CDI}"; MIN_PREV = 0.5; LN2 = np.log(2)
LAYERS = {"taxonomy_genus": "taxonomy", "ko_eggnog": "gene families"}

# ---- samples
inv = pd.read_parquet(f"{P}/work/s0/inventory.parquet", columns=["analysis_id", "cur_Health_status_group", "is_primary_analysis"]).set_index("analysis_id")
sm = pd.read_parquet(f"{P}/work/s8/scores/{CDI}_summaries.parquet")
assert set(sm.bundle_id) == {f"gut-assembly-adult-global-v0.8-lenient-loso-{CDI}_PRJEB49206"}   # leave-two-out
ids = sm.analysis_id.unique()
meta = pd.DataFrame({"sample": ids}); meta = meta[meta["sample"].map(inv.is_primary_analysis).astype(bool)]
meta["group"] = meta["sample"].map(inv.cur_Health_status_group).map({"Diseased": "case", "Healthy": "control", "Control": "control"})
meta = meta.dropna(subset=["group"]).reset_index(drop=True)
assert meta.group.value_counts().to_dict() == {"case": 56, "control": 14}
S = set(meta["sample"])

# deviation score (s8 LOSO) and genus fraction outside, cross-checked against figures/v2/data/f3_metrics.csv
pr = pd.read_parquet(f"{P}/results/s8/loso_predictions_l1.parquet").query("study == @CDI and feature_set == 'reference_relative'").set_index("analysis_id")
assert len(pr) == 70 and set(pr.index) == S and (pr.y.map({1: "case", 0: "control"}) == meta.set_index("sample").group.reindex(pr.index)).all()
fo = sm.query("layer == 'taxonomy_genus'").drop_duplicates("analysis_id").set_index("analysis_id").frac_outside_raw
meta["dev_score"] = meta["sample"].map(pr.score); meta["frac_outside_genus"] = meta["sample"].map(fo)
f3m = pd.read_csv(f"{P}/figures/v2/data/f3_metrics.csv").query("dis == 'C. difficile' and group != 'reference adults'")
for met, col in (("deviation score", "dev_score"), ("fraction outside", "frac_outside_genus")):
    v = f3m[f3m.metric == met].set_index("sample").value
    assert len(v) == 70 and (FO_MISSING or np.allclose(v.reindex(meta["sample"]).to_numpy(), meta[col].to_numpy())), met
y = (meta.group == "case").astype(int); meta0 = meta.copy(); meta0_order = list(meta["sample"])
AUROC = {"deviation score": roc_auc_score(y, meta.dev_score), "fraction outside (genera)": roc_auc_score(y, meta.frac_outside_genus)}
meta["frac_outside_genus_dup"] = meta["sample"].map(sm.query("layer == 'taxonomy_genus'").drop_duplicates("analysis_id").set_index("analysis_id").frac_outside_raw)

# ---- names
tax = pd.read_parquet(f"{P}/resources/backbone/ncbi_taxonomy.parquet", columns=["taxid", "name", "domain_taxid"])
tax["taxid"] = tax.taxid.astype(str); TNAME = dict(zip(tax.taxid, tax.name)); PROK = set(tax.taxid[tax.domain_taxid.isin([2, 2157])])
KNAME = {}
with gzip.open(f"{P}/staging/cmd3_humann/mapping/map_ko_name.txt.gz", "rt") as fh:
    for line in fh:
        q = line.rstrip("\n").split("\t")
        if len(q) > 1: KNAME[q[0]] = q[1]


def name_of(layer, f):
    if layer == "taxonomy_genus":
        return TNAME.get(f) if f in PROK else None
    n = KNAME.get(f)
    return None if not n or any(w in n.lower() for w in ("uncharacterized", "hypothetical")) else n


SYM = {}
for m in re.finditer(r'"name":"(K\d{5})\s+([^;"]*);', open(f"{P}/staging/kegg/ko00001.json").read()):
    SYM.setdefault(m.group(1), m.group(2).split(",")[0].strip())


def short_ko(n, k, width=200):
    """display label of a KO: its KEGG name without EC numbers, cut at a word boundary, with the gene symbol"""
    n = re.sub(r"\s*\[EC:[^\]]*\]", "", n).strip()
    if len(n) > width:
        n = n[:width].rsplit(" ", 1)[0].rstrip(",;/-") + "\u2026"
    return f"{n} ({SYM[k]})" if k in SYM else f"{n} ({k})"


# ---- scores and reference
SC, REF = {}, {}
for layer in LAYERS:
    t = ds.dataset(f"{P}/work/s8/scores/{CDI}.parquet").to_table(
        columns=["analysis_id", "feature_id", "band", "value", "percentile", "call"],
        filter=(ds.field("layer") == layer) & ds.field("analysis_id").isin(list(S))).to_pandas()
    SC[layer] = t.rename(columns={"analysis_id": "sample"}).assign(feature_id=lambda d: d.feature_id.astype(str))
    r = pd.read_parquet(f"{BL}/features/{layer}.parquet"); r["feature_id"] = r.feature_id.astype(str)
    REF[layer] = r.set_index("feature_id")
UNIV = {l: sorted(REF[l].index[REF[l].prevalence_weighted >= MIN_PREV]) for l in LAYERS}
NAMED = {l: [f for f in UNIV[l] if name_of(l, f)] for l in LAYERS}

# ---- per sample x feature table over the universe (five calls, percentile with missing -> 0)
C5 = {"expected_but_missing": "missing", "low": "below", "within": "within", "high": "above"}
long = []
for l in LAYERS:
    t = SC[l][SC[l].feature_id.isin(set(UNIV[l]))]
    full = pd.MultiIndex.from_product([meta["sample"], UNIV[l]], names=["sample", "feature_id"]).to_frame(index=False)
    full = full.merge(t, on=["sample", "feature_id"], how="left")
    full["call5"] = full.call.map(C5).fillna("absent")
    full.loc[full.call == "not_assessable", "call5"] = "not_assessable"
    full["layer"] = l
    long.append(full)
L = pd.concat(long, ignore_index=True)
# missing at 0.975 (calls.py): a package expected_but_missing row (written at 0.70) is kept as missing only where the
# reference prevalence in the sample's depth band, in the LOSO bundle that scored the sample, is >= 0.975; otherwise the
# feature is "absent, as in reference" (no call)
L["prev_band"] = np.nan
for l in LAYERS:
    m = (L.layer == l) & L.band.notna()
    L.loc[m, "prev_band"] = CL.band_prevalence(L[m], BL, l)
L["missing070"] = L.call5 == "missing"                                  # the earlier rule, kept for the change log only
L.loc[L.missing070 & ~(L.prev_band >= CL.MISSING_PREV), "call5"] = "absent"
L["pct0"] = np.where(L.call5 == "missing", 0.0, L.percentile)          # missing -> 0th percentile
L["dist"] = (L.pct0 - 50).abs()

# per-sample call counts (stacked bars)
cnt = L[L.call5 != "not_assessable"].groupby(["sample", "layer", "call5"]).size().unstack(fill_value=0)
C6 = ["missing", "below", "within", "above", "absent"]
for c in C6:
    if c not in cnt: cnt[c] = 0
cnt = cnt[C6]
cnt["n_universe"] = cnt.sum(axis=1)
na = L[L.call5 == "not_assessable"].groupby(["sample", "layer"]).size()
cnt["n_not_assessable"] = na.reindex(cnt.index).fillna(0).astype(int)
cnt = cnt.reset_index()
calls = cnt.melt(id_vars=["sample", "layer", "n_universe", "n_not_assessable"], value_vars=C6,
                 var_name="call", value_name="n")
calls["share"] = calls.n / calls.n_universe
# share among the features with a call (missing + below + within + above); "absent, as in reference" is not a call
# (the definition of Figs 1 and 4 and of the paper's breakdowns)
calls["n_called"] = calls[["sample", "layer"]].merge(calls[calls.call != "absent"].groupby(["sample", "layer"]).n.sum().rename("n_called").reset_index(),
                                                      on=["sample", "layer"], how="left").n_called.to_numpy()
calls["share_called"] = np.where(calls.call == "absent", np.nan, calls.n / calls.n_called)
calls = calls.merge(meta[["sample", "group"]], on="sample")
calls["block"] = calls.layer.map(LAYERS)
calls.to_csv(f"{OUT}/fig3_calls.csv", index=False)

# per-sample summaries + ordering (by deviation score, highest first, within group)
meta = meta.sort_values(["group", "dev_score"], ascending=[True, False]).reset_index(drop=True)
meta["order"] = meta.groupby("group").cumcount() + 1
# fraction of the (taxonomy) universe outside or missing, for the stacked-bar cross-check
tx = cnt[cnt.layer == "taxonomy_genus"].set_index("sample")
meta["tax_missing_share"] = meta["sample"].map(tx.missing / tx.n_universe)
meta.to_csv(f"{OUT}/fig3_samples.csv", index=False)

# ---- choosing the case and the control
# rule (main): the case whose deviation score is closest to the case median, the control closest to the control median
# (ties broken by sample id). Variant: the same rule on the genus fraction outside.
def closest(g, col):
    d = meta[meta.group == g].assign(_d=lambda x: (x[col] - x[col].median()).abs()).sort_values(["_d", "sample"])
    return d["sample"].iloc[0], d[col].median()

PAIRS = {}
for tag, col in (("devmedian", "dev_score"), ("fomedian", "frac_outside_genus")):
    (ca, mca), (co, mco) = closest("case", col), closest("control", col)
    PAIRS[tag] = (ca, co, col, mca, mco)
print("pairs:", {k: v[:2] for k, v in PAIRS.items()})


# ---- report rows for one pair
def glyph(layer, f, row, band):
    r = REF[layer].loc[f]
    def q(p):
        if layer == "ko_eggnog":
            v = r.get(f"p{p}_band_{band}", np.nan)
            return r[f"p{p}"] if pd.isna(v) else v
        return r[f"p{p}"]
    qs = {p: q(p) for p in ["1", "2_5", "25", "50", "75", "97_5", "99"]}
    if layer == "taxonomy_genus":     # CLR: difference from the median, in log2 units
        tr = lambda v: (v - qs["50"]) / LN2
    else:                              # copies per genome: log2 ratio to the median
        tr = lambda v: np.log2(v / qs["50"])
    out = {"lo99": tr(qs["1"]), "lo": tr(qs["2_5"]), "q1": tr(qs["25"]), "q3": tr(qs["75"]), "hi": tr(qs["97_5"]), "hi99": tr(qs["99"])}
    out["x"] = tr(row["value"]) if row is not None and pd.notna(row["value"]) else np.nan
    return out


def report_rows(case, ctrl, k, tag):
    rows = []
    sub = L[(L["sample"] == case) & L.call5.isin(["missing", "below", "within", "above"])].copy()
    sub = sub[sub.apply(lambda r: r.feature_id in set(NAMED[r.layer]), axis=1)]
    sub["prev"] = [REF[l].loc[f, "prevalence_weighted"] for l, f in zip(sub.layer, sub.feature_id)]
    for l, (klo, khi) in k.items():
        if klo + khi == 0: continue
        s = sub[sub.layer == l].copy()
        # the case's largest deviations on each side of the median, klo below it (missing included) and khi above it;
        # within a side by |pct - 50|, then a missing feature first, then the further from the median on the value
        # scale, then the more prevalent in the reference
        s["gx"] = [abs(glyph(l, f, r, r["band"])["x"]) if r.call5 != "missing" else np.inf for f, (_, r) in zip(s.feature_id, s.iterrows())]
        s["side"] = np.where(s.pct0 < 50, "low", "high")
        key = ["dist", "gx", "prev", "feature_id"]; asc = [False, False, False, True]
        s = pd.concat([s[s.side == "low"].sort_values(key, ascending=asc).head(klo),
                       s[s.side == "high"].sort_values(key, ascending=asc).head(khi)])
        s["rank"] = np.arange(1, len(s) + 1)
        for _, r in s.iterrows():
            for role, smp in (("case", case), ("control", ctrl)):
                rr = L[(L["sample"] == smp) & (L.layer == l) & (L.feature_id == r.feature_id)].iloc[0]
                band = SC[l].loc[SC[l]["sample"] == smp, "band"].iloc[0]
                g = glyph(l, r.feature_id, None if rr.call5 in ("absent", "missing") else rr, band)
                nm = name_of(l, r.feature_id)
                rows.append({"pair": tag, "role": role, "side": r.side, "sample": smp, "layer": l, "block": LAYERS[l], "feature_id": r.feature_id,
                             "name": nm if l == "taxonomy_genus" else short_ko(nm, r.feature_id), "rank": int(r["rank"]),
                             "pct": rr.percentile, "pct0": rr.pct0, "call": rr.call5, "dist_case": r.dist,
                             "prevalence_weighted": r.prev, "band": band, **g})
    return pd.DataFrame(rows)


K_MAIN = {"taxonomy_genus": (8, 4), "ko_eggnog": (4, 2)}   # (below the median, above it)
for tag, (ca, co, col, mca, mco) in PAIRS.items():
    rep = report_rows(ca, co, K_MAIN, tag)
    rep.to_csv(f"{OUT}/fig3_report_{tag}.csv", index=False)
    print(tag, ca, co, "\n", rep[rep.role == "case"][["block", "name", "pct", "call"]].to_string(index=False))
    print(rep[rep.role == "control"][["block", "name", "pct", "call"]].to_string(index=False))
# taxonomy-only variant of the main pair
ca, co = PAIRS["devmedian"][:2]
report_rows(ca, co, {"taxonomy_genus": (11, 5), "ko_eggnog": (0, 0)}, "devmedian_taxonly").to_csv(f"{OUT}/fig3_report_devmedian_taxonly.csv", index=False)
pd.DataFrame([{"pair": t, "case": v[0], "control": v[1], "rule_metric": v[2], "case_group_median": v[3], "control_group_median": v[4],
               "case_value": float(meta.set_index("sample").loc[v[0], v[2]]), "control_value": float(meta.set_index("sample").loc[v[1], v[2]])}
              for t, v in PAIRS.items()]).to_csv(f"{OUT}/fig3_pairs.csv", index=False)

# ---- heatmap rows
# rule A (main): within-study AUROC of the percentile (missing and absent -> 0th percentile for taxonomy; for gene
# families an absent-as-in-reference sample is left out, as prep_select.py does), cases vs controls; top k per layer by
# |AUROC - 0.5|, ties by |median shift|. Rule B (variant): share of cases outside (missing + below + above), top k.
rank = []
for l in LAYERS:
    d = L[(L.layer == l) & L.feature_id.isin(set(NAMED[l]))].merge(meta[["sample", "group"]], on="sample")
    # undetected (missing or absent) -> 0th percentile in both layers, and a gene below the copy floor -> 0th percentile.
    # Until the 0.975 rule this read "missing -> 0, a gene family absent as in reference left out" (prep_select.py); with
    # missing at 0.70 every undetected cell of the drawn KO rows was missing (all have band prevalence >= 0.70), so the
    # drawn rows' AUROCs are unchanged, and the ranking no longer depends on the missing threshold.
    x = d.pct0.where(d.call5 != "not_assessable", 0.0).fillna(0.0)
    d = d.assign(x=x)
    for f, g in d.groupby("feature_id"):
        g2 = g.dropna(subset=["x"]); yy = (g2.group == "case").astype(int)
        if yy.sum() < 5 or (1 - yy).sum() < 5: continue
        au = roc_auc_score(yy, g2.x)
        cs = g[g.group == "case"]; ct = g[g.group == "control"]
        rank.append({"layer": l, "feature_id": f, "name": name_of(l, f) if l == "taxonomy_genus" else short_ko(name_of(l, f), f),
                     "auroc": au, "median_case": g2.x[yy == 1].median(), "median_control": g2.x[yy == 0].median(),
                     "share_out_case": cs.call5.isin(["missing", "below", "above"]).mean(),
                     "share_out_control": ct.call5.isin(["missing", "below", "above"]).mean(),
                     "share_low_case": cs.call5.isin(["missing", "below"]).mean(), "share_low_control": ct.call5.isin(["missing", "below"]).mean(),
                     "share_above_case": (cs.call5 == "above").mean(), "share_above_control": (ct.call5 == "above").mean(),
                     "prevalence_weighted": REF[l].loc[f, "prevalence_weighted"]})
R = pd.DataFrame(rank); R["shift"] = R.median_case - R.median_control; R["strength"] = (R.auroc - 0.5).abs()
R.to_csv(f"{OUT}/fig3_feature_ranking.csv", index=False)
# cross-check against prep_select.py's ranking (same rule; its prevalence filter uses the full bundle, not the LOSO one)
_sr = pd.read_csv(f"{P}/figures/v2/data/sel_ranking.csv", dtype={"feature_id": str}).query("panel == 'cdi'")
_cmp = R.merge(_sr[["layer", "feature_id", "mean_auroc"]], on=["layer", "feature_id"])
print("AUROC vs sel_ranking: n =", len(_cmp), "max |diff| =", float((_cmp.auroc - _cmp.mean_auroc).abs().max()))
K_HEAT = {"taxonomy_genus": 12, "ko_eggnog": 8}


# rule C (variant): the fixed set of the journal figure (figures/v2/data/f3_range_cdi.csv, 12 families + 5 KOs)
FIX = pd.read_csv(f"{P}/figures/v2/data/f3_range_cdi.csv")[["block", "name", "side"]].drop_duplicates()


def pick(rule):
    out = []
    if rule == "paper":
        for l, blk in (("taxonomy_genus", "Bacterial genera"), ("ko_eggnog", "Gene families")):
            fx = FIX[FIX.block == blk]
            r = R[R.layer == l].copy()
            full = {f: name_of(l, f) for f in r.feature_id}
            # a KO name shared by two picked KOs carries its id, "name (K01880)" (scripts/viz2/prep.py)
            ids = set(fx.name.str.extract(r"\((K\d{5})\)$")[0].dropna())
            r = r[r.feature_id.map(full).isin(set(fx.name)) | r.feature_id.isin(ids)]
            # a name shared by two KOs (glycyl-tRNA synthetase: K01880, K14164): keep the one whose per-sample
            # percentiles are the journal table's
            if r.feature_id.map(full).duplicated().any():
                jr = pd.read_csv(f"{P}/figures/v2/data/f3_range_cdi.csv")
                keep = []
                for f in r.feature_id:
                    j = jr[jr.name == full[f]].set_index("sample").pct
                    mine = L[(L.layer == l) & (L.feature_id == f)].set_index("sample").percentile.reindex(j.index)
                    if np.allclose(mine.to_numpy(), j.to_numpy(), equal_nan=True): keep.append(f)
                r = r[r.feature_id.isin(keep)]
            assert len(r) == len(fx), (l, len(r), len(fx))
            r = r.assign(_d=(r.auroc >= 0.5).astype(int)).sort_values(["_d", "strength"], ascending=[True, False])
            out.append(r.assign(row=np.arange(1, len(r) + 1), rule=rule).drop(columns=["_d"]))
        return pd.concat(out)
    for l, k in K_HEAT.items():
        r = R[R.layer == l].assign(_s=lambda d: d["shift"].abs())
        if rule == "auroc":
            r = r.sort_values(["strength", "_s", "name"], ascending=[False, False, True]).head(k)
        else:
            r = r.sort_values(["share_out_case", "strength", "name"], ascending=[False, False, True]).head(k)
        # rows: lower in cases first (top), then higher; strongest first
        r = r.assign(_d=(r.auroc >= 0.5).astype(int)).sort_values(["_d", "strength"], ascending=[True, False])
        out.append(r.assign(row=np.arange(1, len(r) + 1), rule=rule).drop(columns=["_s", "_d"]))
    return pd.concat(out)


for rule in ("auroc", "outside", "paper"):
    rows = pick(rule)
    h = L.merge(rows[["layer", "feature_id", "name", "row", "auroc", "rule"]], on=["layer", "feature_id"]).merge(meta[["sample", "group", "order"]], on="sample")
    h["block"] = h.layer.map(LAYERS)
    h[["rule", "block", "layer", "feature_id", "name", "row", "auroc", "sample", "group", "order", "percentile", "call5"]].to_csv(f"{OUT}/fig3_heat_{rule}.csv", index=False)
    print(rule, rows[["layer", "name", "auroc", "share_out_case", "share_out_control"]].round(3).to_string(index=False))

# ---- panel a on the journal rows (decided in the final audit): the same 12 families + 5 KOs as panel b, ordered within
# each layer by the case's signed deviation from the median (pct0 - 50; missing = 0th pct, so it comes first); a feature
# absent (as in reference) in the case has no deviation and goes last
def report_fixed(case, ctrl, rows, tag):
    out = []
    for l in LAYERS:
        fids = rows[rows.layer == l].feature_id.tolist()
        cs = L[(L["sample"] == case) & (L.layer == l) & L.feature_id.isin(fids)].copy()
        cs["absent_last"] = (cs.call5 == "absent").astype(int)
        cs["dev"] = cs.pct0 - 50
        cs = cs.sort_values(["absent_last", "dev", "feature_id"])
        for rank, (_, r) in enumerate(cs.iterrows(), start=1):
            for role, smp in (("case", case), ("control", ctrl)):
                rr = L[(L["sample"] == smp) & (L.layer == l) & (L.feature_id == r.feature_id)].iloc[0]
                band = SC[l].loc[SC[l]["sample"] == smp, "band"].iloc[0]
                g = glyph(l, r.feature_id, None if rr.call5 in ("absent", "missing") else rr, band)
                nm = name_of(l, r.feature_id)
                out.append({"pair": tag, "role": role, "side": "low" if r.dev < 0 else "high", "sample": smp, "layer": l, "block": LAYERS[l],
                            "feature_id": r.feature_id, "name": nm if l == "taxonomy_genus" else short_ko(nm, r.feature_id), "rank": rank,
                            "pct": rr.percentile, "pct0": rr.pct0, "call": rr.call5, "dist_case": abs(r.dev) if pd.notna(r.dev) else np.nan,
                            "prevalence_weighted": REF[l].loc[r.feature_id, "prevalence_weighted"], "band": band, **g})
    return pd.DataFrame(out)


JROWS = pick("paper")
for tag, (ca, co, col, mca, mco) in PAIRS.items():
    rj = report_fixed(ca, co, JROWS, f"{tag}_journal")
    rj.to_csv(f"{OUT}/fig3_report_{tag}_journal.csv", index=False)
    print(tag, "journal rows\n", rj[rj.role == "case"][["block", "name", "pct", "call"]].to_string(index=False))

# headline numbers for the notes
summ = {"n_case": int((meta.group == "case").sum()), "n_control": int((meta.group == "control").sum()),
        "auroc_dev": AUROC["deviation score"], "auroc_fo_genus": AUROC["fraction outside (genera)"],
        "univ_tax": len(UNIV["taxonomy_genus"]), "univ_ko": len(UNIV["ko_eggnog"]),
        "named_tax": len(NAMED["taxonomy_genus"]), "named_ko": len(NAMED["ko_eggnog"]),
        "med_dev_case": meta[meta.group == "case"].dev_score.median(), "med_dev_control": meta[meta.group == "control"].dev_score.median(),
        "med_fo_case": meta[meta.group == "case"].frac_outside_genus.median(), "med_fo_control": meta[meta.group == "control"].frac_outside_genus.median()}
for g in ("case", "control"):
    for l in LAYERS:
        c = calls[(calls.group == g) & (calls.layer == l)].groupby("call").share.mean()
        for k_, v in c.items(): summ[f"meanshare_{g}_{LAYERS[l]}_{k_}"] = v
pd.Series(summ).to_csv(f"{OUT}/fig3_numbers.csv", header=["value"])
print(pd.Series(summ).to_string())


# ---- panel a, round 7 (user spec): the case's own largest deviations, after removing study-wide losses
# Rule: candidates are the case's named, called features (missing / below / within / above). A feature that is missing
# or absent (as in reference) in at least half of the study's 14 controls is excluded: its loss is study-wide (protocol
# or artefact), not specific to the case. Remaining features are ranked by |pct0 - 50| (missing = 0th percentile, i.e.
# the most extreme), ties by |log2 distance from the median|, then reference prevalence. Top 8 families and 4 gene
# families; rows are ordered by the signed deviation (pct0 - 50), most depleted first. Control: the same features.
CTRL_S = set(meta[meta.group == "control"]["sample"])
def ctrl_loss(l):
    c = L[(L.layer == l) & L["sample"].isin(CTRL_S)]
    return c.assign(lost=c.call5.isin(["missing", "absent"])).groupby("feature_id").lost.mean()
LOSS = {l: ctrl_loss(l) for l in LAYERS}
K_OWN = {"taxonomy_genus": 8, "ko_eggnog": 4}

def report_own(case, ctrl, tag, k=K_OWN, max_loss=0.5):
    out, cand_log = [], []
    for l, kk in k.items():
        s = L[(L["sample"] == case) & (L.layer == l) & L.call5.isin(["missing", "below", "within", "above"])].copy()
        s = s[s.feature_id.isin(set(NAMED[l]))]
        s["ctrl_loss"] = s.feature_id.map(LOSS[l])
        s["prev"] = [REF[l].loc[f, "prevalence_weighted"] for f in s.feature_id]
        s["gx"] = [abs(glyph(l, f, r, r["band"])["x"]) if r.call5 != "missing" else np.inf for f, (_, r) in zip(s.feature_id, s.iterrows())]
        s["excluded"] = s.ctrl_loss >= max_loss - 1e-9
        s = s.sort_values(["dist", "gx", "prev", "feature_id"], ascending=[False, False, False, True])
        cand_log.append(s.head(kk + 12).assign(name=[name_of(l, f) for f in s.head(kk + 12).feature_id])[["layer", "name", "call5", "pct0", "dist", "ctrl_loss", "excluded"]])
        s = s[~s.excluded].head(kk).assign(sdev=lambda d: d.pct0 - 50).sort_values(["sdev", "gx"], ascending=[True, False])
        for rank, (_, r) in enumerate(s.iterrows(), start=1):
            for role, smp in (("case", case), ("control", ctrl)):
                rr = L[(L["sample"] == smp) & (L.layer == l) & (L.feature_id == r.feature_id)].iloc[0]
                band = SC[l].loc[SC[l]["sample"] == smp, "band"].iloc[0]
                g = glyph(l, r.feature_id, None if rr.call5 in ("absent", "missing") else rr, band)
                nm = name_of(l, r.feature_id)
                out.append({"pair": tag, "role": role, "side": "low" if r.sdev < 0 else "high", "sample": smp, "layer": l, "block": LAYERS[l],
                            "feature_id": r.feature_id, "name": nm if l == "taxonomy_genus" else short_ko(nm, r.feature_id), "rank": rank,
                            "pct": rr.percentile, "pct0": rr.pct0, "call": rr.call5, "dist_case": r.dist, "ctrl_loss_share": r.ctrl_loss,
                            "prevalence_weighted": r.prev, "band": band, **g})
    print(pd.concat(cand_log).to_string(index=False))
    return pd.DataFrame(out)

ca, co = PAIRS["devmedian"][:2]
ro = report_own(ca, co, "devmedian_own")
ro.to_csv(f"{OUT}/fig3_report_devmedian_own.csv", index=False)
print("own-deviation rows (round 7)\n", ro[["role", "block", "name", "pct", "call", "ctrl_loss_share"]].to_string(index=False))
# variant: stricter loss rule, >= 6 of 14 controls (removes Fusobacteriaceae, 6/14 missing, and Fibrobacteraceae, 6/14)
ro6 = report_own(ca, co, "devmedian_own6", max_loss=6 / 14)
ro6.to_csv(f"{OUT}/fig3_report_devmedian_own6.csv", index=False)
print("own-deviation rows, >= 6/14 rule\n", ro6[ro6.role == "case"][["block", "name", "pct", "call", "ctrl_loss_share"]].to_string(index=False))


# ================================================================== round 9
# (1) the heatmap rows, fixed here so panel a can show exactly the same features in the same order: the journal rows
#     ("paper" rule) minus the two weakest families, i.e. the 10 families with the largest |AUROC - 0.5| and the 5 gene
#     families (KEGG orthologs); within each layer lower-in-cases first, strongest first (the "row" order of pick()).
K_TAX9 = 10
HR = JROWS.copy()
keep_tax = HR[HR.layer == "taxonomy_genus"].assign(s=lambda d: (d.auroc - 0.5).abs()).sort_values("s", ascending=False).head(K_TAX9).feature_id
HR = HR[(HR.layer != "taxonomy_genus") | HR.feature_id.isin(set(keep_tax))].copy()
if os.environ.get("FIG3_ROWS", "q") == "q":     # main since 2026-10-29; FIG3_ROWS=paper gives the earlier call-share rows
    # variant (2026-10-29): rows by the cohort test of Supplementary Fig. 2 (figS2_volcano.csv, Mann-Whitney, BH within
    # layer) among features shifted by >= 10 points: the 10 families with the smallest q; the 3 KO lower and the 2 higher in
    # cases with the smallest q. Within layer: lower in cases first, then higher, each by q.
    V = pd.read_csv(f"{P}/figures/final/data/figS2_volcano.csv", dtype={"feature_id": str})
    V = V[V["shift"].abs() >= 10].sort_values(["q", "feature_id"])
    vf = V[V.layer == "taxonomy_genus"].head(10)
    vk = V[V.layer == "ko_eggnog"]; vk = pd.concat([vk[vk["shift"] < 0].head(3), vk[vk["shift"] > 0].head(2)])
    sel = pd.concat([vf, vk]).assign(_d=lambda d: (d["shift"] > 0).astype(int))
    sel = sel.sort_values(["layer", "_d", "q"], key=lambda c: c.map({"taxonomy_genus": 0, "ko_eggnog": 1}) if c.name == "layer" else c)
    sel["row"] = sel.groupby("layer").cumcount() + 1
    HR = R.merge(sel[["layer", "feature_id", "row", "q"]], on=["layer", "feature_id"], how="inner")
    assert len(HR) == 15, len(HR)
HR = HR.sort_values(["layer", "row"], key=lambda c: c.map({"taxonomy_genus": 0, "ko_eggnog": 1}) if c.name == "layer" else c)
HR["row9"] = HR.groupby("layer").cumcount() + 1
HR["direction"] = np.where(HR.auroc >= 0.5, 1, -1)          # +1: higher percentile in cases
HR["ko_id"] = np.where(HR.layer == "ko_eggnog", HR.feature_id, "")


def ko_short(n, width=200):
    """KEGG name of a KO without EC numbers, cut at a word boundary (the KO id is printed separately)."""
    n = re.sub(r"\s*\[EC:[^\]]*\]", "", n).strip()
    if len(n) > 50 and ", " in n:            # a long KEGG name keeps its leading clause (the protein family), no ellipsis
        n = n.split(", ")[0]
    return n if len(n) <= width else n[:width].rsplit(" ", 1)[0].rstrip(",;/-") + "…"


HR["label_name"] = [name_of(l, f) if l == "taxonomy_genus" else ko_short(name_of(l, f)) for l, f in zip(HR.layer, HR.feature_id)]
HR["type"] = HR.layer.map({"taxonomy_genus": "genus", "ko_eggnog": "KO"})
HR[["layer", "feature_id", "type", "label_name", "ko_id", "row9", "auroc", "direction", "median_case", "median_control"]].to_csv(f"{OUT}/fig3_rows9.csv", index=False)
print("round-9 heatmap rows\n", HR[["layer", "label_name", "auroc", "direction"]].round(3).to_string(index=False))

# (2) choosing the pair on those rows. Per sample and row: x = percentile, an undetected feature (missing or absent) -> 0
#     (as the AUROC ranking treats them), a gene below the copy floor -> 0. (Before the 0.975 rule a gene family absent as
#     in reference was skipped.) The rows come from the journal selection, re-picked under the 0.975 rule on 2026-10-29;
#     on them this rule picks MGYA00694620 / MGYA00695176 (MGYA00693877 by typicality alone, before the WI-IQR condition;
#     MGYA00694833 / MGYA00695535 on the earlier rows).
#     Case: the largest mean signed deviation from the reference median in the direction that separates cases,
#           mean_f d_f * (x_f - 50)  (d_f = +1 if cases sit higher, -1 if lower)  -> "strongest deviation".
#     Control: the smallest mean |x_f - median_f(controls)| -> "most typical of controls" on the same rows, among the
#           controls whose checkGM-WI lies within the controls' interquartile range (else the one closest to their median).
#     Ties by sample id. The previous rule (closest to the group median of the deviation score) is kept as a variant.
X9 = L.merge(HR[["layer", "feature_id", "direction"]], on=["layer", "feature_id"])
x = X9.pct0.where(X9.call5 != "not_assessable", 0.0)
X9["x"] = x.fillna(0.0)          # undetected -> 0th percentile in both layers (independent of the missing rule; see the ranking)
X9 = X9.merge(meta[["sample", "group"]], on="sample")
cmed = X9[X9.group == "control"].groupby(["layer", "feature_id"]).x.median().rename("ctrl_med").reset_index()
X9 = X9.merge(cmed, on=["layer", "feature_id"])
X9["signed_dev"] = X9.direction * (X9.x - 50); X9["ctrl_dist"] = (X9.x - X9.ctrl_med).abs()
SEL = X9.groupby(["sample", "group"]).agg(case_dir_dev=("signed_dev", "mean"), ctrl_typicality=("ctrl_dist", "mean"), n_rows=("x", lambda v: v.notna().sum())).reset_index()
SEL = SEL.merge(meta[["sample", "dev_score", "frac_outside_genus"]], on="sample")
ca9 = SEL[SEL.group == "case"].sort_values(["case_dir_dev", "sample"], ascending=[False, True]).iloc[0]
# control (2026-10-29): only controls whose checkGM-WI lies within the controls' interquartile range are eligible (none ->
# the control closest to the controls' median WI), so the control drawn in panel a also sits mid-box in panel c.
CT = SEL[SEL.group == "control"].copy(); CT["wi"] = -CT.dev_score
q1, q3 = CT.wi.quantile([0.25, 0.75])
CT["wi_iqr"] = CT.wi.between(q1, q3)
if not CT.wi_iqr.any():
    CT["wi_iqr"] = (CT.wi - CT.wi.median()).abs() == (CT.wi - CT.wi.median()).abs().min()
co9_any = CT.sort_values(["ctrl_typicality", "sample"]).iloc[0]     # the earlier rule, typicality alone (reported only)
co9 = CT[CT.wi_iqr].sort_values(["ctrl_typicality", "sample"]).iloc[0]
SEL = SEL.merge(CT[["sample", "wi_iqr"]], on="sample", how="left")
print(f"control WI IQR [{q1:.2f}, {q3:.2f}], median {CT.wi.median():.2f}; {int(CT.wi_iqr.sum())} eligible; "
      f"typicality alone would pick {co9_any['sample']} (WI {co9_any.wi:.2f})")
SEL.to_csv(f"{OUT}/fig3_pair_selection9.csv", index=False)
print("round-9 pair: case", ca9["sample"], round(ca9.case_dir_dev, 2), "WI", round(-ca9.dev_score, 2),
      "| control", co9["sample"], round(co9.ctrl_typicality, 2), "WI", round(-co9.dev_score, 2))
PAIRS["rows9"] = (ca9["sample"], co9["sample"], "rows9", np.nan, np.nan)
pd.DataFrame([{"pair": t, "case": v[0], "control": v[1], "rule_metric": v[2],
               "case_dev_score": float(meta.set_index("sample").loc[v[0], "dev_score"]), "control_dev_score": float(meta.set_index("sample").loc[v[1], "dev_score"]),
               "case_fo_genus": float(meta.set_index("sample").loc[v[0], "frac_outside_genus"]), "control_fo_genus": float(meta.set_index("sample").loc[v[1], "frac_outside_genus"])}
              for t, v in PAIRS.items()]).to_csv(f"{OUT}/fig3_pairs.csv", index=False)


# (3) panel a on the heatmap rows, in the heatmap order, for the round-9 pair and (variant) the median pair
def report_rows9(case, ctrl, tag):
    out = []
    for _, h in HR.iterrows():
        l, f = h.layer, h.feature_id
        for role, smp in (("case", case), ("control", ctrl)):
            rr = L[(L["sample"] == smp) & (L.layer == l) & (L.feature_id == f)].iloc[0]
            band = SC[l].loc[SC[l]["sample"] == smp, "band"].iloc[0]
            g = glyph(l, f, None if rr.call5 in ("absent", "missing") else rr, band)
            out.append({"pair": tag, "role": role, "sample": smp, "layer": l, "block": LAYERS[l], "feature_id": f, "type": h.type,
                        "label_name": h.label_name, "ko_id": h.ko_id, "rank": int(h.row9), "pct": rr.percentile, "pct0": rr.pct0,
                        "call": rr.call5, "prev_band": rr.prev_band, "band": band, **g})
    return pd.DataFrame(out)


for tag, pk in (("rows9", "rows9"), ("rows9_medianpair", "devmedian")):
    r9 = report_rows9(PAIRS[pk][0], PAIRS[pk][1], tag)
    r9.to_csv(f"{OUT}/fig3_report_{tag}.csv", index=False)
    print(tag, "\n", r9[["role", "label_name", "pct", "call"]].to_string(index=False))

# (4) heatmap table on the round-9 rows (same cells as fig3_heat_paper.csv, restricted, with the round-9 calls)
h9 = L.merge(HR[["layer", "feature_id", "type", "label_name", "ko_id", "row9", "auroc"]], on=["layer", "feature_id"]).merge(meta[["sample", "group", "order"]], on="sample")
h9["block"] = h9.layer.map(LAYERS)
h9[["block", "layer", "feature_id", "type", "label_name", "ko_id", "row9", "auroc", "sample", "group", "order", "percentile", "call5", "prev_band"]].to_csv(f"{OUT}/fig3_heat9.csv", index=False)

# (5) missing at 0.975: per-sample counts over ALL scored features (every scored row) and over the figure's universe, the
#     counts under the earlier 0.70 rule for the change log, and the check that checkGM-FO does not depend on the rule
#     (recomputed from the package calls, which never count a missing row)
allm = []
for l in LAYERS:
    t = SC[l].copy(); t["prev_band"] = CL.band_prevalence(t, BL, l)
    t["miss975"] = CL.is_missing(t.call, t.prev_band); t["miss070"] = t.call == "expected_but_missing"
    g = t.groupby("sample")
    allm.append(pd.DataFrame({"layer": l, "n_missing975_all": g.miss975.sum(), "n_missing070_all": g.miss070.sum(),
                              "n_called_all": g.call.apply(lambda c: c.isin(["low", "high", "within"]).sum()) + g.miss975.sum(),
                              "fo_recomputed": g.call.apply(lambda c: c.isin(["low", "high"]).sum() / c.isin(["low", "high", "within"]).sum())}).reset_index())
allm = pd.concat(allm)
mu = L.groupby(["sample", "layer"]).agg(n_missing975_univ=("call5", lambda c: (c == "missing").sum()), n_missing070_univ=("missing070", "sum")).reset_index()
MS = allm.merge(mu, on=["sample", "layer"]).merge(meta[["sample", "group"]], on="sample")
fo_tax = sm.set_index(["analysis_id", "layer"]).frac_outside_raw
MS["fo_package"] = [fo_tax.get((s_, l_), np.nan) for s_, l_ in zip(MS["sample"], MS.layer)]
assert FO_MISSING or np.allclose(MS.fo_recomputed, MS.fo_package, equal_nan=True), "checkGM-FO must not depend on the missing rule"
MS.to_csv(f"{OUT}/fig3_missing.csv", index=False)
print("missing per sample, median:\n", MS.groupby(["layer", "group"])[["n_missing975_all", "n_missing070_all", "n_missing975_univ", "n_missing070_univ", "n_called_all"]].median())

meta_y = meta0.set_index("sample").loc[meta0_order]           # the sample order of y (AUROC block above)
num9 = {"pair9_case": ca9["sample"], "pair9_control": co9["sample"], "pair9_case_wi": -ca9.dev_score, "pair9_control_wi": -co9.dev_score,
        "pair9_case_fo_genus": ca9.frac_outside_genus, "pair9_control_fo_genus": co9.frac_outside_genus,
        "med_wi_case": -meta[meta.group == "case"].dev_score.median(), "med_wi_control": -meta[meta.group == "control"].dev_score.median(),
        "auroc_wi_cases_vs_controls": roc_auc_score(1 - y.to_numpy(), -meta_y.dev_score.to_numpy()),
        "auroc_fo_genus_cases_vs_controls": AUROC["fraction outside (genera)"]}
pd.Series(num9).to_csv(f"{OUT}/fig3_numbers9.csv", header=["value"])
print(pd.Series(num9).to_string())

# (6) per-sample call shares over ALL scored features of a layer (the package's denominator, as Fig. 1c section 2):
#     called = missing + below + within + above (not-assessable rows and absent features excluded); used by panel a's call bars
ca_rows = []
for l in LAYERS:
    t = SC[l][SC[l]["sample"].isin(S)].copy(); t["prev_band"] = CL.band_prevalence(t, BL, l)
    t["c6"] = pd.Series(CL.reclassify(t.call, t.prev_band), index=t.index).map({"expected_but_missing": "missing", "low": "below", "within": "within", "high": "above"})
    t = t.dropna(subset=["c6"])
    c = t.groupby(["sample", "c6"]).size().unstack(fill_value=0).reindex(columns=C6[:-1], fill_value=0)
    n = c.sum(axis=1)
    ca_rows.append(c.div(n, axis=0).stack().rename("share_called").reset_index().rename(columns={"c6": "call"})
                   .merge(n.rename("n_called").reset_index(), on="sample").assign(layer=l, block=LAYERS[l]))
CA = pd.concat(ca_rows).merge(meta[["sample", "group"]], on="sample")
CA.to_csv(f"{OUT}/fig3_calls_all.csv", index=False)
print("call shares over all scored features (median by group):\n", CA.groupby(["block", "group", "call"]).share_called.median().unstack().round(3))
