"""Supplementary Fig. 2: every candidate feature of the C. difficile cohort (PRJEB26165), cases vs controls, as a volcano.

Candidates are the pool the Fig. 3 rows are drawn from (scripts/viz2/prep.py): bacterial families carried by >= 50 % of the
reference adults (study-weighted prevalence), and KEGG orthologs with a KEGG name, not "uncharacterized", carried by
>= 90 % in some depth band (both from refs/gut-assembly-adult-global-v0.8-lenient). Samples are the 56 cases and 14
controls, each scored against the baseline rebuilt without the study (work/s8/scores). Per feature and sample, the
percentile; undetected (no row, missing, or a gene below the copy-number floor) = 0th percentile, as for checkGM-WI and the
Fig. 3 heatmap. Shift = cases' median minus controls' median percentile; p = two-sided Mann-Whitney U; q =
Benjamini-Hochberg within layer. Writes figures/final/data/figS2_volcano.csv.
"""
import os, gzip
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
P = (os.environ.get("CHECKGM_PROJECT") or "/home/classes/bios/270/khoa/meta2/project").rstrip("/")
B = f"{P}/refs/gut-assembly-adult-global-v0.8-lenient"
sc = pd.read_parquet(f"{P}/work/s8/scores/PRJEB26165.parquet", columns=["analysis_id", "layer", "feature_id", "percentile"])
inv = pd.read_parquet(f"{P}/work/s0/inventory.parquet", columns=["analysis_id", "cur_Health_status_group", "is_primary_analysis"]).set_index("analysis_id")
grp = inv.cur_Health_status_group.map({"Diseased": "case", "Healthy": "control", "Control": "control"})
smp = [s for s in sc.analysis_id.unique() if bool(inv.is_primary_analysis.get(s, False)) and isinstance(grp.get(s), str)]
g = pd.Series({s: grp[s] for s in smp}); assert (g == "case").sum() == 56 and (g == "control").sum() == 14, g.value_counts()
dom = pd.read_parquet(f"{P}/resources/backbone/ncbi_taxonomy.parquet", columns=["taxid", "domain_taxid", "name"])
bact = set(dom.query("domain_taxid == 2").taxid.astype(str)); NAME = dict(zip(dom.taxid.astype(str), dom.name))
KNAME = {}
with gzip.open(f"{P}/staging/cmd3_humann/mapping/map_ko_name.txt.gz", "rt") as fh:
    for line in fh:
        q = line.rstrip("\n").split("\t"); KNAME[q[0]] = q[1] if len(q) > 1 else q[0]
# both taxonomy layers are written: Fig. 3 and this figure draw genera, while the papers' own figures still
# pick their C. difficile rows from the family layer of this same file
CAND = {}
for _lay in ("taxonomy_genus", "taxonomy_family"):
    _r = pd.read_parquet(f"{B}/features/{_lay}.parquet").set_index("feature_id")
    CAND[_lay] = set(_r.index[_r.prevalence_weighted >= 0.5].astype(str)) & bact
rk = pd.read_parquet(f"{B}/features/ko_eggnog.parquet").set_index("feature_id")
pvk = rk[[c for c in rk.columns if c.startswith("prevalence_band_")]].max(axis=1)
cand_k = {f for f in pvk.index[pvk >= 0.9].astype(str) if KNAME.get(f) and "uncharacterized" not in KNAME[f].lower()}
shown = pd.read_csv(f"{P}/figures/final/data/fig3_rows9.csv", dtype={"feature_id": str})
out = []
for layer, cand in (("taxonomy_genus", CAND["taxonomy_genus"]), ("taxonomy_family", CAND["taxonomy_family"]), ("ko_eggnog", cand_k)):
    t = sc[(sc.layer == layer) & sc.analysis_id.isin(smp)].copy(); t["feature_id"] = t.feature_id.astype(str)
    feats = sorted(cand & set(t.feature_id))
    X = t[t.feature_id.isin(feats)].pivot_table(index="analysis_id", columns="feature_id", values="percentile", aggfunc="first") \
          .reindex(index=smp, columns=feats).fillna(0.0)
    ca, co = X[g[X.index] == "case"], X[g[X.index] == "control"]
    shift = ca.median() - co.median()
    p = np.array([mannwhitneyu(ca[f], co[f], alternative="two-sided").pvalue if (X[f].nunique() > 1) else 1.0 for f in feats])
    q = multipletests(p, method="fdr_bh")[1]
    sh = set(shown.loc[shown.layer == layer, "feature_id"])
    for f, s_, p_, q_ in zip(feats, shift.values, p, q):
        out.append(dict(layer=layer, feature_id=f, name=NAME.get(f, f) if layer.startswith("taxonomy") else KNAME[f].split(" [EC:")[0],
                        shift=s_, p=p_, q=q_, in_fig3=f in sh, det_case=float((ca[f] > 0).mean()), det_control=float((co[f] > 0).mean())))
O = pd.DataFrame(out); O.to_csv(f"{P}/figures/final/data/figS2_volcano.csv", index=False)
for l, d in O.groupby("layer"):
    sig = d[(d["q"] <= 0.05) & (d["shift"].abs() >= 10)]
    print(l, "features", len(d), "| q<=0.05 & |shift|>=10:", len(sig), "(lower in cases", int((sig["shift"] < 0).sum()), ")",
          "| Fig 3 rows found", int(d.in_fig3.sum()))
    print(d[d.in_fig3][["name", "shift", "q"]].round(4).to_string(index=False))
