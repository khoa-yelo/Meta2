#!/usr/bin/env python3
"""Side-by-side of every headline number of the final figure set: shipped (figures/final/data) vs no-Hadza
(figures/final_nohadza/data). Printed, not written."""
import json, os
import numpy as np, pandas as pd
P = "/home/classes/bios/270/khoa/meta2/project"
OLD, NEW = f"{P}/figures/final/data", f"{P}/figures/final_nohadza/data"
pd.set_option("display.width", 200, "display.max_columns", 50, "display.max_rows", 400)


def both(f, **kw):
    a = pd.read_csv(f"{OLD}/{f}", **kw) if os.path.exists(f"{OLD}/{f}") else None
    b = pd.read_csv(f"{NEW}/{f}", **kw) if os.path.exists(f"{NEW}/{f}") else None
    return a, b


def sbs(a, b, name):
    print(f"\n===== {name}")
    if a is None or b is None:
        print("  missing:", "old" if a is None else "", "new" if b is None else ""); return
    j = pd.concat([a.rename("shipped"), b.rename("no_Hadza")], axis=1)
    j["delta"] = j.no_Hadza - j.shipped
    print(j.round(4).to_string())


# ---------------- Fig 5a deviation score, 5b fraction outside
a, b = both("fig5_score.csv")
sbs(a.groupby("group").score.median(), b.groupby("group").score.median(), "Fig 5a deviation-score median by group")
sbs(a.groupby("group").size(), b.groupby("group").size(), "Fig 5 group sizes")
a, b = both("fig5_frac.csv")
sbs(a.groupby(["layer", "group"]).frac_outside_raw.median() * 100,
    b.groupby(["layer", "group"]).frac_outside_raw.median() * 100, "Fig 5b fraction-outside median %, layer x group")
sbs(a.groupby(["layer", "group"]).n_assessed.median(), b.groupby(["layer", "group"]).n_assessed.median(),
    "Fig 5b features assessed (median), layer x group")

# ---------------- Fig 5c/5d call shares
a, b = both("fig5_calls.csv", dtype={"feature_id": str})
for blk in ["genera", "gene families"]:
    for call in ["above", "below", "missing", "within", "absent"]:
        x = a[(a.block == blk) & (a.group == "Hadza")].set_index("name")[call]
        y = b[(b.block == blk) & (b.group == "Hadza")].set_index("name")[call]
        k = sorted(set(x.index) | set(y.index))
        j = pd.DataFrame({"shipped": x.reindex(k), "no_Hadza": y.reindex(k)})
        j["delta"] = j.no_Hadza - j.shipped
        if call in ("above", "below"):
            print(f"\n===== Fig 5{'c' if blk=='genera' else 'd'} {blk}: Hadza share {call}")
            print((j * 100).round(1).to_string())
a, b = both("fig5_rank.csv", dtype={"feature_id": str})
for blk in ["genera", "gene families"]:
    print(f"\n===== Fig 5 rows drawn ({blk}) — shipped vs no-Hadza top of the ranking")
    print("shipped :", list(a[a.block == blk].sort_values("rank").head(14).name))
    print("noHadza :", list(b[b.block == blk].sort_values("rank").head(14).name))
    print("n_eligible", int(a[a.block == blk].n_eligible.iloc[0]), "->", int(b[b.block == blk].n_eligible.iloc[0]))

# ---------------- Fig 5 range glyph genera
a, b = both("fig5_range.csv", dtype={"feature_id": str})
for d, lab in [(a, "shipped"), (b, "no_Hadza")]:
    t = d.groupby(["name", "group"]).call.value_counts(normalize=True).unstack(fill_value=0)
    print(f"\n----- fig5_range call shares ({lab})"); print((t * 100).round(1).to_string())

# ---------------- Fig 3c
a, b = both("fig3_samples.csv")
for col in ["dev_score", "frac_outside_genus"]:
    if a is not None and col in a.columns:
        sbs(a.groupby("group")[col].median(), b.groupby("group")[col].median(), f"Fig 3c {col} median by group")
a, b = both("fig3_numbers.csv")
sbs(a, b, "Fig 3 numbers") if a is not None and a.shape[1] == 1 else print("\n===== Fig 3 numbers\nshipped:\n", a, "\nno_Hadza:\n", b)

# ---------------- Fig 2
a, b = both("fig2_pooled_auroc.csv")
print("\n===== Fig 2 pooled AUROC\nshipped:\n", a.round(4).to_string(), "\nno_Hadza:\n", b.round(4).to_string())
a, b = both("fig2_perstudy_auroc.csv")
print("\n===== Fig 2 per-study AUROC means (assembly)")
x = a[a.pipeline == "assembly"].groupby("method").auroc.mean(); y = b[b.pipeline == "assembly"].groupby("method").auroc.mean()
sbs(x, y, "assembly per-study mean AUROC")
print("\n----- per study, deviation score")
x = a[(a.pipeline == "assembly") & (a.method == "deviation score")].set_index("study").auroc
y = b[(b.pipeline == "assembly") & (b.method == "deviation score")].set_index("study").auroc
sbs(x, y, "deviation score AUROC per study")
x = a[(a.pipeline == "assembly") & (a.method == "fraction outside")].set_index("study").auroc
y = b[(b.pipeline == "assembly") & (b.method == "fraction outside")].set_index("study").auroc
sbs(x, y, "fraction outside AUROC per study")

# ---------------- calibration per layer
a, b = both("figS1_calibration.csv")
x = a.groupby(["pl", "layer_id", "kind"]).frac.median() * 100
y = b.groupby(["pl", "layer_id", "kind"]).frac.median() * 100
sbs(x, y, "Fig S1a calibration: median per-study fraction outside (%)")
a, b = both("figS1_layers.csv")
cols = ["features_stored", "features_with_range", "features_missing_callable", "assessed_per_sample_median",
        "heldout_fo_median", "loso_fo_median", "heldout_fo_s12", "loso_fo_s12", "fo_auroc_mean"]
for c in cols:
    x = a.set_index(["pipeline", "layer_id"])[c]; y = b.set_index(["pipeline", "layer_id"])[c]
    sbs(x, y, f"tab_layers {c}")

# ---------------- model
mo = json.load(open(f"{P}/results/s8/health_score_A_model.json"))
mn = json.load(open(f"{P}/results_nohadza/s8/health_score_A_model.json"))
print("\n===== assembly checkGM-WI model")
for k in ["C", "n_candidate_features", "intercept", "thin_features"]:
    print(f"  {k:26s} {mo[k]} -> {mn[k]}")
print(f"  {'n_nonzero_features':26s} {len(mo['features'])} -> {len(mn['features'])}")
print("  features_present_in_training", mo["features_present_in_training"], "->", mn["features_present_in_training"])
ao = pd.read_csv(f"{P}/results/s8/loso_auroc_l1.tsv", sep="\t")
an = pd.read_csv(f"{P}/results_nohadza/s8/loso_auroc_l1.tsv", sep="\t")
for fs in ["reference_relative", "reference_relative_taxonomy_only", "reference_relative_genes_only", "raw_clr", "alpha_diversity", "health_index"]:
    o = ao[ao.feature_set == fs]; n = an[an.feature_set == fs]
    print(f"\n----- {fs}")
    j = pd.DataFrame({"shipped": o.set_index("study").auroc_loso, "no_Hadza": n.set_index("study").auroc_loso})
    j["delta"] = j.no_Hadza - j.shipped
    print(j.round(4).to_string())
    print("  macro mean %.4f -> %.4f" % (o[o.study != "POOLED"].auroc_loso.mean(), n[n.study != "POOLED"].auroc_loso.mean()))
