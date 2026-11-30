"""Presence/absence calls of the final figures, on the calibration of the range calls (decision of 2026-10-29).

The package (checkgm.score, MISSING_PREV = 0.975 from commit 7d1af6c) calls a feature
  missing                 when it is not detected although >= 97.5 % of the reference adults of the sample's depth band
                          carry it (prevalence_band_<band> of the bundle that scored the sample >= 0.975): absence then
                          falls in the same 2.5 % tail that bounds the reference range;
  absent, as in reference when it is not detected and carried by < 97.5 % (no call).
A detected feature is compared with its range (below / within / above). The figure-level "unexpected" call of round 9
is retired (scripts/viz_final/retired/unexpected.py).

The score tables under work/ were written by the package with the earlier 0.70 rule, so they carry an
expected_but_missing row for every undetected feature with band prevalence >= 0.70. The new missing set is a subset of
those rows: reclassify() keeps the rows with band prevalence >= 0.975 and turns the others into "absent". Nothing else in
the score tables depends on the rule: checkGM-FO = (low + high) / (low + high + within) never counts a missing row, and
checkGM-WI fills an undetected feature with the 0th percentile whatever its call.
"""
import os
import numpy as np, pandas as pd

MISSING_PREV = 0.975
P = (os.environ.get("CHECKGM_PROJECT") or "/home/classes/bios/270/khoa/meta2/project").rstrip("/")
BASE_A = f"{P}/refs/gut-assembly-adult-global-v0.8-lenient"
_PREV = {}


def bundle_A(loso=None):
    return BASE_A + (f"-loso-{loso}" if loso else "")


def prevalence(bundle, layer):
    """feature_id (str) -> prevalence_band_{low,medium,high} and prevalence_weighted of one bundle layer (cached)."""
    k = (bundle, layer)
    if k not in _PREV:
        r = pd.read_parquet(f"{bundle}/features/{layer}.parquet", columns=["feature_id", "prevalence_weighted", "prevalence_band_low",
                                                                           "prevalence_band_medium", "prevalence_band_high"])
        r["feature_id"] = r.feature_id.astype(str)
        _PREV[k] = r.set_index("feature_id")
    return _PREV[k]


def band_prevalence(df, bundle, layer):
    """reference prevalence in the row's own depth band (df: feature_id, band)."""
    pv = prevalence(bundle, layer)
    out = np.full(len(df), np.nan)
    for b in ("low", "medium", "high"):
        m = (df["band"] == b).to_numpy()
        if m.any():
            out[m] = pv[f"prevalence_band_{b}"].reindex(df.loc[m, "feature_id"].astype(str)).to_numpy()
    return out


def is_missing(call, prev_band):
    """missing under the 97.5 % rule: a package expected_but_missing row whose band prevalence is >= 0.975."""
    call = np.asarray(call); prev_band = np.asarray(prev_band, dtype=float)
    return (call == "expected_but_missing") & (prev_band >= MISSING_PREV)


def reclassify(call, prev_band, absent="absent"):
    """package calls with expected_but_missing re-decided at 0.975: kept where band prevalence >= 0.975, else `absent`."""
    call = np.asarray(call, dtype=object).copy(); prev_band = np.asarray(prev_band, dtype=float)
    call[(call == "expected_but_missing") & ~(prev_band >= MISSING_PREV)] = absent
    return call


def with_bundle_prevalence(t, bundle_of, layer):
    """t: sample, feature_id, band (+ call); bundle_of: sample -> bundle path. Adds prev_band from each sample's bundle."""
    t = t.copy(); t["feature_id"] = t.feature_id.astype(str); pv = np.full(len(t), np.nan)
    for b_, ix in t.groupby(t["sample"].map(bundle_of)).indices.items():
        pv[ix] = band_prevalence(t.iloc[ix], b_, layer)
    t["prev_band"] = pv
    return t


def n_missing(t):
    """per-sample count of missing under the 97.5 % rule (t: sample, call, prev_band)."""
    return t.assign(m=is_missing(t.call, t.prev_band)).groupby("sample").m.sum()


def assembly_bundle_of(meta):
    """sample -> scoring bundle for work/s12/A (pool studies: the bundle without their study; held-out: the base bundle)."""
    return {s: bundle_A(st) if r == "reference_pool" else BASE_A for s, st, r in zip(meta["sample"], meta["study"], meta["role"])}


# ------------------------------------------------------------------ the scoring bundle of every score table (for scripts/viz2)
def bundle_s8(study):
    """work/s8/scores/<study>.parquet: every sample of an assembly case/control study is scored against the bundle rebuilt
    without that study (s8 fold bundles; identical to refs/...-v0.8-lenient-loso-<study>)."""
    return bundle_A(study)


BASE_B = f"{P}/refs/gut-reads-adult-global-v0.2-lenient"


def reads_bundle_of(meta):
    """sample -> scoring bundle for work/s12/B, reproducing scripts/s12_oos_scores.py: a pool study and any study sharing
    specimens with pool studies are scored against the baseline rebuilt without those studies, all else against the base."""
    pool = set(meta.loc[meta.role == "reference_pool", "study"])
    D = pd.read_csv(f"{P}/work/s11/pipeB/cross_study_duplicates.tsv", sep="\t")
    dup = D[D.duplicate_study.isin(pool)].groupby("study").duplicate_study.agg(lambda s: set(s)).to_dict()
    out = {}
    for s, st in zip(meta["sample"], meta["study"]):
        ex = tuple(sorted(({st} if st in pool else set()) | dup.get(st, set())))
        out[s] = f"{BASE_B}-loso-" + "_".join(ex) if ex else BASE_B
    return out


def drop_absent(t, bundle_of, sample_col="sample"):
    """t: a score table (sample_col, layer, feature_id, band, call). Drops the expected_but_missing rows (written at 0.70)
    whose band prevalence in the scoring bundle is < 0.975: under the 0.975 rule the package writes no row for them."""
    m = (t["call"] == "expected_but_missing").to_numpy()
    if not m.any():
        return t
    e = t[m]
    keep = np.zeros(len(e), dtype=bool)
    for (layer, b_), ix in e.groupby([e["layer"], e[sample_col].map(bundle_of)]).indices.items():
        keep[ix] = band_prevalence(e.iloc[ix], b_, layer) >= MISSING_PREV
    drop = np.zeros(len(t), dtype=bool); drop[np.flatnonzero(m)[~keep]] = True
    return t[~drop]


def missing975_counts(t, bundle_of, sample_col="sample"):
    """(sample, layer) -> number of missing calls at 0.975, from a table holding at least the expected_but_missing rows."""
    e = drop_absent(t[t["call"] == "expected_but_missing"], bundle_of, sample_col)
    return e.groupby([sample_col, "layer"]).size()


def summaries975(summ, ebm_rows, bundle_of, sample_col="sample"):
    """summaries with n_missing recounted at 0.975 (ebm_rows: the expected_but_missing rows of the matching score table)."""
    c = missing975_counts(ebm_rows, bundle_of, sample_col)
    s = summ.copy()
    s["n_missing070"] = s["n_missing"]
    s["n_missing"] = [int(c.get((a, l), 0)) for a, l in zip(s[sample_col], s["layer"])]
    return s
