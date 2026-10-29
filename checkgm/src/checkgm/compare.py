"""checkgm.compare — compare two groups of assessed samples feature by feature, on the reference percentile scale.

`checkgm assess` places every sample on the percentile scale of one reference population. Two groups of samples placed
against the same baseline (older against younger adults, treated against untreated) can then be compared feature by
feature in units every reader shares: percentile points of the reference. This is the analysis behind the "compare"
panels of the paper's ageing figure (Fig. 4e-f), done there by scripts/viz_final/prep_fig4.py.

Per layer:
  * Features: those the reference carries in at least `min_prevalence` of its samples (features/<layer>.parquet,
    prevalence_weighted; default 0.3). Rarer features are mostly undetected in both groups and would add tests without
    information.
  * Samples: those of the sample sheet that the assessment placed on the layer (a row in summaries.tsv for that layer).
    A sample profiled without, say, HUMAnN tables has no function layers and is left out of them rather than counted as
    carrying nothing.
  * Value: the sample's percentile; a feature without a percentile (not detected, expected but missing, detected but
    not assessable) enters at the 0th percentile, healthscore.ABSENT, the convention the health score was fitted with.
    Every sample therefore counts, and a change in how often a feature is carried shows up as a shift. The detection
    rates and the shift among detected samples only are reported beside it so that a presence-driven result can be told
    from an abundance-driven one.
  * Strata (optional, e.g. study or batch): only strata with at least `min_n` samples in each group are used. The shift
    within a stratum is the median percentile of group B minus that of group A (points); the effect is the median of the
    per-stratum shifts. The test is the stratified Wilcoxon-Mann-Whitney test of van Elteren (1960): per stratum the
    rank sum of group B minus its expectation, weighted 1 / (N_s + 1), mid-ranks with tie-corrected variance, normal
    approximation, two-sided. Without a stratum it is the two-sided Mann-Whitney test (scipy, asymptotic). Benjamini-
    Hochberg q-values are computed within each layer.
  * Detected-only shift: the same median-of-stratum-shifts over the samples that carry a percentile for the feature,
    in strata with at least `min_detected` such samples in each group (n_strata_detected; default 20, the
    convention of the paper's s19 age signature).

Nothing here changes how a sample is assessed; it only reads the two tables `assess` writes (scores.parquet,
summaries.tsv), through healthscore._read_assessment, so it reads exactly what assess wrote.
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, norm, rankdata

from checkgm.healthscore import ABSENT, _read_assessment
from checkgm.score import bh

MIN_PREVALENCE = 0.3   # share of the reference carrying a feature for it to be compared
MIN_N = 5              # samples per group per stratum for the stratum to be used
MIN_DETECTED = 20      # detected samples per group per stratum for the detected-only shift (s19 convention)
NO_STRATUM = "all"     # the single stratum's label when the sheet has no stratum column

FEATURE_COLUMNS = ["layer", "feature_id", "name", "prevalence_ref", "group_a", "group_b", "n_a", "n_b", "n_strata",
                   "median_shift", "mean_shift", "n_strata_up", "n_strata_down", "n_strata_agree", "stratum_shifts",
                   "test", "z", "p", "q", "direction", "detected_a", "detected_b", "detected_shift",
                   "n_strata_detected"]
STRATUM_COLUMNS = ["layer", "feature_id", "stratum", "n_a", "n_b", "median_a", "median_b", "shift", "auroc_b", "p_mw",
                   "detected_a", "detected_b", "detected_shift"]


# --------------------------------------------------------------------------------------------- inputs

def read_assessments(dirs) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(scores, summaries) of one or more directories `checkgm assess` wrote, concatenated.

    Several directories are accepted because a cohort is often assessed in batches. A sample placed in more than one of
    them is refused: which of its two placements to compare would be a guess."""
    if isinstance(dirs, (str, os.PathLike)):
        dirs = [dirs]
    sc, sm = [], []
    for d in dirs:
        s, m = _read_assessment(str(d))
        sc.append(s); sm.append(m.assign(_dir=str(d)))
    scores = pd.concat(sc, ignore_index=True)
    summaries = pd.concat(sm, ignore_index=True)
    summaries["analysis_id"] = summaries["analysis_id"].astype(str)
    dup = summaries.drop_duplicates(["analysis_id", "_dir"]).groupby("analysis_id")["_dir"].nunique()
    dup = dup[dup > 1]
    if len(dup):
        raise ValueError(f"{len(dup)} sample(s) were placed in more than one of the assessed directories "
                         f"({', '.join(dup.index[:3])}{' ...' if len(dup) > 3 else ''}); give each sample once")
    return scores, summaries.drop(columns="_dir")


def bundle_ids(summaries: pd.DataFrame) -> list[str]:
    """The baseline ids stamped in summaries.tsv (empty when the column is absent)."""
    if "bundle_id" not in summaries.columns:
        return []
    return sorted({str(b) for b in summaries["bundle_id"].dropna().unique()})


def read_sheet(path: str, sample_col: str = "sample", group_col: str = "group", stratum_col: str | None = None) -> pd.DataFrame:
    """A sample sheet (TSV, or CSV for a .csv file) as columns analysis_id, group, stratum, all strings.

    Without a stratum column every sample is in one stratum, NO_STRATUM."""
    if not os.path.isfile(path):
        raise FileNotFoundError(f"sample sheet not found: {path}")
    t = pd.read_csv(path, sep="," if path.lower().endswith(".csv") else "\t", dtype=str)
    need = [c for c in (sample_col, group_col, stratum_col) if c]
    miss = [c for c in need if c not in t.columns]
    if miss:
        raise ValueError(f"sample sheet {path} has no column {', '.join(miss)} (it has {', '.join(map(str, t.columns))}); "
                         f"name the columns with --sample-col, --group-col and --stratum-col")
    out = pd.DataFrame({"analysis_id": t[sample_col], "group": t[group_col],
                        "stratum": t[stratum_col] if stratum_col else NO_STRATUM})
    bad = out[["analysis_id", "group", "stratum"]].isna().any(axis=1)
    if bad.any():
        raise ValueError(f"sample sheet {path} has {int(bad.sum())} row(s) with an empty sample, group or stratum")
    if out["analysis_id"].duplicated().any():
        d = out.loc[out["analysis_id"].duplicated(), "analysis_id"].iloc[0]
        raise ValueError(f"sample sheet {path} lists sample '{d}' more than once")
    return out


# --------------------------------------------------------------------------------------------- statistics

def _tie_term(x: np.ndarray) -> float:
    _, t = np.unique(x, return_counts=True)
    return float((t ** 3 - t).sum())


def van_elteren(x: np.ndarray, is_b: np.ndarray, stratum: np.ndarray) -> tuple[float, float]:
    """Stratified Wilcoxon-Mann-Whitney test (van Elteren 1960): (z, two-sided p), group B tested (z > 0: B higher).

    Per stratum s with m samples of B and n of A (N = m + n): T_s = rank sum of B (mid-ranks) - m (N + 1) / 2, with
    tie-corrected variance m n / 12 ((N + 1) - sum(t^3 - t) / (N (N - 1))). Both are weighted 1 / (N + 1), so
    z = sum T_s / (N_s + 1) / sqrt(sum Var_s / (N_s + 1)^2). A stratum without variation contributes nothing."""
    x = np.asarray(x, dtype=float); is_b = np.asarray(is_b, dtype=bool); stratum = np.asarray(stratum)
    T = V = 0.0
    for s in pd.unique(stratum):
        k = stratum == s
        xs, o = x[k], is_b[k]
        m, n = int(o.sum()), int((~o).sum()); N = m + n
        if m == 0 or n == 0 or N < 2:
            continue
        r = rankdata(xs)
        var = m * n / 12.0 * ((N + 1) - _tie_term(xs) / (N * (N - 1)))
        T += (r[o].sum() - m * (N + 1) / 2.0) / (N + 1)
        V += var / (N + 1) ** 2
    if V <= 0:
        return 0.0, 1.0
    z = T / np.sqrt(V)
    return float(z), float(2 * norm.sf(abs(z)))


def _mann_whitney(b: np.ndarray, a: np.ndarray) -> tuple[float, float]:
    """(AUROC of B over A, two-sided p) of a Mann-Whitney test; p = 1 when every value is the same."""
    if len(b) == 0 or len(a) == 0:
        return np.nan, np.nan
    if np.ptp(np.concatenate([a, b])) == 0:
        return 0.5, 1.0
    u = mannwhitneyu(b, a, alternative="two-sided", method="asymptotic")
    return float(u.statistic / (len(a) * len(b))), float(u.pvalue)


def _med(v: np.ndarray) -> float:
    return float(np.median(v)) if len(v) else np.nan


# --------------------------------------------------------------------------------------------- the comparison

def compare(scores: pd.DataFrame, summaries: pd.DataFrame, sheet: pd.DataFrame, group_a: str, group_b: str,
            reference: dict, names: dict | None = None, layers=None, min_prevalence: float = MIN_PREVALENCE,
            min_n: int = MIN_N, min_detected: int = MIN_DETECTED, log=print) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compare group B with group A feature by feature: (one row per feature, one row per feature x stratum).

    scores, summaries: the tables `checkgm assess` writes (read_assessments). sheet: analysis_id, group, stratum
    (read_sheet). reference: {layer: the bundle's features/<layer>.parquet table, indexed by feature_id or with a
    feature_id column}, from which prevalence_weighted selects the features. names: optional {(layer, feature_id): name}.
    Columns are FEATURE_COLUMNS and STRATUM_COLUMNS; the feature table is sorted by layer and p."""
    group_a, group_b = str(group_a), str(group_b)
    if group_a == group_b:
        raise ValueError(f"the two groups must differ (both are '{group_a}')")
    names = names or {}
    sheet = sheet.copy(); sheet["analysis_id"] = sheet["analysis_id"].astype(str); sheet["group"] = sheet["group"].astype(str)
    have = set(sheet["group"])
    for g in (group_a, group_b):
        if g not in have:
            raise ValueError(f"group '{g}' is not in the sample sheet's group column (it holds {', '.join(sorted(have))})")
    sheet = sheet[sheet["group"].isin([group_a, group_b])]
    one_stratum = sheet["stratum"].nunique() == 1

    sm = summaries[["analysis_id", "layer"]].astype(str)
    placed = set(sm["analysis_id"])
    unplaced = sheet.loc[~sheet["analysis_id"].isin(placed), "analysis_id"]
    if len(unplaced) == len(sheet):
        raise ValueError(f"none of the sample sheet's {len(sheet)} sample(s) in groups '{group_a}' and '{group_b}' was placed "
                         f"in the assessment (e.g. '{sheet['analysis_id'].iloc[0]}'); the sheet's sample column must hold "
                         f"the analysis_id values of summaries.tsv")
    if len(unplaced):
        log(f"note: {len(unplaced)} sample(s) of the sheet were not placed in the assessment and are left out "
            f"({', '.join(unplaced.head(3))}{' ...' if len(unplaced) > 3 else ''})")

    all_layers = list(pd.unique(sm["layer"]))
    layers = all_layers if not layers else list(layers)
    sc = scores[scores["layer"].astype(str).isin(layers)][["analysis_id", "layer", "feature_id", "percentile"]].copy()
    sc["analysis_id"] = sc["analysis_id"].astype(str); sc["layer"] = sc["layer"].astype(str); sc["feature_id"] = sc["feature_id"].astype(str)

    frows, srows = [], []
    for layer in layers:
        if layer not in all_layers:
            raise ValueError(f"layer '{layer}' was not scored in the assessment (it holds {', '.join(all_layers)})")
        if layer not in reference:
            log(f"note: {layer}: the baseline has no feature table for this layer; skipped")
            continue
        ref = reference[layer]
        ref = ref if "feature_id" not in ref.columns else ref.set_index("feature_id")
        ref = ref.copy(); ref.index = ref.index.astype(str)
        elig = ref.index[ref["prevalence_weighted"].to_numpy() >= min_prevalence]
        M = sheet[sheet["analysis_id"].isin(set(sm.loc[sm["layer"] == layer, "analysis_id"]))]
        cnt = M.groupby(["stratum", "group"]).size().unstack(fill_value=0).reindex(columns=[group_a, group_b], fill_value=0)
        keep = cnt.index[(cnt[group_a] >= min_n) & (cnt[group_b] >= min_n)]
        dropped = [s for s in cnt.index if s not in set(keep)]
        if dropped:
            log(f"note: {layer}: {len(dropped)} stratum/strata with fewer than {min_n} samples in a group left out "
                f"({', '.join(map(str, dropped[:3]))}{' ...' if len(dropped) > 3 else ''})")
        M = M[M["stratum"].isin(set(keep))]
        if not len(M) or not len(elig):
            log(f"note: {layer}: nothing to compare ({len(M)} usable samples, {len(elig)} features with reference "
                f"prevalence >= {min_prevalence:g}); skipped")
            continue
        X = sc[(sc["layer"] == layer) & sc["analysis_id"].isin(set(M["analysis_id"])) & sc["feature_id"].isin(set(elig))]
        W = (X.groupby(["analysis_id", "feature_id"], sort=False)["percentile"].first().unstack()
             .reindex(index=M["analysis_id"].to_numpy(), columns=elig))
        det_all = W.notna().to_numpy()
        V_all = W.fillna(ABSENT).to_numpy(dtype=float)    # undetected -> the 0th percentile, as the health score
        is_b = (M["group"] == group_b).to_numpy(); st = M["stratum"].to_numpy()
        strata = sorted(pd.unique(st), key=str)
        kidx = {s: st == s for s in strata}
        log(f"{layer}: {len(elig)} features (reference prevalence >= {min_prevalence:g}), {len(M)} samples "
            f"({int((~is_b).sum())} {group_a}, {int(is_b.sum())} {group_b}) in {len(strata)} "
            f"{'stratum' if len(strata) == 1 else 'strata'}")
        for j, fid in enumerate(elig):
            x = V_all[:, j]; det = det_all[:, j]
            shifts, dshifts = [], []
            for s in strata:
                k = kidx[s]
                b, a = x[k & is_b], x[k & ~is_b]
                db, da = x[k & is_b & det], x[k & ~is_b & det]
                sh = _med(b) - _med(a)
                dsh = _med(db) - _med(da) if len(db) >= min_detected and len(da) >= min_detected else np.nan
                auc, pmw = _mann_whitney(b, a)
                shifts.append(sh); dshifts.append(dsh)
                srows.append({"layer": layer, "feature_id": fid, "stratum": s, "n_a": len(a), "n_b": len(b),
                              "median_a": _med(a), "median_b": _med(b), "shift": sh, "auroc_b": auc, "p_mw": pmw,
                              "detected_a": float(det[k & ~is_b].mean()), "detected_b": float(det[k & is_b].mean()),
                              "detected_shift": dsh})
            shifts = np.array(shifts); dshifts = np.array(dshifts); ds = dshifts[~np.isnan(dshifts)]
            z, p = van_elteren(x, is_b, st)
            test = "van Elteren"
            if one_stratum:
                _, p = _mann_whitney(x[is_b], x[~is_b]); test = "Mann-Whitney"
            med = float(np.median(shifts))
            frows.append({"layer": layer, "feature_id": fid, "name": names.get((layer, fid), ""),
                          "prevalence_ref": float(ref.at[fid, "prevalence_weighted"]), "group_a": group_a, "group_b": group_b,
                          "n_a": int((~is_b).sum()), "n_b": int(is_b.sum()), "n_strata": len(strata),
                          "median_shift": med, "mean_shift": float(np.mean(shifts)),
                          "n_strata_up": int((shifts > 0).sum()), "n_strata_down": int((shifts < 0).sum()),
                          "n_strata_agree": int((np.sign(shifts) == np.sign(med)).sum()),
                          "stratum_shifts": ";".join(f"{s}:{v:+.2f}" for s, v in zip(strata, shifts)),
                          "test": test, "z": z, "p": p, "q": np.nan,
                          "direction": f"higher in {group_b}" if z > 0 else (f"lower in {group_b}" if z < 0 else "none"),
                          "detected_a": float(det[~is_b].mean()), "detected_b": float(det[is_b].mean()),
                          "detected_shift": float(np.median(ds)) if len(ds) else np.nan, "n_strata_detected": len(ds)})
    F = pd.DataFrame(frows, columns=FEATURE_COLUMNS)
    for _, idx in F.groupby("layer").groups.items():
        F.loc[idx, "q"] = bh(F.loc[idx, "p"].to_numpy(dtype=float))
    F["q"] = F["q"].astype(float)
    order = {l: i for i, l in enumerate(layers)}
    F = F.sort_values(["layer", "p"], key=lambda c: c.map(order) if c.name == "layer" else c, kind="stable").reset_index(drop=True)
    return F, pd.DataFrame(srows, columns=STRATUM_COLUMNS)


def write_table(t: pd.DataFrame, path: str) -> None:
    """Write a table as CSV for a .csv path, otherwise as TSV; the directory is created if needed."""
    d = os.path.dirname(os.path.abspath(path))
    os.makedirs(d, exist_ok=True)
    t.to_csv(path, sep="," if path.lower().endswith(".csv") else "\t", index=False)
