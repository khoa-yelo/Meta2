"""checkgm.compare and `checkgm compare`: two groups of assessed samples compared feature by feature.

The assessments are written by hand in the shape 'checkgm assess' writes (test_healthscore.write_assessment), with
percentiles chosen so that every expected number can be worked out on paper: the shift and its direction, the van
Elteren statistic (by hand, and against scipy's Mann-Whitney test for one stratum), the Benjamini-Hochberg q-values,
and an undetected feature entering at the 0th percentile."""
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from scipy.stats import mannwhitneyu, norm

from checkgm import compare as cmp
from test_checkgm import make_bundle
from test_healthscore import write_assessment

BID = "gut-reads-test-v0.2-lenient"


def ref_table(prev: dict) -> pd.DataFrame:
    return pd.DataFrame({"feature_id": list(prev), "prevalence_weighted": list(prev.values())}).set_index("feature_id")


def cohort(tmp_path, layer="taxonomy_genus"):
    """Two studies x 10 samples per group. Feature 816 is 20 points higher in B in both studies, 1678 is 10 points lower,
    and 239934 is present in 2 of 10 A and 8 of 10 B samples of each study, always at the 60th percentile."""
    rows, summ, sheet = [], [], []
    for st in ("S1", "S2"):
        for g in ("A", "B"):
            for i in range(10):
                sid = f"{st}_{g}{i}"
                base = 30.0 + i
                rows.append((sid, layer, "816", base + (20 if g == "B" else 0), "within"))
                rows.append((sid, layer, "1678", base + 40 - (10 if g == "B" else 0), "within"))
                if (g == "A" and i < 2) or (g == "B" and i < 8):
                    rows.append((sid, layer, "239934", 60.0, "within"))
                elif i % 2:   # half the absences as expected-but-missing rows, half as no row at all
                    rows.append((sid, layer, "239934", np.nan, "expected_but_missing"))
                summ.append((sid, layer, 0.05, 0, BID))
                sheet.append({"sample": sid, "group": g, "study": st})
    d = write_assessment(str(tmp_path / "assessed"), rows, summ)
    sh = tmp_path / "sheet.tsv"
    pd.DataFrame(sheet).to_csv(sh, sep="\t", index=False)
    return d, str(sh)


def run_core(tmp_path, prev=None, **kw):
    d, sh = cohort(tmp_path)
    scores, summaries = cmp.read_assessments(d)
    sheet = cmp.read_sheet(sh, stratum_col=kw.pop("stratum_col", "study"))
    prev = prev or {"816": 0.9, "1678": 0.9, "239934": 0.5}
    return cmp.compare(scores, summaries, sheet, "A", "B", {"taxonomy_genus": ref_table(prev)}, log=lambda *_: None, **kw)


# --------------------------------------------------------------------------------------------- effect and direction

def test_known_shift_and_direction(tmp_path):
    F, PS = run_core(tmp_path)
    f = F.set_index("feature_id")
    assert f.at["816", "median_shift"] == 20.0 and f.at["816", "mean_shift"] == 20.0
    assert f.at["816", "n_strata_up"] == 2 and f.at["816", "n_strata_agree"] == 2 and f.at["816", "z"] > 0
    assert f.at["816", "direction"] == "higher in B" and f.at["816", "stratum_shifts"] == "S1:+20.00;S2:+20.00"
    assert f.at["1678", "median_shift"] == -10.0 and f.at["1678", "n_strata_down"] == 2
    assert f.at["1678", "direction"] == "lower in B" and f.at["1678", "z"] < 0
    assert (f["n_a"] == 20).all() and (f["n_b"] == 20).all() and (f["n_strata"] == 2).all()
    assert (f["test"] == "van Elteren").all()
    assert len(PS) == 6 and set(PS["stratum"]) == {"S1", "S2"}
    ps = PS.set_index(["feature_id", "stratum"])
    assert ps.at[("816", "S1"), "shift"] == 20.0 and ps.at[("816", "S1"), "auroc_b"] > 0.9


# --------------------------------------------------------------------------------------------- undetected -> 0

def test_undetected_enters_at_the_0th_percentile(tmp_path):
    """239934: A has 2 of 10 at 60 and 8 at 0 (median 0); B 8 of 10 at 60 (median 60). The shift is +60 because absence
    counts as the 0th percentile, whether the absence is an expected-but-missing row or no row at all; among detected
    samples the shift is 0, which is what flags the result as presence-driven."""
    F, PS = run_core(tmp_path, min_detected=2)
    f = F.set_index("feature_id").loc["239934"]
    assert f["median_shift"] == 60.0
    assert f["detected_a"] == pytest.approx(0.2) and f["detected_b"] == pytest.approx(0.8)
    assert f["detected_shift"] == 0.0 and f["n_strata_detected"] == 2
    ps = PS[PS.feature_id == "239934"].set_index("stratum")
    assert (ps["median_a"] == 0.0).all() and (ps["median_b"] == 60.0).all()
    # with min_detected above the 2 detected A samples per study (the default 20 included), the detected-only shift is
    # not computed, while the strata still count for everything else
    F5, _ = run_core(tmp_path / "x", min_detected=3)
    assert run_core(tmp_path / "z")[0].set_index("feature_id").loc["239934", "n_strata_detected"] == 0
    f5 = F5.set_index("feature_id").loc["239934"]
    assert np.isnan(f5["detected_shift"]) and f5["n_strata_detected"] == 0 and f5["median_shift"] == 60.0


def test_detection_shift_matches_a_hand_rank_test(tmp_path):
    """The undetected-as-0 values of 239934 within one study: A = 8 zeros + 2 x 60, B = 2 zeros + 8 x 60, so the
    single-stratum statistic must equal scipy's Mann-Whitney on exactly those numbers."""
    a = np.array([0.0] * 8 + [60.0] * 2); b = np.array([0.0] * 2 + [60.0] * 8)
    x = np.concatenate([a, b]); isb = np.r_[np.zeros(10, bool), np.ones(10, bool)]
    z, p = cmp.van_elteren(x, isb, np.zeros(20))
    u = mannwhitneyu(b, a, alternative="two-sided", method="asymptotic", use_continuity=False)
    assert p == pytest.approx(u.pvalue, rel=1e-12) and z > 0


# --------------------------------------------------------------------------------------------- the test

def test_van_elteren_by_hand():
    """Two strata, no ties. Stratum 1: A = 1, 2, 3; B = 4, 5, 6 -> B rank sum 15, expectation 10.5, variance
    3 * 3 * 7 / 12 = 5.25, weight 1/7. Stratum 2: A = 1, 3, 5, 7; B = 2, 4 -> B ranks 2 and 4, sum 6, expectation 7,
    variance 2 * 4 * 7 / 12, weight 1/7."""
    x = np.array([1, 2, 3, 4, 5, 6, 1, 3, 5, 7, 2, 4], dtype=float)
    isb = np.array([0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 1, 1], dtype=bool)
    st = np.array(["s1"] * 6 + ["s2"] * 6)
    T = (15 - 10.5) / 7 + (6 - 7) / 7
    V = 5.25 / 49 + (2 * 4 * 7 / 12) / 49
    z, p = cmp.van_elteren(x, isb, st)
    assert z == pytest.approx(T / np.sqrt(V), rel=1e-12)
    assert p == pytest.approx(2 * norm.sf(abs(T / np.sqrt(V))), rel=1e-12)


def test_van_elteren_one_stratum_is_mann_whitney_with_ties():
    rng = np.random.default_rng(1)
    a = rng.integers(0, 6, 25).astype(float); b = rng.integers(1, 7, 18).astype(float)   # many ties
    x = np.r_[a, b]; isb = np.r_[np.zeros(25, bool), np.ones(18, bool)]
    z, p = cmp.van_elteren(x, isb, np.zeros(len(x)))
    u = mannwhitneyu(b, a, alternative="two-sided", method="asymptotic", use_continuity=False)
    assert p == pytest.approx(u.pvalue, rel=1e-10)


def test_without_a_stratum_the_test_is_scipys_mann_whitney(tmp_path):
    F, _ = run_core(tmp_path, stratum_col=None)
    assert (F["test"] == "Mann-Whitney").all() and (F["n_strata"] == 1).all()
    d, sh = cohort(tmp_path / "y")
    scores, _ = cmp.read_assessments(d)
    w = scores[scores.feature_id == "816"].set_index("analysis_id").percentile
    a = w[[s for s in w.index if "_A" in s]].to_numpy(); b = w[[s for s in w.index if "_B" in s]].to_numpy()
    u = mannwhitneyu(b, a, alternative="two-sided", method="asymptotic")
    assert F.set_index("feature_id").at["816", "p"] == pytest.approx(u.pvalue, rel=1e-12)


def test_bh_within_each_layer(tmp_path):
    """q-values are Benjamini-Hochberg within a layer: by hand for one layer's p-values, and a second layer does not
    change the first's."""
    F, _ = run_core(tmp_path)
    p = F["p"].to_numpy(); n = len(p); o = np.argsort(p)
    q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    assert F["q"].to_numpy() == pytest.approx(np.minimum(q, 1))
    from checkgm.score import bh
    pp = np.array([0.01, 0.04, 0.03, 0.5])
    # sorted: 0.01*4/1 = 0.04, 0.03*4/2 = 0.06, 0.04*4/3 = 0.0533, 0.5; then the running minimum from the top
    assert bh(pp) == pytest.approx([0.04, 0.16 / 3, 0.16 / 3, 0.5])

    # a second layer with one feature: its q is its own p, and the first layer's q-values are unchanged
    d, sh = cohort(tmp_path / "two")
    scores, summaries = cmp.read_assessments(d)
    s2 = scores.copy(); s2["layer"] = "taxonomy_family"; m2 = summaries.copy(); m2["layer"] = "taxonomy_family"
    sheet = cmp.read_sheet(sh, stratum_col="study")
    ref = {"taxonomy_genus": ref_table({"816": 0.9, "1678": 0.9, "239934": 0.5}), "taxonomy_family": ref_table({"816": 0.9})}
    F2, _ = cmp.compare(pd.concat([scores, s2]), pd.concat([summaries, m2]), sheet, "A", "B", ref, log=lambda *_: None)
    g = F2[F2.layer == "taxonomy_genus"].set_index("feature_id"); f = F.set_index("feature_id")
    assert g["q"].to_numpy() == pytest.approx(f.loc[g.index, "q"].to_numpy())
    fam = F2[F2.layer == "taxonomy_family"]
    assert len(fam) == 1 and fam["q"].iloc[0] == pytest.approx(fam["p"].iloc[0])


# --------------------------------------------------------------------------------------------- what is compared

def test_reference_prevalence_selects_the_features(tmp_path):
    F, _ = run_core(tmp_path, prev={"816": 0.3, "1678": 0.29, "239934": 0.9})
    assert set(F.feature_id) == {"816", "239934"}
    F, _ = run_core(tmp_path / "x", prev={"816": 0.3, "1678": 0.29, "239934": 0.9}, min_prevalence=0.2)
    assert set(F.feature_id) == {"816", "1678", "239934"}


def test_small_strata_and_unplaced_samples_are_left_out(tmp_path):
    d, sh = cohort(tmp_path)
    scores, summaries = cmp.read_assessments(d)
    sheet = cmp.read_sheet(sh, stratum_col="study")
    # S2's B arm reduced to 3 placed samples; one sheet sample unknown to the assessment
    drop = [f"S2_B{i}" for i in range(3, 10)]
    summaries = summaries[~summaries.analysis_id.isin(drop)]
    sheet = pd.concat([sheet, pd.DataFrame([{"analysis_id": "ghost", "group": "A", "stratum": "S1"}])])
    msgs = []
    F, PS = cmp.compare(scores, summaries, sheet, "A", "B", {"taxonomy_genus": ref_table({"816": 0.9})}, log=msgs.append)
    assert set(PS.stratum) == {"S1"} and F["n_a"].iloc[0] == 10 and F["n_b"].iloc[0] == 10
    assert any(m.startswith("note: 8 sample(s) of the sheet were not placed") for m in msgs)   # 7 dropped + ghost
    assert any("fewer than 5" in m and "S2" in m for m in msgs)


def test_group_must_be_in_the_sheet(tmp_path):
    d, sh = cohort(tmp_path)
    scores, summaries = cmp.read_assessments(d)
    with pytest.raises(ValueError, match="group 'C'"):
        cmp.compare(scores, summaries, cmp.read_sheet(sh), "A", "C", {"taxonomy_genus": ref_table({"816": 0.9})})


# --------------------------------------------------------------------------------------------- the command

def run(args, env_root):
    e = dict(os.environ); e["CHECKGM_BUNDLES"] = env_root
    return subprocess.run([sys.executable, "-m", "checkgm.cli", *map(str, args)], capture_output=True, text=True, env=e)


def test_cli_compare_writes_the_table(tmp_path):
    root = str(tmp_path / "bundles"); make_bundle(root)
    d, sh = cohort(tmp_path)
    out = tmp_path / "res" / "compare.tsv"; per = tmp_path / "res" / "per_stratum.csv"
    # no --bundle: the bundle_id in summaries.tsv is looked up under $CHECKGM_BUNDLES
    r = run(["compare", "--assessed", d, "--samples", sh, "--groups", "A", "B", "--stratum-col", "study",
             "--out", out, "--per-stratum", per], root)
    assert r.returncode == 0, r.stderr
    F = pd.read_csv(out, sep="\t", dtype={"feature_id": str})
    assert list(F.columns) == cmp.FEATURE_COLUMNS
    # the test bundle's genus table carries all five genera at prevalence 0.9; 816 and 1678 are measured everywhere
    f = F.set_index("feature_id")
    assert f.at["816", "median_shift"] == 20.0 and f.at["816", "name"] == "genus816"
    assert f.at["1678", "median_shift"] == -10.0
    assert "taxonomy_genus: 5 features compared" in r.stdout
    assert list(pd.read_csv(per).columns) == cmp.STRATUM_COLUMNS
    # 239934 has 2 carriers per study in A: below the default --min-detected of 20, and enough at --min-detected 2
    assert f.at["239934", "n_strata_detected"] == 0 and np.isnan(f.at["239934", "detected_shift"])
    r = run(["compare", "--assessed", d, "--samples", sh, "--groups", "A", "B", "--stratum-col", "study",
             "--min-detected", "2", "--out", out], root)
    assert r.returncode == 0, r.stderr
    f = pd.read_csv(out, sep="\t", dtype={"feature_id": str}).set_index("feature_id")
    assert f.at["239934", "n_strata_detected"] == 2 and f.at["239934", "detected_shift"] == 0.0


def test_cli_compare_errors_are_one_line(tmp_path):
    root = str(tmp_path / "bundles"); make_bundle(root)
    d, sh = cohort(tmp_path)
    r = run(["compare", "--assessed", d, "--samples", sh, "--groups", "A", "Z", "--out", tmp_path / "o.tsv"], root)
    assert r.returncode == 1 and r.stderr.startswith("checkgm: group 'Z'") and len(r.stderr.strip().splitlines()) == 1
    r = run(["compare", "--assessed", d, "--samples", sh, "--groups", "A", "B", "--stratum-col", "batch",
             "--out", tmp_path / "o.tsv"], root)
    assert r.returncode == 1 and "has no column batch" in r.stderr
    r = run(["compare", "--assessed", tmp_path / "nowhere", "--samples", sh, "--groups", "A", "B", "--out", tmp_path / "o.tsv"], root)
    assert r.returncode == 1 and "assessed directory not found" in r.stderr
