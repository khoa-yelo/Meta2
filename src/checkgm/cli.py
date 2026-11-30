#!/usr/bin/env python3
"""checkgm command line.

  checkgm normalize --bundle B --query DIR [DIR ...] --out OUT          # assembly-based: query directories -> OUT/normalized/<sample>.parquet + qc.tsv
  checkgm import-mgnify --bundle B --analysis-dir DIR [...] --out OUT   # assembly-based: MGnify v5 analysis folders -> the same
  checkgm score --bundle B --normalized OUT [--calibration CAL] --out REPORT   # -> scores.parquet, summaries.tsv, rejections.tsv, report.md
  checkgm run-normalize --bundle B --query DIR [...] --out REPORT               # normalize + score in one go
  checkgm run-mgnify --bundle B --analysis-dir DIR [...] --out REPORT           # import + score in one go
  checkgm import-metaphlan --bundle B --input PROFILE [...] [--reads-tsv sample<TAB>reads] --out OUT   # read-based: MetaPhlAn output -> normalized
  checkgm run-metaphlan --bundle B --input PROFILE [...] --out REPORT           # import + score against a read-based baseline
        [--humann-genefamilies FILE ...] [--humann-pathabundance FILE ...]   # optional HUMAnN 3 tables -> function layers
  checkgm bundles                                                               # list the bundles found under $CHECKGM_BUNDLES
  checkgm compare --assessed DIR [...] --samples SHEET --groups A B [--stratum-col study] --out compare.tsv   # group B vs A, feature by feature

B is a bundle directory or a bundle id looked up under $CHECKGM_BUNDLES (colon-separated directories).
Sample id = sample.json sample_id, else the directory name.

User errors (missing file, wrong kind of bundle, unreadable input) are reported on stderr as one line starting with
"checkgm:" and the command exits 1. Scientific refusals (a sample that fails a normalization floor) are not errors: the
sample appears in rejections.tsv and the command exits 0.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import re
import sys
import time

import pandas as pd

from checkgm import REPO, __version__
from checkgm.normalize import Backbone, BundleSpec, normalize, normalize_mgnify_v5, read_query_dir
from checkgm.paths import (DEFAULT_ASSEMBLY_VERSION, DEFAULT_READS_VERSION, ENV_VAR, bundle_dirs, bundle_dirs_source,
                           legacy_env_note, list_bundles, resolve_bundle)
from checkgm.score import Bundle, score

LAYERS = ["taxonomy_family", "taxonomy_genus", "taxonomy_species", "ko_eggnog", "ko_kofam", "pfam", "module", "ko_humann", "pathway_humann"]
QC_FLOAT_FORMAT = "%.17g"   # 17 significant digits round-trip every double exactly, so import + score == run-* byte for byte

# which kind of baseline each subcommand needs (manifest.json profile_type); `score` infers it from the normalized directory
NEEDS_PROFILE_TYPE = {"normalize": "assembly", "run-normalize": "assembly", "import-mgnify": "assembly", "run-mgnify": "assembly",
                      "import-metaphlan": "reads", "run-metaphlan": "reads"}
PROFILE_TYPE_WORD = {"assembly": "assembly-based", "reads": "read-based"}
# how a normalized directory records which measurement it came from (sample_meta.json "pipeline")
PIPELINE_PROFILE_TYPE = {"metaphlan": "reads", "mgnify_v5_assembly": "assembly"}
CURRENT_SERIES = {"assembly": DEFAULT_ASSEMBLY_VERSION, "reads": DEFAULT_READS_VERSION}   # bundle series this release was validated with


# --------------------------------------------------------------------------------------------- checks

def warn(msg: str):
    """Print one diagnostic on stderr in the single form the docs promise, `checkgm: ...`.

    That prefix is the one recognition rule given to users and to scripts, so every notice goes through here; per-sample
    progress stays on stdout, where a reader redirecting a log expects it."""
    print(f"checkgm: {msg}", file=sys.stderr, flush=True)


def _load_json_object(p: str, what: str, remedy: str) -> dict:
    """A JSON object read from `p`, or ValueError naming the path.

    The bare text of a parse error ("Expecting property name ...", "Unterminated string starting at") tells a user whose
    archive was truncated nothing they can act on, and a file holding a list or a number parses without complaint only to
    fail later inside a comprehension, so both are turned here into one sentence that names the file and what to do."""
    try:
        m = json.load(open(p))
    except json.JSONDecodeError as e:
        raise ValueError(f"{what} is not readable JSON: {p} ({e.msg}: line {e.lineno}, column {e.colno}); {remedy}") from None
    if not isinstance(m, dict):
        raise ValueError(f"{what} is not a JSON object: {p}; {remedy}")
    return m


def _manifest(bundle: str) -> dict:
    """The bundle's manifest.json, reported with its path when it cannot be read (see _load_json_object)."""
    return _load_json_object(os.path.join(bundle, "manifest.json"), "bundle manifest",
                             "the bundle archive may be incomplete, check its sha256 against the one published with it")


def bundle_id_of(bundle: str) -> str:
    """The bundle's own id, falling back to its directory name for a manifest that omits the field.

    Every import step stamps this beside the pipeline name in sample_meta.json, so that `score` can say which bundle
    normalized the tables it is handed rather than assume it was the one now named."""
    return str(_manifest(bundle).get("bundle_id") or os.path.basename(os.path.normpath(bundle)))


def _sample_meta(out: str) -> dict:
    """OUT/sample_meta.json as {sample_id: metadata}, or {} when the directory has none.

    The guards are the manifest's: a half-copied directory and one whose sample_meta.json was written by hand are both
    common enough that the file is never trusted to be an object of objects."""
    p = os.path.join(out, "sample_meta.json")
    if not os.path.isfile(p):
        return {}
    return _load_json_object(p, "sample_meta.json", "it maps sample id -> metadata, so re-run the import step that wrote the directory")


def check_bundle_type(bundle: str, cmd: str, required: str | None = None) -> dict:
    """Read the bundle manifest and raise ValueError when its profile_type does not fit the subcommand.

    `required` overrides the table NEEDS_PROFILE_TYPE (used by `score`, which infers the needed type from the normalized
    data). Returns the manifest so callers do not read it twice. A command for which neither a caller nor the table
    names a type is an internal error rather than a command exempt from the check."""
    m = _manifest(bundle)
    need = required or NEEDS_PROFILE_TYPE.get(cmd)
    if not need:
        raise ValueError(f"no bundle profile_type is registered for '{cmd}' (internal error)")
    have = m.get("profile_type", "")
    warn_superseded(m)
    if have != need:
        art = {"assembly": "an", "reads": "a"}
        raise ValueError(f"bundle '{m.get('bundle_id', os.path.basename(bundle))}' is {art.get(have, 'a')} {PROFILE_TYPE_WORD.get(have, have)} baseline "
                         f"(profile_type '{have}'), but '{cmd}' needs {art[need]} {PROFILE_TYPE_WORD[need]} one "
                         f"({'gut-reads-*' if need == 'reads' else 'gut-assembly-*'}); run 'checkgm bundles' to see what is installed")
    return m


def bundle_series(bundle_id: str) -> str | None:
    """The series part of a bundle id (`gut-reads-adult-global-v0.2-lenient` -> '0.2'), or None when the id has no v<major.minor>."""
    m = re.search(r"-v(\d+\.\d+)(?:-|$)", bundle_id or "")
    return m.group(1) if m else None


def warn_superseded(manifest: dict):
    """Print one stderr line when the bundle belongs to an older series than the one this release was validated with.

    Scoring goes ahead (exit status unchanged); the README lists the superseded series."""
    cur = superseded_by(manifest)
    if cur:
        warn(f"bundle series v{bundle_series(manifest.get('bundle_id', ''))} is superseded by v{cur} "
             f"(bundle '{manifest.get('bundle_id')}'); results from it are not the validated ones")


def superseded_by(manifest: dict) -> str | None:
    """The current series when the bundle belongs to an older one, else None (also None when the id carries no version)."""
    have = bundle_series(manifest.get("bundle_id", "")); cur = CURRENT_SERIES.get(manifest.get("profile_type", ""))
    if have and cur and tuple(int(x) for x in have.split(".")) < tuple(int(x) for x in cur.split(".")):
        return cur
    return None


def load_calibration(a):
    """Check and load `--calibration` (or return None) before any work is done, so a wrong path fails before --out is written."""
    if not getattr(a, "calibration", None):
        return None
    check_exists([a.calibration], "--calibration", "dir")
    check_exists([os.path.join(a.calibration, "calibration.json"), os.path.join(a.calibration, "features.parquet")], "--calibration")
    from checkgm.calibrate import Calibration
    return Calibration.load(a.calibration)


def check_exists(paths, what: str, kind: str = "file"):
    """Raise FileNotFoundError naming the first missing path. kind is 'file' or 'dir'."""
    test = os.path.isdir if kind == "dir" else os.path.isfile
    for p in paths:
        if not test(p):
            raise FileNotFoundError(f"{what} {'directory' if kind == 'dir' else 'file'} not found: {p}")


def read_reads_tsv(path: str) -> dict:
    """Read a two-column sample<TAB>reads table into {sample: reads}.

    A header line is accepted and skipped. Rows whose read count is not a number are reported on stderr and ignored
    rather than aborting the run (the sample then gets depth band 'unknown')."""
    check_exists([path], "--reads-tsv")
    rt = pd.read_csv(path, sep="\t", header=None, names=["sample", "reads"], dtype=str, comment=None, skip_blank_lines=True)
    rt["sample"] = rt["sample"].astype(str).str.strip()
    num = pd.to_numeric(rt["reads"].astype(str).str.replace(",", "", regex=False).str.strip(), errors="coerce")
    bad = rt[num.isna()]
    if len(bad):
        first = bad.index[0]
        looks_like_header = first == 0 and bad.iloc[0]["sample"].lower() in ("sample", "sample_id", "sampleid", "id", "#sample", "#sampleid")
        rest = bad.iloc[1:] if looks_like_header else bad
        if len(rest):
            shown = ", ".join(f"line {i + 1} ({s!r})" for i, s in zip(rest.index[:5], rest["sample"].iloc[:5]))
            warn(f"{len(rest)} row(s) of {path} have no numeric read count and are ignored: {shown}{', ...' if len(rest) > 5 else ''}")
    keep = num.notna()
    return {s: int(r) for s, r in zip(rt.loc[keep, "sample"], num[keep])}


# --------------------------------------------------------------------------------------------- normalized tables on disk

def save_normalized(norm: dict, out: str):
    """Write {sample_id: normalized dict} to OUT/normalized/<sample>.parquet and OUT/qc.tsv (floats at full precision)."""
    nd = os.path.join(out, "normalized"); os.makedirs(nd, exist_ok=True)
    qcs = []
    for sid, d in norm.items():
        parts = []
        for layer in LAYERS:
            if layer in d and len(d[layer]):
                t = d[layer].copy(); t.insert(0, "layer", layer); parts.append(t)
        if parts:
            pd.concat(parts, ignore_index=True).to_parquet(os.path.join(nd, f"{sid}.parquet"), index=False)
        q = dict(d["qc"]); q["rejections"] = "; ".join(f"{c}: {m}" for c, m in q["rejections"]); qcs.append(q)
    pd.DataFrame(qcs).to_csv(os.path.join(out, "qc.tsv"), sep="\t", index=False, float_format=QC_FLOAT_FORMAT)


def check_normalized_dir(out: str):
    """Raise FileNotFoundError when `out` is not an import step's output directory, which qc.tsv is the marker of."""
    if not os.path.isfile(os.path.join(out, "qc.tsv")):
        raise FileNotFoundError(f"--normalized directory has no qc.tsv: {out} (run 'checkgm import-metaphlan', 'import-mgnify' or 'normalize' first)")


def load_normalized(out: str) -> dict:
    """Read back what save_normalized wrote: {sample_id: {layer: DataFrame, ..., "qc": dict}}."""
    nd = os.path.join(out, "normalized"); qcp = os.path.join(out, "qc.tsv")
    check_normalized_dir(out)
    qc = pd.read_csv(qcp, sep="\t", keep_default_na=False, float_precision="round_trip")   # exact: import + score == run-* byte for byte
    norm = {}
    for q in qc.to_dict("records"):
        sid = str(q["sample_id"]); p = os.path.join(nd, f"{sid}.parquet")
        d = {}
        if os.path.exists(p):
            t = pd.read_parquet(p)
            d = {layer: g.drop(columns="layer").reset_index(drop=True) for layer, g in t.groupby("layer")}
        q["rejections"] = [tuple(x.split(": ", 1)) for x in str(q["rejections"]).split("; ") if x]
        for k in ("total_length_all_contigs", "genome_equivalents_cov", "mapped_fraction_family", "n50_cds_contigs"):
            q[k] = float(q[k]) if q.get(k) not in ("", None) else float("nan")
        d["qc"] = q; norm[sid] = d
    return norm


def normalized_profile_type(out: str) -> str | None:
    """'reads' or 'assembly' according to OUT/sample_meta.json, or None when the directory does not say.

    A directory without the file, and one whose entries disagree, both answer None; the caller turns each into its own
    message, the two being corrected differently."""
    def pipeline_name(v: dict) -> str:
        """Pipeline name of one sample_meta.json entry: import steps write a string, a query's sample.json an object {name, version, ...}."""
        pl = v.get("pipeline", "")
        return str(pl.get("name", "")) if isinstance(pl, dict) else str(pl)
    kinds = {PIPELINE_PROFILE_TYPE.get(pipeline_name(v), "assembly") for v in _sample_meta(out).values() if isinstance(v, dict)}
    return kinds.pop() if len(kinds) == 1 else None


def warn_other_bundle(out: str, manifest: dict):
    """Warn when the tables were normalized against a bundle other than the one they are about to be scored against.

    Normalizing once and scoring against several bundles of one series is an advertised use, so the difference is
    reported rather than refused. It is worth reporting because each bundle carries its own CLR basis: a feature that
    left the basis between the two is dropped from the comparison, while the values of the features that remain stay
    centred over the basis they were computed on, and no column of the output records either fact. A directory written
    before this stamp existed carries no bundle id and is passed over in silence."""
    have = str(manifest.get("bundle_id") or "")
    other = sorted({str(v["bundle_id"]) for v in _sample_meta(out).values()
                    if isinstance(v, dict) and v.get("bundle_id") and str(v["bundle_id"]) != have})
    if other:
        warn(f"the tables in {out} were normalized against {' and '.join(other)}, not '{have}'; they are scored as they "
             f"stand, which is what comparing bundles of one series asks for, but every layer's CLR stays centred over "
             f"the basis it was computed on and features outside this bundle's basis are left out of the comparison")


def required_profile_type(out: str) -> str:
    """The kind of bundle the tables in a normalized directory must be scored against, from OUT/sample_meta.json.

    Nothing else in the directory records which measurement produced the tables, so a directory that does not say is
    refused rather than scored against whatever bundle was named: were the check merely skipped, MetaPhlAn species CLR
    values would be read as percentiles of an assembly reference, which is the one comparison the bundle check exists to
    prevent. The file is easily lost, since only qc.tsv is needed to read the tables back, and the corrective action
    differs between a directory that was never written by an import step and one that holds two measurements at once."""
    check_normalized_dir(out)
    t = normalized_profile_type(out)
    if t is not None:
        return t
    p = os.path.join(out, "sample_meta.json")
    if not os.path.isfile(p):
        raise FileNotFoundError(f"--normalized directory has no sample_meta.json, so which measurement it came from cannot be told: "
                                f"{out} (point --normalized at the directory the import step wrote; 'normalize', 'import-mgnify' and "
                                f"'import-metaphlan' all write it beside qc.tsv)")
    raise ValueError(f"--normalized directory does not name one measurement: {out} (sample_meta.json names none or several, and a "
                     f"bundle is a baseline for exactly one; import and score each measurement separately)")


# --------------------------------------------------------------------------------------------- import steps

def cmd_normalize(a):
    """`checkgm normalize`: query directories (docs/query_format.md) -> normalized tables under --out."""
    check_exists(a.query, "--query", "dir")
    bid = bundle_id_of(a.bundle)
    spec = BundleSpec(a.bundle); bb = Backbone(spec.backbone_path); norm = {}; meta = {}
    for qd in a.query:
        t = read_query_dir(qd); sid = t["meta"].get("sample_id") or os.path.basename(os.path.normpath(qd))
        norm[sid] = normalize(sid, t["contigs"], t["cds"], t["cds_tax"], t["modules"], spec, bb); meta[sid] = dict(t["meta"], bundle_id=bid)
        print(sid, norm[sid]["qc"]["status"], norm[sid]["qc"]["quality_band"], flush=True)
    os.makedirs(a.out, exist_ok=True)
    save_normalized(norm, a.out); json.dump(meta, open(os.path.join(a.out, "sample_meta.json"), "w"), indent=1)
    return norm


def cmd_import_mgnify(a):
    """`checkgm import-mgnify`: MGnify v5 assembly analysis folders -> normalized tables under --out."""
    check_exists(a.analysis_dir, "--analysis-dir", "dir")
    spec = BundleSpec(a.bundle); bb = Backbone(spec.backbone_path); norm = {}
    for d in a.analysis_dir:
        sid = os.path.basename(os.path.normpath(d)); t0 = time.time()
        norm[sid] = normalize_mgnify_v5(sid, d, spec, bb)
        print(sid, norm[sid]["qc"]["status"], norm[sid]["qc"]["quality_band"], f"{time.time()-t0:.0f}s", flush=True)
    os.makedirs(a.out, exist_ok=True)
    save_normalized(norm, a.out); json.dump({s: {"pipeline": "mgnify_v5_assembly", "bundle_id": bundle_id_of(a.bundle)} for s in norm}, open(os.path.join(a.out, "sample_meta.json"), "w"), indent=1)
    return norm


def cmd_import_metaphlan(a):
    """`checkgm import-metaphlan`: MetaPhlAn 3 profiles (and optional HUMAnN 3 tables) -> normalized tables under --out."""
    from checkgm.normalize_reads import ReadsBundleSpec, read_metaphlan, normalize_profile
    check_exists(a.input, "--input")
    for f in (getattr(a, "humann_genefamilies", None) or []) + (getattr(a, "humann_pathabundance", None) or []):
        check_exists([f], "HUMAnN")
    reads_of = read_reads_tsv(a.reads_tsv) if getattr(a, "reads_tsv", None) else {}
    spec = ReadsBundleSpec(a.bundle); norm = {}
    for path in a.input:
        for sid, d in read_metaphlan(path).items():
            n = normalize_profile(sid, d["table"], reads_of.get(sid, d["reads"]), spec); norm[sid] = n
            print(sid, n["qc"]["status"], n["qc"]["quality_band"], f"species rows {n['qc']['n_species_rows']}, family mapped {n['qc']['mapped_fraction_family']:.3f}", flush=True)
    # optional function layers from HUMAnN 3 tables (bundles that carry ko_humann / pathway_humann)
    from checkgm.normalize_reads import read_humann, normalize_function
    for layer, files in (("ko_humann", getattr(a, "humann_genefamilies", None)), ("pathway_humann", getattr(a, "humann_pathabundance", None))):
        if not files:
            continue
        if layer not in spec.fbasis:
            warn(f"bundle has no {layer} layer; {len(files)} HUMAnN file(s) ignored"); continue
        tabs, src = {}, {}
        for path in files:
            for sid, v in read_humann(path).items():
                tabs[sid] = v; src[sid] = path
        if len(tabs) == 1 and len(norm) == 1 and next(iter(tabs)) not in norm:
            # One sample on each side: pair them whatever the column is called, since HUMAnN's column names are derived
            # from file names and rarely survive a rename. The pairing is announced, because a table belonging to another
            # sample would otherwise be grafted onto this profile's taxonomy without leaving a trace.
            fsid = next(iter(tabs)); sid = next(iter(norm))
            warn(f"{layer}: HUMAnN sample '{fsid}' ({src[fsid]}) paired with profile '{sid}' (one sample on each side, so the "
                 f"name in the table is ignored); check that the two belong to the same sample")
            tabs = {sid: tabs[fsid]}; src = {sid: src[fsid]}
        for sid, v in tabs.items():
            if sid not in norm:
                warn(f"{layer}: sample {sid} ({src[sid]}) has no MetaPhlAn profile in this run; skipped"); continue
            t, q = normalize_function(v, layer, spec); norm[sid][layer] = t; norm[sid]["qc"].update(q)
            share = q[layer + "_share_in_basis"]
            print(sid, layer, f"detected {int((t.proportion_mapped > 0).sum())} of {len(t)} basis features, share in basis {share:.3f}", flush=True)
            if not share > 0:   # also catches NaN; a layer that mapped nothing is a user error, not a result
                warn(f"{layer}: nothing in {src[sid]} maps to the bundle's {layer} basis for sample {sid}, so the layer carries no "
                     f"information (wrong kind of table, or a gene-family table that is neither UniRef90 nor KO?)")
            elif t["clr"].isna().any():
                # Too few features for the multiplicative zero replacement, which then leaves the CLR undefined. The
                # layer is still written, but a NaN column scores as nothing at all and must not pass unremarked.
                warn(f"{layer}: the CLR of {int(t['clr'].isna().sum())} of {len(t)} basis features is undefined for sample {sid}, too "
                     f"few of them being detected in {src[sid]}; this layer's scores are not usable")
    os.makedirs(a.out, exist_ok=True)
    save_normalized(norm, a.out); json.dump({s: {"pipeline": "metaphlan", "bundle_id": bundle_id_of(a.bundle)} for s in norm}, open(os.path.join(a.out, "sample_meta.json"), "w"), indent=1)
    return norm


# --------------------------------------------------------------------------------------------- report

def taxon_names(bundle: Bundle, taxids) -> dict:
    """{taxid string: scientific name} for the given feature ids, from the bundle's NCBI backbone (empty if the bundle has none)."""
    p = os.path.join(bundle.path, "normalization", "backbone", "ncbi_taxonomy.parquet")
    want = {str(t) for t in taxids}
    if not want or not os.path.isfile(p):
        return {}
    tax = pd.read_parquet(p, columns=["taxid", "name"])
    tax = tax[tax["taxid"].astype(str).isin(want)]
    return dict(zip(tax["taxid"].astype(str), tax["name"]))


def write_report(r: dict, bundle: Bundle, out: str, calibration_id: str):
    """Write scores.parquet, summaries.tsv, rejections.tsv and the readable report.md for a score() result."""
    os.makedirs(out, exist_ok=True)
    r["scores"].to_parquet(os.path.join(out, "scores.parquet"), index=False)
    r["summaries"].to_csv(os.path.join(out, "summaries.tsv"), sep="\t", index=False)
    r["rejections"].to_csv(os.path.join(out, "rejections.tsv"), sep="\t", index=False)
    S = r["summaries"]; m = bundle.manifest; ptype = m.get("profile_type", "")
    sp = m.get("source_pipeline", {}); bid = m.get("bundle_id", "")
    measured = {"gut-assembly-adult-global": "MGnify pipeline v5.0", "gut-reads-adult-global": "curatedMetagenomicData 3: MetaPhlAn 3 + HUMAnN 3"}
    measured = next((v for k, v in measured.items() if bid.startswith(k)), f"{sp.get('name', '')} {sp.get('version', '')}".strip())
    kind = {"assembly": "gut assembly analyses", "reads": "gut read-based profiles"}.get(ptype, "gut samples") + (f" ({measured})" if measured else "")
    remeasure = {"assembly": "re-assemblies of the same reads", "reads": "re-profiling of the same reads"}.get(ptype, "re-measurements of the same reads")
    L = [f"# checkgm report — {m['bundle_id']}\n", f"Reference: {m['n_samples']:,} reference adult {kind}, {m['n_studies']} studies. Calibration: {calibration_id}. "
         f"Scored {S['analysis_id'].nunique() if not S.empty else 0} sample(s); {len(r['rejections'])} not scored (rejections.tsv).\n",
         "Read this first: a gut sample from the reference population, measured the same way, has about 5% of features outside the 2.5–97.5 percentile band. "
         "The sample-level excess test asks whether a sample has more than that (q ≤ 0.05 after BH across samples within a layer). "
         f"Individual feature calls (low/high) are descriptive; binary calls are less reproducible across {remeasure} than percentiles.\n"]
    if not S.empty:
        sc = r["scores"]
        is_tax = sc["layer"].str.startswith("taxonomy_")
        names = taxon_names(bundle, sc.loc[is_tax & sc["call"].isin(["low", "high", "expected_but_missing"]), "feature_id"].unique())

        def with_name(g: pd.DataFrame) -> pd.DataFrame:
            """Insert a `name` column (NCBI name for taxonomy layers, empty otherwise) after feature_id."""
            g = g.copy(); g.insert(g.columns.get_loc("feature_id") + 1, "name", [names.get(str(f), "") if l.startswith("taxonomy_") else "" for f, l in zip(g["feature_id"], g["layer"])])
            return g

        piv = S.pivot_table(index="analysis_id", columns="layer", values="frac_outside_raw")
        L += ["## Fraction of assessed features outside the reference band\n", piv.round(3).to_markdown(floatfmt=".3f"), ""]
        sig = S[S["excess_outside_q"] <= 0.05]
        L += ["## Samples with a significant excess (q ≤ 0.05)\n", (sig[["analysis_id", "layer", "n_assessed", "n_low_raw", "n_high_raw", "excess_outside_ratio", "excess_outside_q"]].round(3).to_markdown(index=False) if len(sig) else "none"), ""]
        if "core_distance_pct" in S.columns:
            ld = S.drop_duplicates("analysis_id")[[c for c in ["analysis_id", "quality_band", "genome_equivalents_cov", "core_distance_pct", "neighbor_studies"] if c in S.columns]]
            ld = ld.dropna(axis=1, how="all")   # e.g. genome_equivalents_cov is not defined for read-based profiles
            L += ["## Landscape (family CLR PCA of the reference)\n", "core_distance_pct = percentile of the sample's distance from the reference centroid among reference samples.\n", ld.round(2).to_markdown(index=False), ""]
        top = sc[sc["call"].isin(["low", "high"])].copy()
        if len(top):
            top["dev"] = (top["percentile"] - 50).abs()
            L += ["## Most extreme features per sample (top 10 by percentile distance)\n", "`name` is the NCBI name of a taxon (taxonomy layers only).\n"]
            for sid, g in top.sort_values("dev", ascending=False).groupby("analysis_id"):
                L += [f"### {sid}\n", with_name(g.head(10))[["layer", "feature_id", "name", "band", "value", "percentile", "call"]].round(3).to_markdown(index=False), ""]
        miss = sc[sc["call"] == "expected_but_missing"]
        ebm = miss.groupby(["analysis_id", "layer"]).size().unstack(fill_value=0)
        L += ["## Expected-but-missing features (reference prevalence ≥ 0.975 in the sample's band, not detected)\n", ebm.to_markdown() if len(ebm) else "none", ""]
        if len(miss):
            L += ["Listed by name for taxonomy layers (up to 40 per layer; gene and pathway layers by identifier, first 40):\n"]
            for (sid, layer), g in miss.groupby(["analysis_id", "layer"]):
                ids = [f"{f} ({names[str(f)]})" if str(f) in names else str(f) for f in g["feature_id"]]
                shown = ", ".join(sorted(ids)[:40]) + (f", ... and {len(ids) - 40} more" if len(ids) > 40 else "")
                L += [f"- **{sid}**, {layer} ({len(ids)}): {shown}"]
            L += [""]
    open(os.path.join(out, "report.md"), "w").write("\n".join(L))


def cmd_score(a, norm=None, cal=None):
    """`checkgm score`: compare normalized tables with the bundle and write the report files to --out.

    norm / cal are passed by the run-* commands, which have already imported the samples and loaded the calibration."""
    if norm is None:
        check_exists([a.normalized], "--normalized", "dir")
        warn_other_bundle(a.normalized, check_bundle_type(a.bundle, "score", required=required_profile_type(a.normalized)))
        cal = load_calibration(a)
        norm = load_normalized(a.normalized)
    bundle = Bundle(a.bundle)
    r = score(norm, bundle, calibration=cal)
    write_report(r, bundle, a.out, "none" if cal is None else cal.id)
    print(json.dumps({"scored": int(r["summaries"]["analysis_id"].nunique()) if not r["summaries"].empty else 0, "rejected": len(r["rejections"]), "rows": len(r["scores"]), "out": a.out}))


def cmd_bundles(a) -> int:
    """`checkgm bundles`: list the bundles found under $CHECKGM_BUNDLES (id, profile type, pool size, path, series).

    This is the command that answers "what do I have and which one should I use", so each row says whether its series is
    the one this release was validated with; the warning would otherwise arrive only once a run is under way. One
    unreadable bundle is reported and passed over rather than aborting the listing, since the bundle a user wants is
    rarely the broken one, and exit 1 is kept for the case where every bundle found was unreadable. A search path that is
    unset, or that holds no bundle, is a question answered rather than an error: one line on stderr and exit 0."""
    var = bundle_dirs_source(); found = list_bundles(); shown = 0
    if not bundle_dirs():
        warn(f"{ENV_VAR} is not set; give --bundle a directory path or export {ENV_VAR}=/dir/with/bundles")
    for b in found:
        try:
            m = _manifest(b)
        except (ValueError, OSError) as e:
            warn(f"{os.path.basename(b)} skipped: {e}"); continue
        cur = superseded_by(m)
        # `current` is a statement about the series this release was validated with, so it can only be made for a profile
        # type that release knows; a bundle of some other kind gets an empty field rather than a reassurance nobody checked.
        known = m.get("profile_type", "") in CURRENT_SERIES and bundle_series(m.get("bundle_id", ""))
        series = f"superseded by v{cur}" if cur else ("current" if known else "")
        print(f"{m.get('bundle_id', os.path.basename(b))}\t{m.get('profile_type', '')}\t"
              f"{m.get('n_samples', '?')} samples, {m.get('n_studies', '?')} studies\t{b}\t{series}")
        shown += 1
    if bundle_dirs() and not found:
        warn(f"no bundles under {var} = {os.pathsep.join(bundle_dirs())}{legacy_env_note()}")
    return 1 if found and not shown else 0


# --------------------------------------------------------------------------------------------- argument parser

H = {  # one sentence per argument, shared by the subcommands that take it
    "bundle": f"bundle directory (one containing manifest.json) or a bundle id looked up under ${ENV_VAR}",
    "out": "output directory; created if needed",
    "calibration": "calibration directory produced with the checkgm.calibrate module, for a measurement pipeline other than the reference's (none is shipped)",
    "input": "MetaPhlAn 3 single-sample profile(s) (#clade_name, NCBI_tax_id, relative_abundance) or a merged table (clade_name, sample columns)",
    "reads_tsv": "two columns sample<TAB>reads processed, used for the depth band when the profile header has no '#N reads processed' line; a header line is skipped",
    "humann_genefamilies": "HUMAnN 3 gene-family table(s) (UniRef90 or KO rows); adds the ko_humann layer when the bundle has it, "
                           "and with one profile and one table the two are paired whatever the table's column is called",
    "humann_pathabundance": "HUMAnN 3 pathway-abundance table(s) (MetaCyc rows); adds the pathway_humann layer when the bundle has it, "
                            "paired with the profile as --humann-genefamilies is",
    "analysis_dir": "MGnify pipeline v5 assembly analysis download folder(s), one per sample, named by the MGYA accession",
    "query": f"one or more query directories in the format described in docs/query_format.md ({REPO}): contigs.tsv, cds.tsv, cds_taxonomy.tsv, optional modules.tsv and sample.json",
    "normalized": "directory written by an import step (normalize, import-mgnify or import-metaphlan): normalized/, qc.tsv and "
                  "sample_meta.json, the last naming the measurement the bundle is checked against and the bundle that normalized "
                  "the tables, so all three are needed",
}
# --out means a normalized directory, a report directory or both, according to the subcommand; the opening words stay the same
OUT_H = {"normalized": "output directory for the normalized tables (normalized/, qc.tsv, sample_meta.json); created if needed",
         "report": "output directory for the report (scores.parquet, summaries.tsv, rejections.tsv, report.md), which may be the "
                   "--normalized directory itself, leaving one directory with both halves; created if needed",
         "both": "output directory for both halves, the normalized tables and the report, which this command writes side by side; created if needed"}


def _add(p, *names, out: str | None = None):
    for n in names:
        flag = "--" + n.replace("_", "-")
        if n == "out":
            p.add_argument(flag, required=True, help=OUT_H[out] if out else H[n])
        elif n == "bundle":
            p.add_argument(flag, required=True, help=H[n])
        elif n in ("input", "analysis_dir", "query"):
            p.add_argument(flag, nargs="+", required=True, help=H[n])
        elif n in ("humann_genefamilies", "humann_pathabundance"):
            p.add_argument(flag, nargs="+", help=H[n])
        elif n == "normalized":
            p.add_argument(flag, required=True, help=H[n])
        else:
            p.add_argument(flag, help=H[n])


# ------------------------------------------------------------------------- the commands of the public interface
#
# setup / profile / assess / score / compare / end-to-end. The eight stage commands below them (normalize, import-mgnify,
# import-metaphlan, score-normalized, run-*) stay registered and behave exactly as before: they are the stages these
# commands are built from, the paper's methods name them, and a script that pins one stage should not be forced through a
# wrapper. They are grouped apart in --help rather than hidden, since a reader of a published command line has to be
# able to find them.

# Below this many of the health score's features present, the score is near its intercept and carries little sample
# information. Set from the cohort the model was fitted on: the 1st percentile of features present per sample, over the
# 9,123 read-pipeline out-of-sample scorings (median 34 of 103, p1 = 12), so it marks the genuinely sparse tail. The
# assembly model carries its own value ("thin_features", the same percentile over its 2,294 training samples), which
# takes precedence; this one is the read model's and the fallback for a model file that carries none.
THIN_FEATURES = 12

ASSEMBLY_QUERY_FILES = ("contigs.tsv", "cds.tsv", "cds_taxonomy.tsv")   # read_query_dir's own requirement
MGNIFY_SUFFIXES = ("_annotations.gff.bgz", "_diamond.tsv.gz", "_kofam_hmm.tsv.gz")


def _input_kind(path: str, profile_type: str) -> str:
    """Which normalizer an --input belongs to: 'query', 'mgnify', 'metaphlan' or 'normalized'.

    Decided by what the path holds rather than by its name, and narrowed by the bundle's profile type so a reads
    bundle cannot be handed an assembly directory by accident. The kinds are distinguishable without ambiguity: a
    directory this tool wrote carries normalized/*.parquet, an assembly query carries the three tables read_query_dir
    requires, and an MGnify v5 analysis carries the pipeline's suffixed result files.
    """
    if os.path.isdir(path):
        if glob.glob(os.path.join(path, "normalized", "*.parquet")):
            return "normalized"
        names = set(os.listdir(path))
        if all(f in names for f in ASSEMBLY_QUERY_FILES):
            return "query"
        if any(n.endswith(s) for s in MGNIFY_SUFFIXES for n in names):
            return "mgnify"
        if profile_type == "reads":
            raise ValueError(f"{path} is a directory, but a read-based baseline is scored from MetaPhlAn profiles: pass "
                             f"the profile files themselves, or a directory 'checkgm assess' already wrote")
        raise ValueError(f"{path} is not an assembly query directory (needs {', '.join(ASSEMBLY_QUERY_FILES)}; see "
                         f"docs/query_format.md), an MGnify v5 analysis directory, or a directory 'checkgm assess' wrote")
    if not os.path.exists(path):
        raise FileNotFoundError(f"input not found: {path}")
    return "metaphlan"


def _one_kind(inputs, profile_type: str) -> str:
    """The kind all the inputs share. Mixing kinds in one run is refused rather than silently split, because the two
    assembly normalizers apply different calibrations and a single --out would mix them without saying so."""
    kinds = {}
    for p in inputs:
        kinds.setdefault(_input_kind(p, profile_type), []).append(p)
    if len(kinds) > 1:
        shown = "; ".join(f"{k}: {', '.join(v[:2])}{' ...' if len(v) > 2 else ''}" for k, v in sorted(kinds.items()))
        raise ValueError(f"the inputs are not all of one kind ({shown}); run each kind separately")
    return next(iter(kinds))


CMD_OF_KIND = {"query": "normalize", "mgnify": "import-mgnify", "metaphlan": "import-metaphlan"}


def cmd_assess(a) -> int:
    """Place samples against their baseline: normalize the input, score it, and draw the per-sample report."""
    kind = _one_kind(a.input, _manifest(a.bundle).get("profile_type", ""))
    if kind != "normalized":
        check_bundle_type(a.bundle, CMD_OF_KIND[kind])
    cal = load_calibration(a)
    a.normalized = a.out
    norm = None
    if kind == "normalized":
        a.normalized = a.input[0]
    elif kind == "query":
        a.query = a.input
        norm = cmd_normalize(a)
    elif kind == "mgnify":
        a.analysis_dir = a.input
        norm = cmd_import_mgnify(a)
    else:
        norm = cmd_import_metaphlan(a)
    cmd_score(a, norm, cal)
    if a.figures:
        _figures_or_say_why(a.out, os.path.join(a.out, "figures"))
    return 0


def _figures_or_say_why(assessed: str, out_dir: str) -> None:
    """Draw the per-sample figures, or say in one line why not. A failure here never fails the assessment: the
    percentiles are the product and the figure is one rendering of them, so an absent matplotlib or an undrawable
    sample must not cost a user their scoring run."""
    from checkgm import report_figures
    if not report_figures.available():
        print("figures: skipped (matplotlib is not installed; 'pip install checkgm[figures]' draws them)")
        return
    paths = report_figures.write_figures(assessed, out_dir)
    print(f"figures: {len(paths)} written to {out_dir}" if paths
          else "figures: nothing drawable (no sample had a scorable layer)")


def cmd_health_score(a) -> int:
    """The supervised health score, read from an assess output directory."""
    from checkgm import healthscore
    # the shipped model of the assessment's pipeline, or --model once checked to belong to that pipeline
    model = healthscore.model_for(a.assessed, a.model)
    if a.explain:
        print(healthscore.explain(a.assessed, a.explain, model, top=a.top).to_string(index=False))
        return 0
    t = healthscore.score_assessment(a.assessed, model)
    # An absent feature is filled with the value the fit used for one, so absence is the normal reading rather than
    # missing data: over the 9,123 scored cohort samples the median carries just 34 of the 103 features, and 97% carry
    # fewer than half, so a "most features absent" warning would fire on almost every legitimate sample. The threshold
    # is therefore taken from that distribution — the 1st percentile is 12 features — and flags only a sample sparse
    # even by this model's standards, where the score is close to the intercept whatever the sample holds.
    thin_at = int(model.get("thin_features", THIN_FEATURES))
    if {"n_features_present", "n_features_absent"} <= set(t.columns) and len(t):
        thin = t[t["n_features_present"] < thin_at]
        if len(thin):
            ids = ", ".join(str(x) for x in thin["analysis_id"].head(3)) + (" ..." if len(thin) > 3 else "")
            base = "gut-assembly" if model.get("pipeline") == "assembly" else "gut-reads"
            print(f"note: {len(thin)} of {len(t)} sample(s) carry fewer than {thin_at} of the model's "
                  f"{len(model['features'])} features ({ids}), which 99% of the reference cohort exceeds; their score "
                  f"sits near the intercept and says little about the sample. Check that the assessment used a "
                  f"{base} baseline and that the profile is not unusually sparse.", file=sys.stderr)
    if model.get("pipeline") == "assembly" and t["healthy_percentile"].notna().any():
        print("note: healthy_percentile is less certain on the assembly pipeline: its reference is 887 controls of 11 "
              "case/control studies, with no healthy-only cohort.", file=sys.stderr)
    os.makedirs(a.out, exist_ok=True)
    p = os.path.join(a.out, "health_score.tsv")
    t.to_csv(p, sep="\t", index=False)
    print(t.to_string(index=False))
    print(f"\nwrote {p}")
    return 0


def cmd_compare(a) -> int:
    """`checkgm compare`: two groups of assessed samples compared feature by feature on the reference percentile scale."""
    from checkgm import compare as cmp
    scores, summaries = cmp.read_assessments(a.assessed)
    ids = cmp.bundle_ids(summaries)
    if a.bundle is None:
        if len(ids) != 1:
            raise ValueError("pass --bundle: the assessment does not name a single baseline "
                             f"({', '.join(ids) if ids else 'summaries.tsv has no bundle_id'})")
        a.bundle = ids[0]
    path = resolve_bundle(a.bundle)
    bundle = Bundle(path)
    bid = bundle.manifest.get("bundle_id", os.path.basename(path))
    if ids and ids != [bid]:
        raise ValueError(f"the assessment was placed against {', '.join(ids)}, not against {bid}; the reference "
                         f"prevalence that selects the features has to come from the baseline the percentiles were taken in")
    sheet = cmp.read_sheet(a.samples, a.sample_col, a.group_col, a.stratum_col)
    scored = set(summaries["layer"].astype(str))
    layers = a.layers or [l for l in bundle.layers if l in scored]   # in the bundle's order: family, genus, species, ...
    reference = {l: bundle.features(l) for l in layers if l in bundle.layers}
    tax = scores.loc[scores["layer"].astype(str).str.startswith("taxonomy_") & scores["layer"].isin(layers), "feature_id"]
    nm = taxon_names(bundle, pd.unique(tax.astype(str)))
    names = {(l, str(f)): nm[str(f)] for l in layers if l.startswith("taxonomy_") for f in reference.get(l, pd.DataFrame()).index
             if str(f) in nm}
    F, PS = cmp.compare(scores, summaries, sheet, a.groups[0], a.groups[1], reference, names=names, layers=layers,
                        min_prevalence=a.min_prevalence, min_n=a.min_n, min_detected=a.min_detected)
    cmp.write_table(F, a.out)
    if a.per_stratum:
        cmp.write_table(PS, a.per_stratum)
    for layer, d in F.groupby("layer", sort=False):
        sig = d[d["q"] <= 0.05]
        print(f"{layer}: {len(d)} features compared, {len(sig)} at q <= 0.05 "
              f"({int((sig['z'] > 0).sum())} higher in {a.groups[1]}, {int((sig['z'] < 0).sum())} lower)")
    print(f"wrote {a.out}" + (f" and {a.per_stratum}" if a.per_stratum else ""))
    return 0


def _profile(a) -> dict:
    """Run a measurement pipeline on raw reads and return what it produced."""
    from checkgm import profile_run
    why = profile_run.preflight(a.pipeline, a.dbs, a.image)
    if why:
        raise ValueError(f"cannot run the {a.pipeline} pipeline: {'; '.join(why)}")
    r = profile_run.run(a.pipeline, a.sample, a.out, r1=a.r1, r2=a.r2, contigs=a.contigs, dbs=a.dbs,
                        threads=a.threads, mem_gb=a.mem_gb, image=a.image, dry_run=a.dry_run)
    for k in ("pipeline", "sample", "out", "status", "assess_input", "log", "elapsed_s"):
        if r.get(k) is not None:
            print(f"{k}: {r[k]}")
    for n in r.get("notes") or []:
        print(f"note: {n}")
    if a.dry_run and r.get("command"):
        print("would run: " + " ".join(str(c) for c in r["command"]))
    return r


def cmd_profile(a) -> int:
    _profile(a)
    return 0


def cmd_setup(a) -> int:
    """Download the baselines, or a pipeline's reference databases.

    A dry run has to print the plan: its whole purpose is to let someone see the size before committing to a transfer
    that, for the assembly databases, is 90 GB over the wire and 170 GB on disk.
    """
    from checkgm import setup_data
    if a.target == "bundles":
        r = setup_data.bundles(a.dest, url=a.url, doi=a.doi, only=a.only, dry_run=a.dry_run)
        rows = r.get("bundles") or []
        if not rows:
            raise ValueError(f"no bundle matched --only {a.only}; run 'checkgm setup bundles --dry-run' with no --only to see the choices")
        for b_ in rows:
            size = setup_data.human_bytes(b_.get("bytes") or 0)
            # a dry run verifies nothing by construction, so flagging it as unverified would read as a fault
            flag = "" if (a.dry_run or b_.get("verified", True)) else "  NOT VERIFIED"
            print(f"{b_['name']}  {size}  {b_.get('action', '?')}{flag}")
        total = setup_data.human_bytes(r.get("total_bytes") or 0)
        print(f"{'would download' if a.dry_run else 'downloaded'} {len(rows)} bundle(s), {total}"
              + (f"; source {r['source']}" if r.get("source") else ""))
        if not a.dry_run:
            print(f"export {ENV_VAR}={a.dest}")
    else:
        for row in setup_data.plan(a.pipeline):
            if row.get("kind") != "databases":
                continue   # plan() also lists the baselines; 'setup db' is only about the databases
            print(f"{row['what']}\n  {row['n_files']} file(s), {setup_data.human_bytes(row['download_bytes'])} to download, "
                  f"{setup_data.human_bytes(row['disk_bytes'])} on disk\n  source: {row['source']}\n  note: {row['note']}")
        r = setup_data.databases(a.pipeline, a.dest, dry_run=a.dry_run)
        for st in r.get("steps") or []:
            print(("would run: " if a.dry_run else "ran: ") + " ".join(str(x) for x in st.get("argv") or []))
        if not a.dry_run:
            print(f"databases {'ready' if r.get('ok') else 'INCOMPLETE'} in {a.dest}")
    return 0


def cmd_end_to_end(a) -> int:
    """profile, then assess, then score, under one output directory."""
    root = a.out
    pa = argparse.Namespace(pipeline=a.pipeline, sample=a.sample, out=os.path.join(root, "profile"), r1=a.r1, r2=a.r2,
                            contigs=a.contigs, dbs=a.dbs, threads=a.threads, mem_gb=a.mem_gb, image=a.image,
                            dry_run=a.dry_run)
    r = _profile(pa)
    if a.dry_run:
        print("end-to-end: stopping after the profile stage, since --dry-run leaves nothing for assess to read")
        return 0
    ai = r.get("assess_input")
    if not ai:
        raise ValueError(f"the {a.pipeline} pipeline reported no output to assess (status '{r.get('status')}'); "
                         f"its log is {r.get('log')}")
    a.input = [ai]
    a.reads_tsv = (r.get("outputs") or {}).get("reads_tsv") if a.pipeline == "read" else None
    a.out = os.path.join(root, "assessed")
    cmd_assess(a)
    if a.score:
        sa = argparse.Namespace(assessed=a.out, out=root, model=None, explain=None, top=15)
        cmd_health_score(sa)
    return 0


def build_parser() -> argparse.ArgumentParser:
    """The checkgm argument parser (subcommands with one-sentence help for every argument)."""
    ap = argparse.ArgumentParser(prog="checkgm", description="Score gut metagenomes against a reference baseline of adults measured the same way. "
                                 "Each baseline (bundle) belongs to one measurement: assembly-based (MGnify v5) or read-based (MetaPhlAn 3 / HUMAnN 3).",
                                 epilog="User errors print one line 'checkgm: ...' on stderr and exit 1; samples that fail a normalization floor are listed in rejections.tsv and exit 0.")
    ap.add_argument("--version", action="version", version=f"checkgm {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True, metavar="COMMAND")

    # the commands a user works with
    p = sub.add_parser("setup", help="download the baselines, or a pipeline's reference databases",
                       description="Fetch what checkGM needs to run. 'setup bundles' downloads the baselines (about 55-65 MB each) "
                                   "and verifies them against their recorded checksums; 'setup db' fetches the reference databases a "
                                   "pipeline needs to measure raw reads, which are large, and is only needed for 'checkgm profile'. "
                                   "Both are resumable and skip what is already present and verified.")
    st = p.add_subparsers(dest="target", required=True, metavar="TARGET")
    q = st.add_parser("bundles", help="download and verify the reference baselines",
                      description=f"Download the baselines into --dest and verify them, then export ${ENV_VAR} to point at it.")
    q.add_argument("--dest", required=True, help="directory to download the bundles into (it is created if absent)")
    q.add_argument("--url", help="base URL or local directory holding the bundle archives, instead of resolving the published record")
    q.add_argument("--doi", help="Zenodo DOI to resolve instead of the release's own")
    q.add_argument("--only", action="append", help="download just this bundle id, or 'assembly'/'read' for that pipeline's pair (repeatable)")
    q.add_argument("--dry-run", action="store_true", help="print what would be downloaded and how large it is, and change nothing")
    q = st.add_parser("db", help="fetch a pipeline's reference databases (large)",
                      description="Fetch the reference databases a measurement pipeline needs, by running the pinned scripts in container/. "
                                  "The read pipeline needs about 0.4 GB downloaded and 3 GB on disk; the assembly pipeline about 90 GB "
                                  "downloaded and 170 GB on disk. Neither is needed to assess a profile someone else measured.")
    q.add_argument("--pipeline", required=True, choices=("assembly", "read"), help="which pipeline's databases to fetch")
    q.add_argument("--dest", required=True, help="directory to download the databases into")
    q.add_argument("--dry-run", action="store_true", help="print the sizes and the commands that would run, and change nothing")

    p = sub.add_parser("profile", help="run a measurement pipeline on raw reads",
                       description="Run one sample through a measurement pipeline: 'assembly' assembles the reads and annotates them the way "
                                   "MGnify v5 does, writing OUT/query; 'read' runs MetaPhlAn 3, writing OUT/<sample>.txt. Needs the pipeline's "
                                   "container image and databases ('checkgm setup db'), which 'profile' checks for before it starts anything. "
                                   "Assess the result with 'checkgm assess --input'.")
    p.add_argument("--pipeline", required=True, choices=("assembly", "read"), help="which pipeline to run")
    p.add_argument("--sample", required=True, help="sample id, used to name the outputs")
    p.add_argument("--out", required=True, help="directory to write the pipeline's output to")
    p.add_argument("--r1", help="FASTQ of read 1 (gzip is fine)")
    p.add_argument("--r2", help="FASTQ of read 2, for paired reads")
    p.add_argument("--contigs", help="assembly pipeline only: start from these contigs instead of assembling reads")
    p.add_argument("--dbs", help=f"directory holding the pipeline's databases (default: $CHECKGM_DBS)")
    p.add_argument("--image", help="Apptainer image to run in (default: the first match in $CHECKGM_IMAGES, or the image beside container/)")
    p.add_argument("--threads", type=int, default=8, help="threads to give the pipeline (default 8; assembly wants 16)")
    p.add_argument("--mem-gb", type=int, dest="mem_gb", help="memory in GB to give the pipeline (assembly wants 128)")
    p.add_argument("--dry-run", action="store_true", help="print the command that would run, and change nothing")

    p = sub.add_parser("assess", help="place samples against a reference baseline and write the report",
                       description="Normalize the input the way the baseline was built, score every taxon, gene and pathway as a percentile of "
                                   "the reference distribution, and draw one report figure per sample. The kind of input is read from what the "
                                   "path holds: an assembly query directory, an MGnify v5 analysis directory, a MetaPhlAn profile, or a directory "
                                   "'assess' itself wrote (which is scored again without re-normalizing). Writes scores.parquet, summaries.tsv, "
                                   "rejections.tsv, report.md and figures/.")
    p.add_argument("--bundle", required=True, help=H["bundle"])
    p.add_argument("--input", nargs="+", required=True, help="one or more samples to assess: query directories, MGnify analysis directories, MetaPhlAn profiles, or a directory 'assess' wrote")
    p.add_argument("--out", required=True, help=OUT_H["both"])
    p.add_argument("--reads-tsv", dest="reads_tsv", default=None, help=H["reads_tsv"])
    p.add_argument("--humann-genefamilies", dest="humann_genefamilies", nargs="+", default=None, help=H["humann_genefamilies"])
    p.add_argument("--humann-pathabundance", dest="humann_pathabundance", nargs="+", default=None, help=H["humann_pathabundance"])
    p.add_argument("--calibration", default=None, help=H["calibration"])
    fg = p.add_mutually_exclusive_group()
    fg.add_argument("--figures", dest="figures", action="store_true", default=True, help="draw the per-sample report figures (the default)")
    fg.add_argument("--no-figures", dest="figures", action="store_false", help="skip the figures and write only the tables")

    p = sub.add_parser("score", help="the supervised health score, from an assess output",
                       description="Apply the shipped health score to a directory 'checkgm assess' wrote. The score is an L1-penalised logistic "
                                   "regression over reference percentiles, reported here as minus its decision function: higher is healthier. healthy_percentile places the score among healthy and control samples of the evaluation (out of sample); it is not a probability of disease. "
                                   "One model ships per pipeline and the one matching the assessment's baseline is used: the read model "
                                   "(fitted on 9,097 samples from 37 read-pipeline studies) for gut-reads-* assessments, the assembly model "
                                   "(fitted on 11 assembly case/control studies) for gut-assembly-* assessments. It is a research "
                                   "instrument, not a diagnostic.")
    p.add_argument("--assessed", help="directory 'checkgm assess' wrote (holding scores.parquet)")
    p.add_argument("--out", help="directory to write health_score.tsv to")
    p.add_argument("--model", default=None, help="a health-score model JSON to use instead of the shipped one; it must have been fitted on the assessment's pipeline (read or assembly)")
    p.add_argument("--explain", metavar="SAMPLE", help="print the per-feature contributions for one sample instead of scoring every sample")
    p.add_argument("--top", type=int, default=15, help="with --explain, how many features to show (default 15)")
    # The old 'score' compared normalized tables with a bundle; that is 'assess' now, and is still available in full as
    # 'score-normalized'. Accepting its flags here turns an argparse "unrecognized arguments" into a one-line redirect.
    p.add_argument("--bundle", help=argparse.SUPPRESS)
    p.add_argument("--normalized", help=argparse.SUPPRESS)

    p = sub.add_parser("compare", help="compare two groups of assessed samples, feature by feature",
                       description="Compare two groups of samples that 'checkgm assess' placed against the same baseline, feature by "
                                   "feature, in percentile points of the reference. Features are those carried by at least "
                                   "--min-prevalence of the reference; a feature a sample does not carry enters at the 0th percentile. "
                                   "The effect is the median, over strata, of group B's median percentile minus group A's; the test is "
                                   "the stratified Wilcoxon-Mann-Whitney test of van Elteren (a plain Mann-Whitney test without "
                                   "--stratum-col), with Benjamini-Hochberg q-values within each layer. The detection rate in each "
                                   "group and the shift among detected samples only are reported beside it, so that a difference in "
                                   "how often a feature is present can be told from one in how much of it there is. Writes one row "
                                   "per layer x feature to --out.")
    p.add_argument("--assessed", nargs="+", required=True, help="one or more directories 'checkgm assess' wrote (holding scores.parquet and summaries.tsv)")
    p.add_argument("--samples", required=True, help="sample sheet, TSV (CSV if it ends in .csv), with a sample column matching analysis_id, a group column and optionally a stratum column")
    p.add_argument("--groups", nargs=2, required=True, metavar=("A", "B"), help="the two groups to compare, as written in the group column: A is the reference group, B the one tested (shifts are B minus A)")
    p.add_argument("--out", required=True, help="table to write, one row per layer x feature: TSV, or CSV if it ends in .csv")
    p.add_argument("--sample-col", dest="sample_col", default="sample", help="sample sheet column holding the sample id (default 'sample')")
    p.add_argument("--group-col", dest="group_col", default="group", help="sample sheet column holding the group (default 'group')")
    p.add_argument("--stratum-col", dest="stratum_col", default=None, help="sample sheet column holding the stratum, e.g. study or batch; groups are compared within strata (default: none)")
    p.add_argument("--bundle", default=None, help="the baseline the samples were assessed against, for the reference prevalence and the taxon names (default: the bundle_id in summaries.tsv, looked up under $CHECKGM_BUNDLES)")
    p.add_argument("--layers", nargs="+", default=None, help="layers to compare (default: every layer the assessment scored)")
    p.add_argument("--min-prevalence", dest="min_prevalence", type=float, default=0.3, help="smallest share of the reference carrying a feature for it to be compared (default 0.3)")
    p.add_argument("--min-n", dest="min_n", type=int, default=5, help="samples needed in each group for a stratum to be used (default 5)")
    p.add_argument("--min-detected", dest="min_detected", type=int, default=20, help="detected samples needed in each group for a stratum to enter the detected-only shift (default 20)")
    p.add_argument("--per-stratum", dest="per_stratum", default=None, help="also write one row per layer x feature x stratum (group medians, shift, Mann-Whitney p, AUROC, detection) to this file")

    p = sub.add_parser("end-to-end", help="profile, assess and score in one run",
                       description="Run the measurement pipeline, assess the result against a baseline, and compute the health score, under one "
                                   "output directory: OUT/profile, OUT/assessed and OUT/health_score.tsv.")
    p.add_argument("--pipeline", required=True, choices=("assembly", "read"), help="which pipeline to run")
    p.add_argument("--bundle", required=True, help=H["bundle"])
    p.add_argument("--sample", required=True, help="sample id, used to name the outputs")
    p.add_argument("--out", required=True, help="output directory; the run writes OUT/profile, OUT/assessed and OUT/health_score.tsv under it")
    p.add_argument("--r1", help="FASTQ of read 1 (gzip is fine)")
    p.add_argument("--r2", help="FASTQ of read 2, for paired reads")
    p.add_argument("--contigs", help="assembly pipeline only: start from these contigs instead of assembling reads")
    p.add_argument("--dbs", help="directory holding the pipeline's databases (default: $CHECKGM_DBS)")
    p.add_argument("--image", help="Apptainer image to run in (default: the first match in $CHECKGM_IMAGES)")
    p.add_argument("--threads", type=int, default=8, help="threads to give the pipeline (default 8)")
    p.add_argument("--mem-gb", type=int, dest="mem_gb", help="memory in GB to give the pipeline")
    p.add_argument("--calibration", default=None, help=H["calibration"])
    p.add_argument("--dry-run", action="store_true", help="print what would run, and change nothing")
    fg = p.add_mutually_exclusive_group()
    fg.add_argument("--figures", dest="figures", action="store_true", default=True, help="draw the per-sample report figures (the default)")
    fg.add_argument("--no-figures", dest="figures", action="store_false", help="skip the figures")
    p.add_argument("--no-score", dest="score", action="store_false", default=True, help="stop after assessing, without the health score")
    p.add_argument("--humann-genefamilies", dest="humann_genefamilies", nargs="+", default=None, help=argparse.SUPPRESS)
    p.add_argument("--humann-pathabundance", dest="humann_pathabundance", nargs="+", default=None, help=argparse.SUPPRESS)

    # the stages the commands above are built from, kept so a published command line keeps working
    sub.add_parser("bundles", help=f"list the bundles found under ${ENV_VAR}",
                   description=f"List the bundles found under ${ENV_VAR}: id, profile type (assembly or reads), pool size, path, and whether "
                               f"the bundle's series is the one this release was validated with.")
    p = sub.add_parser("normalize", help="assembly-based: normalize query directories from any assembly pipeline",
                       description="Normalize one query directory per sample (format: docs/query_format.md, see --query below) with the rules "
                                   "stored in an assembly-based bundle. Writes OUT/normalized/<sample>.parquet, OUT/qc.tsv and "
                                   "OUT/sample_meta.json; score them with 'checkgm score', or use 'run-normalize' to do both at once.")
    _add(p, "bundle", "query", "out", out="normalized")
    p = sub.add_parser("import-mgnify", help="assembly-based: normalize MGnify v5 assembly analyses",
                       description="Normalize MGnify pipeline v5 assembly analysis folders (the reference's own measurement, so no calibration) "
                                   "with the rules of an assembly-based bundle. Writes the same files as 'normalize'; score them with "
                                   "'checkgm score', or use 'run-mgnify' to do both at once.")
    _add(p, "bundle", "analysis_dir", "out", out="normalized")
    p = sub.add_parser("import-metaphlan", help="read-based: normalize MetaPhlAn 3 profiles (and HUMAnN 3 tables)",
                       description="Normalize MetaPhlAn 3 profiles, and optionally HUMAnN 3 gene-family and pathway tables, with the rules of a read-based bundle. "
                                   "Species-level rows are placed on the bundle's taxonomy; proportions over the bundle's basis are CLR-transformed. Writes the same "
                                   "files as 'normalize'; score them with 'checkgm score', or use 'run-metaphlan' to do both at once.")
    _add(p, "bundle", "input", "reads_tsv", "humann_genefamilies", "humann_pathabundance", "out", out="normalized")
    p = sub.add_parser("score-normalized", help="score normalized tables against a bundle and write the report",
                       description="Compare normalized tables (from normalize, import-mgnify or import-metaphlan) with the bundle. "
                                   "Writes scores.parquet (one row per sample x layer x feature), summaries.tsv (one row per sample x layer with the excess test), "
                                   "rejections.tsv and report.md.")
    _add(p, "bundle", "normalized", "calibration", "out", out="report")
    p = sub.add_parser("run-normalize", help="assembly-based: normalize and score query directories in one step",
                       description="Run 'normalize' and then 'score' into one output directory.")
    _add(p, "bundle", "query", "calibration", "out", out="both")
    p = sub.add_parser("run-mgnify", help="assembly-based: import-mgnify and score in one step",
                       description="Run 'import-mgnify' and then 'score' into one output directory.")
    _add(p, "bundle", "analysis_dir", "calibration", "out", out="both")
    p = sub.add_parser("run-metaphlan", help="read-based: import-metaphlan and score in one step",
                       description="Run 'import-metaphlan' and then 'score' into one output directory.")
    _add(p, "bundle", "input", "reads_tsv", "humann_genefamilies", "humann_pathabundance", "calibration", "out", out="both")
    return ap


def _dispatch(a) -> int:
    if a.cmd == "bundles":
        return cmd_bundles(a)
    if a.cmd == "setup":
        return cmd_setup(a)
    if a.cmd == "score":
        # 'score' used to mean "compare normalized tables with a bundle", which is what 'assess' does now. Redirect its
        # old flags in one line instead of letting argparse report them as unrecognized.
        if a.bundle or a.normalized:
            raise ValueError("'score' now computes the health score from an assessment; to compare normalized tables "
                             "with a baseline use 'checkgm assess --bundle ... --input ...', or the unchanged stage "
                             "command 'checkgm score-normalized --bundle ... --normalized ... --out ...'")
        if not a.assessed or not a.out:
            raise ValueError("'score' needs --assessed (a directory 'checkgm assess' wrote) and --out")
        return cmd_health_score(a)
    if a.cmd == "profile":
        return cmd_profile(a)
    if a.cmd == "compare":
        return cmd_compare(a)
    a.bundle = resolve_bundle(a.bundle)
    if a.cmd == "assess":
        return cmd_assess(a)
    if a.cmd == "end-to-end":
        return cmd_end_to_end(a)
    if a.cmd != "score-normalized":
        check_bundle_type(a.bundle, a.cmd)
    if a.cmd == "normalize":
        cmd_normalize(a)
    elif a.cmd == "import-mgnify":
        cmd_import_mgnify(a)
    elif a.cmd == "score-normalized":
        cmd_score(a)
    elif a.cmd == "import-metaphlan":
        cmd_import_metaphlan(a)
    elif a.cmd == "run-normalize":
        cal = load_calibration(a); a.normalized = a.out; norm = cmd_normalize(a); cmd_score(a, norm, cal)
    elif a.cmd == "run-metaphlan":
        cal = load_calibration(a); a.normalized = a.out; norm = cmd_import_metaphlan(a); cmd_score(a, norm, cal)
    elif a.cmd == "run-mgnify":
        cal = load_calibration(a); a.normalized = a.out; norm = cmd_import_mgnify(a); cmd_score(a, norm, cal)
    else:
        # Unreachable through argparse, but this chain is the single place a new subcommand has to be registered, and
        # silent success is the worst way to learn that it was not.
        raise ValueError(f"unhandled subcommand '{a.cmd}' (internal error)")
    return 0


def main(argv=None) -> int:
    """Entry point of the `checkgm` console script. Returns the exit status (0 ok, 1 user error, 2 bad arguments)."""
    a = build_parser().parse_args(argv)
    try:
        return _dispatch(a)
    except FileNotFoundError as e:   # must stay ahead of OSError, of which it is a subclass with a better message
        msg = e.args[0] if e.args and isinstance(e.args[0], str) and not e.filename else (f"file not found: {e.filename}" if e.filename else str(e))
        print(f"checkgm: {msg}", file=sys.stderr); return 1
    except OSError as e:
        # Whatever the filesystem refuses — an unreadable manifest, a directory where a file was expected, a full disk —
        # is as much a user error as a missing path, and the contract promises one line for all of them. Python's own
        # str() of these already names the path and the reason ("[Errno 13] Permission denied: '/x/manifest.json'").
        print(f"checkgm: {e}", file=sys.stderr); return 1
    except KeyError as e:
        print(f"checkgm: input is missing the expected column or field {e}", file=sys.stderr); return 1
    except ValueError as e:
        print(f"checkgm: {e}", file=sys.stderr); return 1


if __name__ == "__main__":
    sys.exit(main())
