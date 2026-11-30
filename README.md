# checkGM

Contextualize a human gut metagenome against a reference of healthy adults measured the same way. Each taxon, gene
family and pathway is reported as a percentile of the reference, with a call: below, within or above the reference
range, or missing.

Two pipelines, each with its own baseline:

| pipeline | measurement | released baseline |
|---|---|---|
| assembly-based | MGnify pipeline v5.0 | `gut-assembly-adult-global-v0.9-lenient` (2,174 adults, 29 studies) |
| read-based | MetaPhlAn 3.0.14 (curatedMetagenomicData 3) | `gut-reads-adult-global-v0.3-lenient` (7,448 adults, 36 studies) |

## Installation

Linux, Python 3.10 or later.

```bash
pip install "git+https://github.com/khoa-yelo/checkGM.git"
checkgm --version
```

From source, with the example, tests and container recipes:

```bash
git clone https://github.com/khoa-yelo/checkGM.git && cd checkGM
pip install -e ".[test,figures]" && pytest
```

## Get a reference bundle

The baselines are distributed separately from the code. Their Zenodo record (`10.5281/zenodo.23181418`) is reserved
but **not public yet**; until it is, request the archives from the authors and install them from a local directory:

```bash
checkgm setup bundles --dest ~/checkgm-bundles --url /path/holding/the/archives
export CHECKGM_BUNDLES=~/checkgm-bundles
checkgm bundles
```

## Quick start

Read-based, from a MetaPhlAn 3.0.14 profile (the example ships with the repository):

```bash
checkgm assess --bundle gut-reads-adult-global-v0.3-lenient \
    --input examples/synthetic_healthy_adult.txt --out example_report
checkgm score --assessed example_report --out example_report
cat example_report/report.md
```

Assembly-based, from a MGnify v5 analysis folder or a pipeline query directory:

```bash
checkgm assess --bundle gut-assembly-adult-global-v0.9-lenient --input MGYA00XXXXXX --out mgya_report
checkgm score --assessed mgya_report --out mgya_report
```

From raw reads (needs Apptainer, a pipeline image from `container/` and its databases):

```bash
checkgm setup db --pipeline read --dest /data/checkgm_dbs/read
checkgm end-to-end --pipeline read --bundle gut-reads-adult-global-v0.3-lenient --sample S1 \
    --r1 S1_1.fastq.gz --r2 S1_2.fastq.gz --dbs /data/checkgm_dbs/read \
    --image container/checkgm_read.sif --out S1_run
```

Compare two groups of assessed samples, feature by feature:

```bash
checkgm compare --assessed groupA_report groupB_report --samples sheet.tsv --groups A B \
    --stratum-col study --out compare.tsv
```

## Outputs

| file | content |
|---|---|
| `report.md` | readable summary per sample |
| `scores.parquet` | one row per sample, layer and feature: value, percentile, call |
| `summaries.tsv` | one row per sample and layer, including **checkGM-FO** (`frac_outside_raw`): the fraction of assessed features outside the reference range, about 5 % in a healthy adult |
| `health_score.tsv` | from `checkgm score`: **checkGM-WI** (`score`), a wellness index, and its `healthy_percentile` |

Calls in `scores.parquet`: `low` (below range), `within`, `high` (above range), `expected_but_missing` (not
detected although at least 97.5 % of reference adults carry it) and `not_assessable`.

## More

- `checkgm --help` and each subcommand's `--help`: the command reference
- [`docs/guide.md`](docs/guide.md): the full guide (bundle checksums, containers, compare, validation, limits)
- `docs/`: bundle and query formats, rebuilding a baseline, validation
- `curation/`: the per-study metadata curation scripts
- `CHANGELOG.md`, `CITATION.cff`

## Licence

MIT (see `LICENSE`). `container/emapper2/` is eggNOG-mapper 2.0.0 (GPL v2), used only inside the assembly-based
container.
