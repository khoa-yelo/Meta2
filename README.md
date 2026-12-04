# checkGM

Contextualize a human gut metagenome against a reference of healthy adults measured the same way. Each taxon, gene
family and pathway is reported as a percentile of the reference, with a call: below, within or above the reference
range, or missing.

Two pipelines, each with its own baseline:

| pipeline | measurement | baseline (release 1.0) |
|---|---|---|
| assembly-based | MGnify pipeline v5.0 | `gut-assembly-adult-global-v1.0` (1,576 adults, 25 studies) |
| read-based | MetaPhlAn 3.0.14 (curatedMetagenomicData 3) | `gut-reads-adult-global-v1.0` (6,494 adults, 19 studies) |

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

The baselines are distributed separately from the code. They are deposited at Zenodo
([10.5281/zenodo.23181418](https://doi.org/10.5281/zenodo.23181418)) with both pipeline images; `setup` downloads and
verifies them:

```bash
checkgm setup bundles --dest ~/checkgm-bundles
export CHECKGM_BUNDLES=~/checkgm-bundles
checkgm bundles
```

## Quick start

Read-based, from a MetaPhlAn 3.0.14 profile (the example ships with the repository):

```bash
checkgm assess --bundle gut-reads-adult-global-v1.0 \
    --input examples/synthetic_healthy_adult.txt --out example_report
checkgm score --assessed example_report --out example_report
cat example_report/report.md
```

Assembly-based, from a MGnify v5 analysis folder or a pipeline query directory:

```bash
checkgm assess --bundle gut-assembly-adult-global-v1.0 --input MGYA00XXXXXX --out mgya_report
checkgm score --assessed mgya_report --out mgya_report
```

From raw reads. This needs Apptainer, a clone of this repository (the run scripts are in `container/`, which
`pip install` does not copy) and the pipeline image from the Zenodo record:

```bash
git clone https://github.com/khoa-yelo/checkGM.git && cd checkGM
curl -L -o container/checkgm_read.sif \
    "https://zenodo.org/records/23181418/files/checkgm_read.sif?download=1"      # 924 MB

# marker database, once: 0.4 GB download, 2.4 GB on disk; built inside the image, so the host needs no Bowtie2
mkdir -p /data/checkgm_dbs/read
apptainer exec --bind /data/checkgm_dbs/read container/checkgm_read.sif \
    fetch_dbs_read.sh /data/checkgm_dbs/read 8

checkgm end-to-end --pipeline read --bundle gut-reads-adult-global-v1.0 --sample S1 \
    --r1 S1_1.fastq.gz --r2 S1_2.fastq.gz --dbs /data/checkgm_dbs/read \
    --image container/checkgm_read.sif --out S1_run
```

The assembly-based pipeline works the same way with `checkgm_assembly.sif` from the same record; its databases take
about 170 GB (see [`docs/guide.md`](docs/guide.md#from-raw-reads)).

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
