# checkGM

Contextualize a human gut metagenome against a reference of healthy adults measured the same way. Each taxon, gene
family and pathway is reported as a percentile of the reference, with a call: below, within or above the reference
range, or missing.

Two pipelines, each with its own baseline:

| pipeline | measurement | baseline (release 1.0) |
|---|---|---|
| assembly-based | MGnify pipeline v5.0 | `gut-assembly-adult-global-v1.0` (1,576 adults, 25 studies) |
| read-based | MetaPhlAn 3.0.14 (curatedMetagenomicData 3) | `gut-reads-adult-global-v1.0` (6,494 adults, 19 studies) |

## Setup

Linux, Python 3.10 or later, and Apptainer (or Singularity). The baselines and the pipeline images are deposited at
Zenodo, [10.5281/zenodo.23181418](https://doi.org/10.5281/zenodo.23181418).

```bash
# 1. the tool (the clone is needed: the run scripts are in container/)
git clone https://github.com/khoa-yelo/checkGM.git && cd checkGM
pip install .
checkgm --version

# 2. the reference baselines (119 MB, downloaded from Zenodo and verified)
checkgm setup bundles --dest ~/checkgm-bundles
export CHECKGM_BUNDLES=~/checkgm-bundles

# 3. the pipeline image
Z=https://zenodo.org/records/23181418/files
curl -L -o container/checkgm_read.sif     "$Z/checkgm_read.sif?download=1"        # read-based, 924 MB
curl -L -o container/checkgm_assembly.sif "$Z/checkgm_assembly.sif?download=1"    # assembly-based, 783 MB

# 4. the pipeline's databases, once
# read-based: 0.4 GB download, 2.4 GB on disk; built inside the image
mkdir -p /data/checkgm_dbs/read
apptainer exec --bind /data/checkgm_dbs/read container/checkgm_read.sif \
    fetch_dbs_read.sh /data/checkgm_dbs/read 8
# assembly-based: about 90 GB download, 170 GB on disk
checkgm setup db --pipeline assembly --dest /data/checkgm_dbs/assembly
```

Only one pipeline's image and databases are needed.

## Run from raw reads

Read-based:

```bash
checkgm end-to-end --pipeline read --bundle gut-reads-adult-global-v1.0 --sample S1 \
    --r1 S1_1.fastq.gz --r2 S1_2.fastq.gz --dbs /data/checkgm_dbs/read \
    --image container/checkgm_read.sif --out S1_run
```

Assembly-based (about 16 CPUs and 128 GB of memory per sample):

```bash
checkgm end-to-end --pipeline assembly --bundle gut-assembly-adult-global-v1.0 --sample S1 \
    --r1 S1_1.fastq.gz --r2 S1_2.fastq.gz --dbs /data/checkgm_dbs/assembly \
    --image container/checkgm_assembly.sif --threads 16 --mem-gb 128 --out S1_run
```

## Outputs

`S1_run/profile` holds the measurement, `S1_run/assessed` the report, and `S1_run/health_score.tsv` the score.

| file | content |
|---|---|
| `assessed/report.md` | readable summary per sample |
| `assessed/scores.parquet` | one row per sample, layer and feature: value, percentile, call |
| `assessed/summaries.tsv` | one row per sample and layer, including **checkGM-FO** (`frac_outside_raw`): the fraction of assessed features outside the reference range, about 5 % in a healthy adult |
| `health_score.tsv` | **checkGM-WI** (`score`), a wellness index, and its `healthy_percentile` |

Calls in `scores.parquet`: `low` (below range), `within`, `high` (above range), `expected_but_missing` (not
detected although at least 97.5 % of reference adults carry it) and `not_assessable`.

## More

- `checkgm --help` and each subcommand's `--help`: the command reference
- [`docs/guide.md`](docs/guide.md): the full guide, including starting from an existing MetaPhlAn profile or MGnify
  analysis, comparing two groups, bundle checksums, validation and limits
- `docs/`: bundle and query formats, rebuilding a baseline, validation
- `curation/`: the per-study metadata curation scripts
- `CHANGELOG.md`, `CITATION.cff`

## Licence

MIT (see `LICENSE`). `container/emapper2/` is eggNOG-mapper 2.0.0 (GPL v2), used only inside the assembly-based
container.
