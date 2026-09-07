# `qualigo`

[![Snakemake](https://img.shields.io/badge/snakemake-≥6.3.0-brightgreen.svg)](https://snakemake.github.io)
[![GitHub actions status](https://github.com/jsimonas/qualigo/workflows/Tests/badge.svg)](https://github.com/jsimonas/qualigo/actions?query=branch%3Amain+workflow%3ATests)

A Snakemake workflow for quality control of synthetic oligonucleotide sequencing
data produced by ONT nanopore sequencers.

## Contents

- [Overview](#overview)
- [Workflow](#workflow)
- [Requirements](#requirements)
- [Configuration](#configuration)
- [Usage](#usage)
- [Outputs](#outputs)
- [Metric definitions](#metric-definitions)
- [Optional decoding module](#optional-decoding-module)

## Overview

Given one or more ONT runs of a synthetic oligonucleotide pool, the workflow:

1. parses **MinKNOW** run files (throughput, pore activity, pore scan, initial pores);
2. ingests reads — either by **basecalling** POD5 with dorado or by
   concatenating an existing `fastq_pass`;
3. runs **FastQC**, and (on the basecalling path) per-read **qscore** QC from the
   BAM `qs`/`st` tags;
4. aligns reads to the reference with **minimap2** in short-read mode tuned for
   short constructs, then computes **samtools** statistics (MAPQ, insertions,
   deletions, coverage) and NM (mismatch) counts;
5. evaluates **representation uniformity** (Gini, Lorenz, CV, dropout, a
   filtered read-count distribution) and **truncation** (length fraction) per
   sample;
6. optionally **decodes** Twist-encoded pools (primer trimming + the proprietary
   `twist_decoder`);
7. aggregates everything into a single **MultiQC** report.

## Workflow

![qualigo workflow schematics](config/qualigo_workflow.svg)

Rule modules live in `workflow/rules/`: `common.smk`, `minknown.smk`,
`fastqs.smk`, `readqc.smk`, `align.smk`, `uniformity.smk`, `decoding.smk`,
`qc.smk`.

## Requirements

- [Snakemake](https://snakemake.github.io) ≥ 6.3.0 (run with `--use-conda`)
- conda / mamba — per-rule environments under `workflow/envs/` are created
  automatically (`pandas`, `pysam`, `numpy`, `samtools`, `cutadapt`, `seqkit`)
- [dorado](https://github.com/nanoporetech/dorado) on `$PATH` **only if**
  `basecalling: True` (GPU recommended; `sup@v5` model)
- [Docker](https://www.docker.com/) and a locally loaded decoder image
  (`twist_decoder` or `runcodec`) **only if** `decoding.run_decode: True`

The minimap2, samtools, FastQC and MultiQC steps use the official
[snakemake-wrappers](https://snakemake-wrappers.readthedocs.io/), so those tools
are provisioned by the wrapper environments.

## Configuration

### Sample sheet — `config/experiments.tsv`

A tab-separated sheet with one row per sample (validated against
`workflow/schemas/experiments.schema.yaml`):

| column          | description                                              |
| --------------- | -------------------------------------------------------- |
| `experiment_id` | experiment identifier, as in the ONT output             |
| `sample_id`     | sample identifier, as in the ONT output                 |
| `run_dir`       | path to the ONT run directory for this sample           |

`run_dir` is expected to contain `throughput_*.csv`, `report_*.json`, and
either `fastq_pass/` (FASTQ ingest) or `pod5/` (basecalling).

### Workflow settings — `config/config.yaml`

Key options (see the file for the full annotated list):

| key                          | default          | meaning                                                            |
| ---------------------------- | ---------------- | ------------------------------------------------------------------ |
| `reference`                  | `resources/ref.fa` | reference FASTA of the oligo pool                                 |
| `basecalling`                | `False`          | basecall POD5 with dorado (`True`) or use `fastq_pass` (`False`)    |
| `read_qc.qscore_pass`        | `9`              | qscore threshold for the "% passing" metric                        |
| `uniformity.mapq_min`        | `1`              | MAPQ floor; ambiguous multi-mappers (MAPQ 0) are excluded + reported |
| `uniformity.min_width_frac`  | `null` (off)     | optional: exclude alignments narrower than this fraction of the ref |
| `uniformity.max_nm`          | `4`              | optional: max NM (edit distance) to count a read (`null` disables)  |
| `truncation.lfrac_threshold` | `0.95`           | reads below this length fraction are "truncated"                   |
| `decoding.enabled`           | `False`          | turn the optional codec module on                                  |
| `decoding.decoder`           | `twist_decoder`  | selects decoder + trimming recipe: `twist_decoder`, `runcodec`, or `rrs_codec` |
| `decoding.run_decode`        | `False`          | additionally run the selected decoder's Docker pipeline            |

## Usage

### 1. Prepare inputs

- Fill in `config/experiments.tsv` (one row per sample: `experiment_id`,
  `sample_id`, `run_dir`).
- Place the oligo-pool reference FASTA (e.g. at `resources/ref.fa`).
- Review `config/config.yaml` — the nested `read_qc`, `uniformity`,
  `truncation` and `decoding` blocks are configured there.

### 2. Run the workflow

A typical invocation, with the common settings passed explicitly on the command
line (these override the matching keys in `config/config.yaml`):

```bash
snakemake \
  --cores 8 \
  --snakefile qualigo/workflow/Snakefile \
  --directory qualigo \
  --use-conda \
  --config \
    experiments=config/experiments.tsv \
    reference=resources/ref.fa \
    out_dir=results \
    basecalling=False
```

`--directory` sets the working directory, so the relative paths above resolve
inside `qualigo/` (absolute paths work too). The uniformity and truncation
metrics are always produced.

#### With basecalling (per-read qscore QC)

Basecall POD5 with dorado and enable the qs/st read-QC panel. `dorado` must be on
`$PATH` (GPU recommended); the run directories must contain `pod5_pass/`.

```bash
snakemake \
  --cores 16 \
  --snakefile qualigo/workflow/Snakefile \
  --directory qualigo \
  --use-conda \
  --config \
    experiments=config/experiments.tsv \
    reference=resources/ref.fa \
    basecalling=True
```

#### With the optional decoding module

Enable the codec module (trimming + payload extraction). Pick the decoder with
`decoding.decoder` (`twist_decoder`, `runcodec`, or `rrs_codec`); this also selects the
cutadapt trimming recipe (each decoder has its own linked adapter, action and
length window). To also run the decoder, set `run_decode: True` after loading
its Docker image (e.g. `docker load -i runcodec.tar`, or
`docker load -i twist_decoder.tar`). Because these are nested parameters, set
them in `config/config.yaml`:

```yaml
decoding:
  enabled: True          # trim + extract payload
  decoder: runcodec      # twist_decoder | runcodec | rrs_codec
  run_decode: False      # set True to run the decoder (needs Docker + loaded image)
  samples: []            # restrict to specific sample_id, or [] for all
```

then run as in step 2. Alternatively pass a separate config file with
`--configfile my_config.yaml` instead of `--config ...`.

To test the configured runcodec decode parameters directly against the same
oligo FASTA used for mapping, set `decoding.decoder: runcodec`. The FASTA must
contain the complete encoded strands expected by runcodec, including primers
when required. Run the test explicitly:

```bash
snakemake \
  --cores 1 \
  --use-conda \
  --snakefile workflow/Snakefile \
  runcodec_decode_fasta
```

The prepared sequence list, decoded file, and decoder log are written to
`results/decoding/runcodec_fasta_test/` and `logs/runcodec_decode_fasta.log`.
This target is intentionally not part of the default workflow and does not
assume a known checksum.

### 3. Useful flags

```bash
# dry run — print the plan without executing
snakemake -n --snakefile qualigo/workflow/Snakefile --directory qualigo

# visualise the DAG
snakemake --dag --snakefile qualigo/workflow/Snakefile --directory qualigo | dot -Tsvg > dag.svg

# resume after an interruption
snakemake --cores 8 --use-conda --rerun-incomplete --snakefile qualigo/workflow/Snakefile --directory qualigo

# use mamba to solve conda envs faster
snakemake --cores 8 --use-conda --conda-frontend mamba --snakefile qualigo/workflow/Snakefile --directory qualigo
```

Open `results/qc/multiqc.html` for the aggregated report.

## Outputs

```
results/
├── minknow/      *_throughput.csv, *_pore_act.csv, *_pore_seq.csv, *_pore_ratio.csv
├── ubam/         {exp}_{sample}.bam                 # basecalling path only
├── fastqs/       {exp}_{sample}.fastq.gz
├── readqc/       *_qc_metrics.csv, *_qs_hist.csv    # basecalling path only
├── aligned/      {exp}_{sample}_aln.sorted.bam
│   └── stats/    *.stats, *_MAPQ.csv, *_INS.csv, *_DEL.csv, *_COV.csv,
│                 *_nm_counts.csv
├── uniformity/   *_representation.csv, *_uniformity.csv, *_lorenz.csv,
│                 *_truncation.csv, *_lfrac.csv, *_ref_dist.csv
├── decoding/     *_oriented.fastq.gz, *_payload.txt, *_cutadapt_stats.csv,
│                 *_decoded/                          # optional module
└── qc/           fastqc/, multiqc.html
```

All per-sample CSVs are collected into the MultiQC report under the MinKNOW,
Minimap2, Basecalling, Uniformity and Decoding sections.

## Metric definitions

- **Representation count** — primary alignments per reference, after a MAPQ
  floor (`uniformity.mapq_min`) so that ambiguous multi-mappers are not
  attributed to one arbitrary reference. The fraction excluded this way is
  reported as `pct_multimapping`. Every reference is present, with unobserved
  references set to `0`, so dropout is captured. An optional width filter
  (`uniformity.min_width_frac`, off by default) and NM filter
  (`uniformity.max_nm`) can further restrict which reads are counted.
- **Count distribution** — histogram of the `Representation count` values
  above (i.e. reads already filtered by `mapq_min` / `min_width_frac` /
  `max_nm`): for each observed count, how many references have that many
  reads. Reported in the Uniformity section alongside Gini/CV/Lorenz, so the
  reads it counts always match the ones the uniformity metrics are based on.
- **Gini / uniformity** — Gini coefficient of the per-reference counts;
  `uniformity = 1 − Gini` (1 = perfectly even representation). Both are reported
  as `NaN` for a sample with no countable reads, rather than as a misleading
  "perfect" value.
- **CV** — coefficient of variation (std / mean) of the per-reference counts.
- **pct_multimapping** — percentage of primary reads below the MAPQ floor.
- **pct_refs_covered** — percentage of references with at least one read.
- **Lorenz curve** — cumulative fraction of reads vs cumulative fraction of
  references; the diagonal corresponds to perfectly uniform representation.
- **Truncation** — `lfrac = aligned_width / reference_length` per primary read
  (reference length is read from the FASTA per reference). A read is truncated
  when `lfrac < truncation.lfrac_threshold`. Note this is computed independently
  of the uniformity width filter, so truncated reads still appear here even when
  excluded from the representation counts.

## Optional decoding module

The decoding module reproduces the `codec_analysis` single-pass oriented
trimming, then optionally runs the proprietary Twist decoder. It targets Twist
pools sequenced on ONT (e.g. SQK-LSK114 ligation), where the Illumina Rd1 read
primer is trimmed, reads are oriented to forward, and the fixed-length payload is
extracted before decoding.
