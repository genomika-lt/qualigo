# Snakemake workflow: `qualigo`

[![Snakemake](https://img.shields.io/badge/snakemake-≥6.3.0-brightgreen.svg)](https://snakemake.github.io)
[![GitHub actions status](https://github.com/jsimonas/qualigo/workflows/Tests/badge.svg)](https://github.com/jsimonas/qualigo/actions?query=branch%3Amain+workflow%3ATests)

A Snakemake workflow for quality control of synthetic oligonucleotide sequencing
data produced by ONT nanopore sequencers.

This version extends the original pipeline with **representation-uniformity** and
**truncation** metrics adapted from the
[NinjaSeq](https://github.com/genomika-lt/NinjaSeq) analysis, optional per-read
quality metrics parsed directly from basecalled BAM tags, and an optional
**Twist codec decoding** module. Every added metric is computed from the sorted
BAM the pipeline already produces — there is no second alignment step.

## Contents

- [Overview](#overview)
- [Workflow](#workflow)
- [Requirements](#requirements)
- [Configuration](#configuration)
- [Usage](#usage)
- [Outputs](#outputs)
- [Metric definitions](#metric-definitions)
- [Optional decoding module](#optional-decoding-module)
- [Credits and citation](#credits-and-citation)

## Overview

Given one or more ONT runs of a synthetic oligonucleotide pool, the workflow:

1. parses **MinKNOW** run files (throughput, pore activity / sequencing / ratio);
2. ingests reads — either by **basecalling** POD5 with dorado or by
   concatenating an existing `fastq_pass`;
3. runs **FastQC**, and (on the basecalling path) per-read **qscore** QC from the
   BAM `qs`/`st` tags;
4. aligns reads to the reference with **minimap2** in short-read mode tuned for
   short constructs, then computes **samtools** statistics (MAPQ, insertions,
   deletions, coverage), a per-reference read-count distribution, and NM
   (mismatch) counts;
5. evaluates **representation uniformity** (Gini, Lorenz, CV, dropout) and
   **truncation** (length fraction) per sample;
6. optionally **decodes** Twist-encoded pools (primer trimming + the proprietary
   `twist_decoder`);
7. aggregates everything into a single **MultiQC** report.

## Workflow

```
run directory
     │
     ├─ MinKNOW parsing ───────────────┐
     │                                 │
     ├─ ingest reads                   │
     │    ├─ basecalling: dorado → uBAM (qs/st) → FASTQ
     │    │        └─ read QC (qscore) ┤
     │    └─ no basecalling: concat FASTQ
     │                                 │
     ├─ FastQC ────────────────────────┤
     │                                 │
     └─ minimap2 → sorted BAM ─────── shared input
              ├─ samtools stats (MAPQ / INS / DEL / COV)
              ├─ per-reference counts, NM counts
              ├─ uniformity (Gini, Lorenz, CV, dropout)   ← NinjaSeq
              └─ truncation (length fraction)             ← NinjaSeq
                                        │
        optional: codec trim + decode ──┤   (Twist pools only)
                                        │
                                  MultiQC report
```

Rule modules live in `workflow/rules/`: `common.smk`, `minknown.smk`,
`fastqs.smk`, `readqc.smk`, `align.smk`, `uniformity.smk`, `decoding.smk`,
`qc.smk`.

## Requirements

- [Snakemake](https://snakemake.github.io) ≥ 6.3.0 (run with `--use-conda`)
- conda / mamba — per-rule environments under `workflow/envs/` are created
  automatically (`pandas`, `pysam`, `numpy`, `samtools`, `cutadapt`, `seqkit`)
- [dorado](https://github.com/nanoporetech/dorado) on `$PATH` **only if**
  `basecalling: True` (GPU recommended; `sup@v5` model)
- [Docker](https://www.docker.com/) and a locally imported `twist_decoder` image
  **only if** `decoding.run_decode: True`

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

`run_dir` is expected to contain `throughput_*.csv`, `pore_activity_*.csv`, and
either `fastq_pass/` (FASTQ ingest) or `pod5_pass/` (basecalling).

### Workflow settings — `config/config.yaml`

Key options (see the file for the full annotated list):

| key                          | default          | meaning                                                            |
| ---------------------------- | ---------------- | ------------------------------------------------------------------ |
| `reference`                  | `resources/ref.fa` | reference FASTA of the oligo pool                                 |
| `basecalling`                | `False`          | basecall POD5 with dorado (`True`) or use `fastq_pass` (`False`)    |
| `read_qc.qscore_pass`        | `9`              | qscore threshold for the "% passing" metric                        |
| `uniformity.min_width_frac`  | `0.90`           | min aligned-width / ref-length to count a read (high-confidence)   |
| `uniformity.max_nm`          | `4`              | max NM (edit distance) to count a read                             |
| `truncation.lfrac_threshold` | `0.95`           | reads below this length fraction are "truncated"                   |
| `decoding.enabled`           | `False`          | turn the optional codec module on                                  |
| `decoding.run_decode`        | `False`          | additionally run the `twist_decoder` Docker pipeline               |

## Usage

```bash
# 1. edit config/config.yaml and config/experiments.tsv, place the reference FASTA

# 2. dry run to check the DAG
snakemake -n

# 3. core run (uniformity + truncation are always included)
snakemake --use-conda --cores 8
```

Enable optional behaviour via the config:

- **Per-read qscore QC** — set `basecalling: True` (requires dorado on `$PATH`).
  The read-QC panel is skipped on the FASTQ path because `qs`/`st` tags are not
  available; FastQC and MinKNOW cover those cases.
- **Decoding (trim only)** — set `decoding.enabled: True`.
- **Decoding (full)** — also set `decoding.run_decode: True` after importing the
  decoder image (see below).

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
│                 *_ref_dist.csv, *_nm_counts.csv
├── uniformity/   *_representation.csv, *_uniformity.csv, *_lorenz.csv,
│                 *_truncation.csv, *_lfrac.csv
├── decoding/     *_oriented.fastq.gz, *_payload.txt, *_cutadapt_stats.csv,
│                 *_decoded/                          # optional module
└── qc/           fastqc/, multiqc.html
```

All per-sample CSVs are collected into the MultiQC report under the MinKNOW,
Minimap2, Basecalling, Uniformity and Decoding sections.

## Metric definitions

- **Representation count** — primary alignments per reference, high-confidence
  filtered (`uniformity.min_width_frac`, `uniformity.max_nm`). Every reference is
  present, with unobserved references set to `0`, so dropout is captured.
- **Gini / uniformity** — Gini coefficient of the per-reference counts;
  `uniformity = 1 − Gini` (1 = perfectly even representation).
- **CV** — coefficient of variation (std / mean) of the per-reference counts.
- **pct_refs_covered** — percentage of references with at least one read.
- **Lorenz curve** — cumulative fraction of reads vs cumulative fraction of
  references; the diagonal corresponds to perfectly uniform representation.
- **Truncation** — `lfrac = aligned_width / reference_length` per primary read
  (reference length is read from the FASTA per reference). A read is truncated
  when `lfrac < truncation.lfrac_threshold`.

## Optional decoding module

The decoding module reproduces the `codec_analysis` single-pass oriented
trimming, then optionally runs the proprietary Twist decoder. It targets Twist
pools sequenced on ONT (e.g. SQK-LSK114 ligation), where the Illumina Rd1 read
primer is trimmed, reads are oriented to forward, and the fixed-length payload is
extracted before decoding.

Trimming (always, when `decoding.enabled: True`) uses `cutadapt` + `seqkit`:
the 5′ Rd1 primer is trimmed in both orientations (`--revcomp`), reads shorter
than `decoding.min_length` are discarded, the payload is cut to
`decoding.payload_len`, and a one-sequence-per-line `*_payload.txt` is written.

Decoding (when `decoding.run_decode: True`) requires Docker and a locally
imported decoder image:

```bash
cat twist_bioscience_codec_v2_external.tar | docker import - twist_decoder
```

The rule then runs `twist_import → twist_cluster → twist_cluster_merge →
twist_decode` inside the container and copies the decoded dataset out. The
decode step is proprietary and is intentionally off by default; the trimming and
payload extraction are fully reproducible without it.

## Credits and citation

- Original workflow: [jsimonas/oligo-bench](https://github.com/jsimonas/oligo-bench)
  (please cite the original repository and its DOI if you use this pipeline).
- Uniformity and truncation metrics adapted from
  [genomika-lt/NinjaSeq](https://github.com/genomika-lt/NinjaSeq).
- Decoding module adapted from the `codec_analysis` workflow (Twist codec
  decoding of ONT-sequenced oligo pools).

See `INTEGRATION.md` for a detailed description of how these components were
merged and which files changed.
