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
- [Photolithography module](#photolithography-module)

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
7. for maskless **photolithographic** arrays (`synthesis: photolithography`),
   attributes every read error to the physical feature and synthesis cycle that
   produced it and analyses spatial, cycle and cycle × space error patterns;
8. aggregates everything into a single **MultiQC** report.

## Workflow

![qualigo workflow schematics](config/qualigo_workflow.svg)

Rule modules live in `workflow/rules/`: `common.smk`, `minknown.smk`,
`fastqs.smk`, `readqc.smk`, `align.smk`, `uniformity.smk`, `decoding.smk`,
`photolithography.smk`, `qc.smk`.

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

A comma- or tab-separated sheet (the delimiter is auto-detected) with a header
row and one row per sample (validated against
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
| `synthesis`                  | `standard`       | `photolithography` turns on the [photolithography module](#photolithography-module) |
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
├── photolitho/   design/{oligos.tsv.gz,cycles.npz,flow.csv,design_qc.csv},
│                 *_pl_*.csv, *_pl_*_mqc.png         # synthesis: photolithography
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

## Photolithography module

For oligo pools synthesised on a maskless (DMD) photolithographic array, set
`synthesis: photolithography` (or `--config synthesis=photolithography`) and
point `photolithography.design_dir` at the array design exported by the mask
generator:

```
<design_dir>/
├── *-designFile-positions_long.csv   SEQ_ID, PROBE_CLASS, PROBE_SEQUENCE, ROW_NUM, COL_NUM (one row per pixel)
├── *-settings-*.json                 chip size, 5'/3' extensions (dnaFivePrimeExt / dnaThreePrimeExt)
├── *-Display_Script.txt              exposure time per mask (optional)
├── layout.bmp                        feature pixels (optional; local density)
└── masks/<name>-<cycle>-<base>[-<exposure>].bmp   one DMD mask per synthesis cycle
```

The `reference` must contain the designed oligos (for example the design's
`f29_original.txt`, one sequence per line); reference and design are joined by
sequence (full oligo, probe only, or probe flanked by the extensions). None of
these rules load in the default `synthesis: standard` mode.

```bash
snakemake --cores 8 --use-conda \
  --snakefile qualigo/workflow/Snakefile --directory qualigo \
  --config synthesis=photolithography reference=resources/design/f29_original.txt
```

### How errors are placed in space and time

Synthesis runs 3'→5', one flowed base per cycle. For each feature the masks
give the cycles in which it was exposed; the flow bases of those cycles, read in
reverse, spell the synthesised product (5' extension + probe + 3' extension +
prefix/linker). Locating the reference inside that product yields the exact
cycle in which every reference base was coupled (`photolitho/design/cycles.npz`,
validated per oligo as `mask_consistent`). Then, from one pass over the BAM:

- a **deletion / substitution** of reference base *p* is attributed to the cycle
  that coupled *p*;
- an **insertion** of base *b* between two consecutive couplings is attributed
  to the non-exposed cycles in that window whose flow base is *b* — the
  signature of stray light. Insertions of a base that was never flowed in the
  window cannot come from a single mis-exposure; the share that *can*
  (`stray_ins_explained_frac`) is compared with the share expected for random
  bases (`stray_ins_expected_frac`).

Within a homopolymer the aligner places an indel arbitrarily, although each
base of the run was coupled in its own cycle: deletions are shared equally
across the run, and insertions of base *b* are pooled over the gaps flanking a
run of *b* before attribution.

Rates are pooled (events / covered bases), so uniform sequencing noise is a
constant background and contrasts between zones, cycles and light conditions
reflect synthesis.

### Analyses

| question | output (`photolitho/{exp}_{sample}_pl_*`) |
| --- | --- |
| **Spatial errors** — do corners / edges / inner quadrant borders couple worse than the middle? | `zones.csv` (rates, ratio and two-proportion p vs. middle, per zone and quadrant), `edge_profile.csv` (error vs. distance from the array edge), `tiles.csv.gz` + `spatial_mqc.png` (maps), Moran's I in `summary.csv` |
| **Cycle-specific errors** — error spikes at particular cycles? | `cycles.csv`, `cycle_rates.csv` (deletion / substitution / stray-light insertion per cycle, robust-z spikes) |
| **Cycles × space** — is a cycle's error confined to part of the array (illumination, mirror, flow-cell bubble)? | `cycle_quadrant.csv`, `cycle_zone.csv`; additive interaction model `E = n·(rate_region + rate_cycle − rate_all)` → per-cycle residual dispersion (`cycle_dispersion.csv`, ≈1 without spatial structure), (cycle, region) `hotspots.csv`, full matrix `cycle_region.npz`, residual maps in `cycles_mqc.png` |
| **Stray light / mask bleed** — extra bases when neighbouring mirrors are ON? | `light.csv`, `light_curve.csv`: insertions (feature OFF) vs. fraction of neighbouring feature pixels ON in that cycle, as observed / expected adjusted for cycle and tile |
| **Local depletion / crowding** — fewer couplings when many neighbours couple at once? | deletions (feature ON) vs. neighbour exposure, observed / expected (`light.csv`); purine crowding `purine_context.csv` |
| **Nucleotide / 3'-neighbour bias** | `base_bias.csv`, `neighbour_matrix.csv` (previous synthesised base × coupled base) |
| **Distance from the array** | `synth_index.csv` (error vs. synthesis index, 1 = first coupled base) |
| **QC panel** (qc-oligos) | `qc_panel.csv` by category / subcategory / spatial rule / zone, when `photolithography.qc_manifest` points to the panel manifest (e.g. `thousand_oligo_qc.tsv` or `qc_spatial_manifest.tsv`) |

Zones follow the qc-oligos layout logic: `corner` / `edge` are within
`edge_margin` px of the outer array border, `inner_border` within `edge_margin`
of a quadrant border (fiducial crosshair), the rest is `middle`. The per-oligo
table `oligos.csv.gz` keeps every feature's coordinates, zone, layout density
and error counts for custom downstream analyses, and `counts.npz` keeps the
per-position count matrices, so analyses can be re-run without the BAM.

A read simulator with planted spatial, cycle, cycle × space, stray-light and
coupling-bias effects (`.test/scripts/simulate_photolitho_reads.py`) can be used
to check that the analyses recover known effects.

