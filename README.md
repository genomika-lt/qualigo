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
- [Reading the MultiQC report](#reading-the-multiqc-report)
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

Every per-sample file is named `{experiment_id}_{sample_id}_<what>` (shortened
to `{exp}_{sample}` below). Everything lands under `out_dir` (default
`results/`):

```
results/
├── reference/    ref.fa(.fai)                       normalised alignment reference
├── minknow/      {exp}_{sample}_throughput.csv      MinKNOW run summaries
│                 {exp}_{sample}_initial_pores.csv
│                 {exp}_{sample}_pore_activity.csv
│                 {exp}_{sample}_pore_scan.csv
├── ubam/         {exp}_{sample}.bam                 basecalled uBAM   (basecalling: True)
├── readqc/       {exp}_{sample}_qc_metrics.csv      qs / st tag QC    (basecalling: True)
│                 {exp}_{sample}_qs_hist.csv
├── fastqs/       {exp}_{sample}.fastq.gz            reads used for everything downstream
├── aligned/      {exp}_{sample}_aln.sorted.bam(.bai) minimap2 alignments (--eqx)
│   └── stats/    {exp}_{sample}.stats               samtools stats
│                 {exp}_{sample}_MAPQ.csv            MAPQ histogram
│                 {exp}_{sample}_nm_counts.csv       NM (edit distance) buckets
│                 {exp}_{sample}_INS.csv / _DEL.csv  indel-length histograms
│                 {exp}_{sample}_COV.csv             coverage histogram (not in MultiQC)
├── uniformity/   {exp}_{sample}_representation.csv  reads per reference (all references)
│                 {exp}_{sample}_uniformity.csv      Gini, CV, dropout, multimapping
│                 {exp}_{sample}_lorenz.csv          Lorenz curve
│                 {exp}_{sample}_ref_dist.csv        histogram of reads per reference
│                 {exp}_{sample}_truncation.csv      truncation summary
│                 {exp}_{sample}_lfrac.csv           aligned length-fraction histogram
│                 {exp}_{sample}_cycle_*.csv         per-cycle meta-profile (+ _positions.tsv)
├── decoding/     {exp}_{sample}_oriented.fastq.gz, _payload.txt, _cutadapt_stats.csv,
│                 _decoded/, _decode_status.csv      (decoding.enabled: True)
├── photolitho/   design/…, {exp}_{sample}_pl_*      (synthesis: photolithography)
└── qc/           fastqc/{exp}_{sample}_fastqc.zip / .html
                  multiqc.html                       ← the report to open first
                  multiqc_data/, multiqc_plots/      tables and exported plots
```

The photolithography files are described in
[Photolithography outputs](#photolithography-outputs).

## Reading the MultiQC report

`results/qc/multiqc.html` is the main deliverable. Samples are shown under
their `sample_id`. Sections, top to bottom:

### MinKNOW

Run-level health of the flow cell, parsed from the MinKNOW run folder.

| section | what it shows | how to read it |
| --- | --- | --- |
| **Throughput** | cumulative totals at the end of the run (the per-minute MinKNOW `throughput_*.csv` is copied; the table shows its last row): run time, reads, passed / failed / skipped basecalled reads, estimated and basecalled bases | the yield of the run; a high failed fraction points to sequencing, not synthesis |
| **Initial pores** | pores available at the first mux scan, out of all wells (`pct_available`) | flow-cell quality at the start; low values limit yield regardless of the sample |
| **Pore activity** | % of channel time in each state (sequencing, pore available, unavailable, inactive, unclassified) in 10-min buckets — the MinKNOW *Pore activity* chart | sequencing share should dominate early; a fast rise of *inactive* / *unavailable* means pore blocking or degradation |
| **Pore scan** | % of wells per category at every mux scan — the MinKNOW *Pore scan* chart | how fast usable pores are lost during the run |

### FastQC and Samtools

Standard MultiQC modules: read count, length, base quality, GC content, adapter
content and duplication (FastQC), and alignment summary from `samtools stats`
(reads mapped, error rate, insert/read lengths). For short oligos, high
"duplication" is expected — many reads come from the same designed sequence.

### Minimap2

| section | what it shows | how to read it |
| --- | --- | --- |
| **Mapping quality** | MAPQ histogram (log y) | MAPQ 0 = read fits several references equally well (near-identical oligos); these are excluded from uniformity |
| **Mismatches** | primary alignments by edit distance: NM0, NM1, …, NM4, NM>=5 | NM0 = perfect read. The NM tag counts substitutions + inserted + deleted bases, so it mixes synthesis and sequencing errors |
| **Insertions / Deletions** | indel-length histograms | synthesis errors are mostly single-base; long indels usually come from sequencing or chimeras |

### Uniformity

How evenly the designed oligos are represented, and how complete the molecules
are. Counting rules are in [Metric definitions](#metric-definitions).

| section | what it shows | how to read it |
| --- | --- | --- |
| **Representation uniformity** | `n_refs`, `n_primary`, `n_mapped`, `pct_multimapping`, `gini`, `uniformity` (= 1 − Gini), `cv`, `pct_refs_covered` | `pct_refs_covered` is the dropout complement; Gini 0 = perfectly even, → 1 = few oligos dominate |
| **Counts** | how many references received each read count | a narrow peak = even pool; a long right tail = over-represented oligos; mass at 0 = dropouts |
| **Lorenz curve** | cumulative % of reads vs cumulative % of references | the diagonal is perfect uniformity; the further the curve sags, the more uneven |
| **Truncation** | `n_reads`, `pct_truncated`, `median_lfrac`, `mean_lfrac` | `lfrac` = aligned length / reference length; a read is truncated when `lfrac < lfrac_threshold` (0.95) |
| **Length-fraction distribution** | histogram of `lfrac` per read | a peak at 1 = full-length molecules; mass at lower values = truncated synthesis products (or wrong reference) |

### Synthesis cycle

A meta-profile over all references mapped onto synthesis cycles, assuming
standard 3'→5' column synthesis (the last reference base is cycle 1). Each
reference is normalised to its own maximum depth before summing.

| section | what it shows | how to read it |
| --- | --- | --- |
| **Summary** | `oligo_len`, `n_refs_used`, `n_alignments`, `median_yield`, mean mismatch / deletion / insertion rates, `n_truncation_flags`, `n_deletion_flags`, `n_termini_flags` | flags = cycles that are robust-z outliers (\|z\| > 3.5); their numbers are in the rule log |
| **Depth** | normalised depth per cycle (deletions count as covered) | should be flat; a decline towards late cycles = truncation |
| **Apparent stepwise yield** | `depth[p] / depth[p+1]` along synthesis | ≈ 1 everywhere for good synthesis; a dip marks a cycle where molecules stop |
| **Mismatch / Deletion / Insertion rate** | per-base error rate per cycle from the `=/X/D/I` CIGAR operations | a spike at a single cycle points to a failed coupling / reagent step |
| **5'-termini pile-up** | where aligned blocks start | spikes = preferred truncation points |

For photolithographic arrays this profile assumes one base per cycle, which is
not true (each cycle flows one base to a subset of features). Use the
Photolithography section instead, where cycles come from the masks.

### Basecalling (only with `basecalling: True`)

| section | what it shows |
| --- | --- |
| **Read QC (qs / st)** | `n_reads`, `mean_qs`, `median_qs`, `pct_q{qscore_pass}` (% of reads at or above `dorado.qscore_pass`) and `run_duration_min` (from the `st` start-time tags) |
| **Qscore distribution** | histogram of per-read mean qscores (dorado `qs` tag) |

### Photolithography (only with `synthesis: photolithography`)

See [Photolithography outputs](#photolithography-outputs) — each MultiQC
section there corresponds to one `*_pl_*` file. The three summary figures
(`*_pl_spatial_mqc.png`, `*_pl_cycles_mqc.png`, `*_pl_light_mqc.png`) are
embedded as images.

### Decoding (only with `decoding.enabled: True`)

| section | what it shows |
| --- | --- |
| **Codec trimming** | `total_reads`, `reads_with_adapter` (Rd1 primer found), `reads_written` and `pct_written` from cutadapt |
| **Codec decoding** | `Decoded` = yes / no — whether the decoder produced output for the sample |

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
| **Cycles × space** — is a cycle's error confined to part of the array (illumination, mirror, flow-cell bubble)? | `cycle_quadrant.csv`, `cycle_zone.csv`; two no-interaction models per cycle (additive `E = n·(rate_region + rate_cycle − rate_all)` and multiplicative `E = n·rate_region·rate_cycle / rate_all`) → per-cycle residual dispersion of the better-fitting one (`cycle_dispersion.csv`, ≈1 without spatial structure), (cycle, region) `hotspots.csv`, full matrix `cycle_region.npz`, residual maps in `cycles_mqc.png` |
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

### Photolithography outputs

All rates are pooled: events / covered reference bases (a deleted base counts
as covered). "Deletion" and "substitution" refer to reference bases; insertions
are counted per gap between reference bases. Oligos with fewer than
`min_reads` reads are left out of per-oligo rates but still contribute to pooled
rates.

**Design (once per design, `photolitho/design/`)**

| file | content |
| --- | --- |
| `design_qc.csv` | join report: `chip`, `feature_px`, `n_design_probes`, `n_reference`, `n_joined`, `n_mask_consistent`, `n_cycles`, the 5'/3' extensions and the geometry settings used. Check that `n_joined` ≈ `n_reference` and `n_mask_consistent` = `n_joined` before trusting the cycle analyses; the rule log lists oligos that failed to join |
| `oligos.tsv.gz` | one row per oligo: `ref_id`, `SEQ_ID`, position (`row`, `col`, centre in px), `quadrant` (TL/TR/BL/BR), `zone`, `dist_outer_edge`, `dist_quadrant_edge`, `tile_r` / `tile_c`, `layout_density`, `n_exposures`, `mask_consistent`, `n_features_same_seq` (>1 = the probe sits at several features; its reads cannot be assigned to one position), `match` (how it was joined), `gc`, `purine`, `longest_homopolymer`, and QC-panel `category` / `subcategory` / `spatial_rule` |
| `cycles.npz` | `cycle_of[oligo, position]` (cycle that coupled each reference base), packed exposure matrix, neighbour-exposure matrix `nbr[oligo, cycle]` (0–255 = fraction of neighbouring feature pixels ON) |
| `flow.csv` | per cycle: flowed `base`, `exposure_s`, `frac_features_exposed`, `n_ref_bases` (reference bases coupled in that cycle) |

**Per sample (`photolitho/{exp}_{sample}_pl_*`)** — MultiQC section in brackets

| file | content | how to read it |
| --- | --- | --- |
| `summary.csv` [Summary] | one row: `oligos_in_design`, `pct_oligos_detected`, `reads_used`, `perfect_frac`, overall `del_rate` / `mism_rate` / `ins_rate`; `corner_vs_middle_del`, `edge_vs_middle_del`, `inner_border_vs_middle_del`; `worst_quadrant`, `quadrant_del_ratio` (max / min quadrant); `morans_I_del` + `morans_p_del`, `morans_I_ins`; `stray_ins_explained_frac` vs `stray_ins_expected_frac`; `stray_light_slope`, `depletion_slope`; `n_spike_cycles` + `spike_cycles`; `n_spatial_cycles` + `spatial_cycles`; `n_hotspots` | start here. Ratios ≈ 1 and Moran's I ≈ 0 = no spatial effect. `explained` clearly above `expected` and a positive `stray_light_slope` = stray light. Listed cycles are worth looking at in the cycle sections |
| `zones.csv` [Spatial zones and quadrants] | per zone (corner / edge / inner_border / middle) and quadrant: oligos, reads, bases, `perfect_frac`, rates, raw counts, and `*_vs_middle` ratio with two-proportion `*_p_vs_middle` | ratio > 1 with a small p = that part of the array synthesises worse than the middle. With many reads tiny differences are significant — judge by the ratio |
| `edge_profile.csv` [Error vs distance from array edge] | deletion / substitution / insertion rate in distance bins from the outer edge (bin start in px) | an edge effect shows as higher rates in the first bins, falling to a plateau |
| `tiles.csv.gz` | pooled rates per `tile_px` × `tile_px` tile, `del_z` / `ins_z` vs the array mean | input for the maps; tiles with \|z\| > 3 are unusual |
| `cycles.csv` | per cycle: flowed `base`, `frac_features_exposed`, `coupled_bases`, `low_coverage`, `del_rate`, `mism_rate`, `stray_ins_rate`, robust z-scores, `del_poisson_p`, `del_spike`, `spatial_dispersion` (+ additive / multiplicative fits and z), `spatially_localised`, `del_rate_<quadrant>`, `del_rate_<zone>`, `max_quadrant_vs_all` | the full cycle table (not in MultiQC — use it to look up a cycle) |
| `cycle_rates.csv` [Error rate per synthesis cycle] | deletion, substitution and stray-light insertion rate per cycle (low-coverage cycles hidden) | a narrow spike = one bad coupling / deblocking step. It is called a spike when robust z > `spike_z` *and* the exact Poisson p-value is small. Cycles flowing the same base right before / after a spike in a homopolymer can share it |
| `cycle_quadrant.csv`, `cycle_zone.csv` [Cycle x quadrant / zone] | deletion rate per cycle split by quadrant / zone | a spike in one line only = a cycle problem confined to that part of the array (illumination, a mirror region, a bubble) |
| `cycle_dispersion.csv` [Spatially localised cycles] | per-cycle dispersion of residuals after removing region and cycle effects | ≈ 1 = the cycle's errors are spread like everywhere else; a cycle is flagged when dispersion > 1.5 and robust z > `spike_z`. A global spike (all regions alike) is *not* flagged |
| `hotspots.csv` [Cycle x region hotspots] | (cycle, `region_px` square) cells with residual z > `hotspot_z`: region corner (`region_row_px`, `region_col_px`), bases, deletions, expected, `fold`, `residual_z` | where and when a localised problem happened. A single `(no hotspots)` row means none |
| `cycle_region.npz` | full cycle × region matrices (bases, deletions, residuals) | for custom plots |
| `light.csv`, `light_curve.csv` [Stray light and local depletion] | by neighbour-exposure bin (0, 0.1, … 1 = fraction of neighbouring feature pixels ON in that cycle): stray-light insertion rate while the feature is OFF and deletion rate while it is ON, each with observed / expected, adjusted for cycle and tile | O/E rising with exposure = stray light (insertions) or local depletion (deletions); flat at 1 = no effect. Adjustment matters: edge features have fewer neighbours *and* more errors |
| `base_bias.csv` [Nucleotide inclusion bias] | per coupled base: `coupled_bases`, `del_rate`, `mism_rate` on normal cycles, the same over all cycles, and `del_vs_mean` | a base with `del_vs_mean` well above 1 couples worse. Spike and localised cycles are left out because each flows a single base and would look like a base bias |
| `neighbour_matrix.csv` [3'-neighbour bias] | deletion rate of the coupled base (columns) given the previously synthesised base (rows) | one cell clearly above its column = a dinucleotide coupling problem. Same-base cells (AA, GG, …) read slightly high because homopolymer deletions are shared across the run |
| `purine_context.csv` [Steric crowding] | deletion rate vs number of purines among the previous 4 synthesised bases | a rising curve = purine-rich context hinders coupling |
| `synth_index.csv` [Distance from the array] | deletion and substitution rate vs synthesis index (1 = first coupled base, at the 3' end) | a trend with index = errors that build up (or fall) as the strand grows |
| `qc_panel.csv` [QC panel categories] | pooled rates by QC-panel `category` / `subcategory` / `spatial_rule` × `zone` | only meaningful with `photolithography.qc_manifest`; otherwise every oligo is `experimental` |
| `oligos.csv.gz` | design table plus per-oligo `n_reads`, `n_perfect`, `bases`, error counts and rates | for custom per-oligo analyses |
| `counts.npz` | per-oligo, per-position coverage, substitution, deletion and per-gap insertion counts | re-run analyses without reading the BAM again |

**Figures** (embedded in MultiQC)

- `spatial_mqc.png` — six chip maps at `tile_px` resolution: reads per tile,
  perfect-read fraction, deletion z-score vs the array mean (red = worse), and
  deletion, substitution and insertion rate. Look for edges, corners, quadrant
  borders, blobs and stripes.
- `cycles_mqc.png` — error rates per cycle (spikes and localised cycles
  marked), deletion rate per cycle by quadrant and by zone, the dispersion
  curve, and residual maps of the three most localised cycles (red = more
  deletions than expected for that region and cycle).
- `light_mqc.png` — stray-light and depletion O/E curves (raw rate on the
  second axis), the 3'-neighbour heatmap, base bias, purine context and error vs
  synthesis index.

