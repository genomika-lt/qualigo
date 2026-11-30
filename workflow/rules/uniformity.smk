rule uniformity_stats:
    input:
        bam=os.path.join(OUT, "aligned/{experiment_id}_{sample_id}_aln.sorted.bam"),
        bai=os.path.join(OUT, "aligned/{experiment_id}_{sample_id}_aln.sorted.bam.bai"),
        ref=reference,
    output:
        representation=os.path.join(
            OUT, "uniformity/{experiment_id}_{sample_id}_representation.csv"
        ),
        metrics=os.path.join(
            OUT, "uniformity/{experiment_id}_{sample_id}_uniformity.csv"
        ),
        lorenz=os.path.join(OUT, "uniformity/{experiment_id}_{sample_id}_lorenz.csv"),
    params:
        samples=lambda wildcards: wildcards.sample_id,
        mapq_min=config.get("uniformity", {}).get("mapq_min", 1),
        # width filter is optional: null / 0 disables it (truncated reads are
        # then still counted, instead of being turned into apparent dropout)
        min_width_frac=config.get("uniformity", {}).get("min_width_frac", None),
        max_nm=config.get("uniformity", {}).get("max_nm", 4),
    log:
        "logs/uniformity_{experiment_id}_{sample_id}.log",
    threads: 4
    conda:
        "../envs/pysam.yaml"
    script:
        "../scripts/uniformity_stats.py"


rule count_seqs_bam:
    input:
        representation=os.path.join(
            OUT, "uniformity/{experiment_id}_{sample_id}_representation.csv"
        ),
    output:
        out=os.path.join(OUT, "uniformity/{experiment_id}_{sample_id}_ref_dist.csv"),
    params:
        samples=lambda wildcards: wildcards.sample_id,
    log:
        "logs/count_sequences_{experiment_id}_{sample_id}.log",
    conda:
        "../envs/pandas.yaml"
    script:
        "../scripts/count_seqs_bam.py"


rule truncation_stats:
    input:
        bam=os.path.join(OUT, "aligned/{experiment_id}_{sample_id}_aln.sorted.bam"),
        bai=os.path.join(OUT, "aligned/{experiment_id}_{sample_id}_aln.sorted.bam.bai"),
        ref=reference,
    output:
        metrics=os.path.join(
            OUT, "uniformity/{experiment_id}_{sample_id}_truncation.csv"
        ),
        hist=os.path.join(OUT, "uniformity/{experiment_id}_{sample_id}_lfrac.csv"),
    params:
        samples=lambda wildcards: wildcards.sample_id,
        lfrac_threshold=config.get("truncation", {}).get("lfrac_threshold", 0.95),
        hist_bins=config.get("truncation", {}).get("hist_bins", 60),
    log:
        "logs/truncation_{experiment_id}_{sample_id}.log",
    threads: 4
    conda:
        "../envs/pysam.yaml"
    script:
        "../scripts/truncation_stats.py"


rule oligo_cycle_profile:
    input:
        bam=os.path.join(OUT, "aligned/{experiment_id}_{sample_id}_aln.sorted.bam"),
        bai=os.path.join(OUT, "aligned/{experiment_id}_{sample_id}_aln.sorted.bam.bai"),
        ref=reference,
    output:
        metrics=os.path.join(
            OUT, "uniformity/{experiment_id}_{sample_id}_cycle_metrics.csv"
        ),
        depth=os.path.join(
            OUT, "uniformity/{experiment_id}_{sample_id}_cycle_depth.csv"
        ),
        survival=os.path.join(
            OUT, "uniformity/{experiment_id}_{sample_id}_cycle_yield.csv"
        ),
        mismatch=os.path.join(
            OUT, "uniformity/{experiment_id}_{sample_id}_cycle_mismatch.csv"
        ),
        deletion=os.path.join(
            OUT, "uniformity/{experiment_id}_{sample_id}_cycle_del.csv"
        ),
        insertion=os.path.join(
            OUT, "uniformity/{experiment_id}_{sample_id}_cycle_ins.csv"
        ),
        termini=os.path.join(
            OUT, "uniformity/{experiment_id}_{sample_id}_cycle_termini.csv"
        ),
        positions=os.path.join(
            OUT, "uniformity/{experiment_id}_{sample_id}_cycle_positions.tsv"
        ),
    params:
        samples=lambda wildcards: wildcards.sample_id,
        synthesis=config.get("cycle", {}).get("synthesis", "3to5"),
        min_aln=config.get("cycle", {}).get("min_aln", 20),
        min_mapq=config.get("cycle", {}).get("min_mapq", 0),
        per_ref_normalise=config.get("cycle", {}).get("per_ref_normalise", True),
        min_reads_per_ref=config.get("cycle", {}).get("min_reads_per_ref", 1),
        include_secondary=config.get("cycle", {}).get("include_secondary", False),
        exclude_supplementary=config.get("cycle", {}).get(
            "exclude_supplementary", False
        ),
    log:
        "logs/cycle_profile_{experiment_id}_{sample_id}.log",
    threads: 4
    conda:
        "../envs/pysam.yaml"
    script:
        "../scripts/oligo_cycle_profile.py"
