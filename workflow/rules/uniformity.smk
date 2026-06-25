# ---------------------------------------------------------------------------
# Representation uniformity + truncation  [NinjaSeq core]
# ---------------------------------------------------------------------------
# Both rules consume the sorted BAM already produced by rules/align.smk plus
# the reference FASTA — no re-alignment. Reference lengths are read from the
# FASTA per reference (replacing NinjaSeq's hard-coded ref_len=140).


rule uniformity_stats:
    input:
        bam="results/aligned/{experiment_id}_{sample_id}_aln.sorted.bam",
        ref=config["reference"],
    output:
        representation="results/uniformity/{experiment_id}_{sample_id}_representation.csv",
        metrics="results/uniformity/{experiment_id}_{sample_id}_uniformity.csv",
        lorenz="results/uniformity/{experiment_id}_{sample_id}_lorenz.csv",
    params:
        samples=lambda wildcards: wildcards.experiment_id,
        mapq_min=config.get("uniformity", {}).get("mapq_min", 1),
        # width filter is optional: null / 0 disables it (truncated reads are
        # then still counted, instead of being turned into apparent dropout)
        min_width_frac=config.get("uniformity", {}).get("min_width_frac", None),
        max_nm=config.get("uniformity", {}).get("max_nm", 4),
    log:
        "logs/uniformity_{experiment_id}_{sample_id}.log",
    threads: 4
    conda:
        "../envs/uniformity.yaml"
    script:
        "../scripts/uniformity_stats.py"


rule truncation_stats:
    input:
        bam="results/aligned/{experiment_id}_{sample_id}_aln.sorted.bam",
        ref=config["reference"],
    output:
        metrics="results/uniformity/{experiment_id}_{sample_id}_truncation.csv",
        hist="results/uniformity/{experiment_id}_{sample_id}_lfrac.csv",
    params:
        samples=lambda wildcards: wildcards.experiment_id,
        lfrac_threshold=config.get("truncation", {}).get("lfrac_threshold", 0.95),
        hist_bins=config.get("truncation", {}).get("hist_bins", 60),
    log:
        "logs/truncation_{experiment_id}_{sample_id}.log",
    threads: 4
    conda:
        "../envs/uniformity.yaml"
    script:
        "../scripts/truncation_stats.py"
