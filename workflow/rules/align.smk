rule minimap2:
    input:
        target=reference,
        query="results/fastqs/{experiment_id}_{sample_id}.fastq.gz",
    output:
        bam="results/aligned/{experiment_id}_{sample_id}_aln.sorted.bam",
        bai="results/aligned/{experiment_id}_{sample_id}_aln.sorted.bam.bai",
    log:
        "logs/minimap2_{experiment_id}_{sample_id}.log",
    conda:
        "../envs/minimap2.yaml"
    threads: 8
    shell:
        """
        (minimap2 -ax sr -L --MD -t {threads} -Y --eqx \
            -k10 -w5 -m10 --secondary=yes \
            {input.target} {input.query} \
            | samtools sort -@ {threads} -o {output.bam} -) 2>{log}
        samtools index {output.bam} {output.bai}
        """


rule samtools_stats:
    input:
        bam="results/aligned/{experiment_id}_{sample_id}_aln.sorted.bam",
    output:
        "results/aligned/stats/{experiment_id}_{sample_id}.stats",
    params:
        extra="",
    log:
        "logs/samtools_stats_{experiment_id}_{sample_id}.log",
    conda:
        "../envs/pysam.yaml"
    shell:
        """
        samtools stats {params.extra} {input.bam} > {output} 2>{log}
        """


rule parse_samtools_stats:
    input:
        "results/aligned/stats/{experiment_id}_{sample_id}.stats",
    output:
        "results/aligned/stats/{experiment_id}_{sample_id}_MAPQ.csv",
        "results/aligned/stats/{experiment_id}_{sample_id}_INS.csv",
        "results/aligned/stats/{experiment_id}_{sample_id}_DEL.csv",
        "results/aligned/stats/{experiment_id}_{sample_id}_COV.csv",
    log:
        "logs/parse_stats_{experiment_id}_{sample_id}.log",
    params:
        samples=lambda wildcards: wildcards.experiment_id,
    conda:
        "../envs/pandas.yaml"
    script:
        "../scripts/parse_samtools_stats.py"


rule count_seqs_bam:
    input:
        bam="results/aligned/{experiment_id}_{sample_id}_aln.sorted.bam",
        bai="results/aligned/{experiment_id}_{sample_id}_aln.sorted.bam.bai",
        ref=reference,
    output:
        out="results/aligned/stats/{experiment_id}_{sample_id}_ref_dist.csv",
    params:
        samples=lambda wildcards: wildcards.experiment_id,
    log:
        "logs/count_sequences_{experiment_id}_{sample_id}.log",
    threads: 4
    conda:
        "../envs/pysam.yaml"
    script:
        "../scripts/count_seqs_bam.py"


rule count_mism_bam:
    input:
        bam="results/aligned/{experiment_id}_{sample_id}_aln.sorted.bam",
        bai="results/aligned/{experiment_id}_{sample_id}_aln.sorted.bam.bai",
    output:
        out="results/aligned/stats/{experiment_id}_{sample_id}_nm_counts.csv",
    log:
        "logs/count_mism_{experiment_id}_{sample_id}.log",
    threads: 4
    conda:
        "../envs/pysam.yaml"
    script:
        "../scripts/count_mism_bam.py"
