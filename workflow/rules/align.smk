rule prepare_reference:
    input:
        reference_raw,
    output:
        fasta=os.path.join(OUT, "reference/ref.fa"),
    log:
        "logs/prepare_reference.log",
    conda:
        "../envs/pysam.yaml"
    script:
        "../scripts/prepare_reference.py"


rule minimap2:
    input:
        target=reference,
        query=os.path.join(OUT, "fastqs/{experiment_id}_{sample_id}.fastq.gz"),
    output:
        bam=os.path.join(OUT, "aligned/{experiment_id}_{sample_id}_aln.sorted.bam"),
        bai=os.path.join(OUT, "aligned/{experiment_id}_{sample_id}_aln.sorted.bam.bai"),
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
        bam=os.path.join(OUT, "aligned/{experiment_id}_{sample_id}_aln.sorted.bam"),
    output:
        os.path.join(OUT, "aligned/stats/{experiment_id}_{sample_id}.stats"),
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
        os.path.join(OUT, "aligned/stats/{experiment_id}_{sample_id}.stats"),
    output:
        os.path.join(OUT, "aligned/stats/{experiment_id}_{sample_id}_MAPQ.csv"),
        os.path.join(OUT, "aligned/stats/{experiment_id}_{sample_id}_INS.csv"),
        os.path.join(OUT, "aligned/stats/{experiment_id}_{sample_id}_DEL.csv"),
        os.path.join(OUT, "aligned/stats/{experiment_id}_{sample_id}_COV.csv"),
    log:
        "logs/parse_stats_{experiment_id}_{sample_id}.log",
    params:
        samples=lambda wildcards: wildcards.sample_id,
    conda:
        "../envs/pandas.yaml"
    script:
        "../scripts/parse_samtools_stats.py"


rule count_mism_bam:
    input:
        bam=os.path.join(OUT, "aligned/{experiment_id}_{sample_id}_aln.sorted.bam"),
        bai=os.path.join(OUT, "aligned/{experiment_id}_{sample_id}_aln.sorted.bam.bai"),
    output:
        out=os.path.join(OUT, "aligned/stats/{experiment_id}_{sample_id}_nm_counts.csv"),
    log:
        "logs/count_mism_{experiment_id}_{sample_id}.log",
    threads: 8
    conda:
        "../envs/pysam.yaml"
    script:
        "../scripts/count_mism_bam.py"
