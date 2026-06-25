if config["basecalling"]:

    rule basecall_ubam:
        input:
            directory=get_read_directory,
        output:
            "results/ubam/{experiment_id}_{sample_id}.bam",
        log:
            "logs/basecall_{experiment_id}_{sample_id}.log",
        threads: config.get("threads", 4)
        shell:
            # dorado must be available on $PATH (GPU recommended). No --emit-fastq
            # here so the BAM retains the qs/st tags used by the read-QC module.
            """
            dorado basecaller sup@v5 \
                --min-qscore 9 \
                --no-trim \
                {input.directory} >{output} 2>{log}
            """

    rule ubam_to_fastq:
        input:
            "results/ubam/{experiment_id}_{sample_id}.bam",
        output:
            "results/fastqs/{experiment_id}_{sample_id}.fastq.gz",
        log:
            "logs/ubam_to_fastq_{experiment_id}_{sample_id}.log",
        conda:
            "../envs/samtools.yaml"
        threads: config.get("threads", 4)
        shell:
            """
            samtools fastq -@ {threads} {input} 2>{log} | gzip >{output}
            """

else:

    rule concat_fastq:
        input:
            directory=get_read_directory,
        output:
            "results/fastqs/{experiment_id}_{sample_id}.fastq.gz",
        log:
            "logs/fastqs_{experiment_id}_{sample_id}.log",
        conda:
            "../envs/base.yaml"
        shell:
            """
            cat {input.directory}/*.fastq.gz >{output} 2>{log}
            """
