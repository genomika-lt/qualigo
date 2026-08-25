_dorado = config.get("dorado", {})

if config["basecalling"]:

    rule basecall_ubam:
        input:
            directory=get_read_directory,
        output:
            os.path.join(OUT, "ubam/{experiment_id}_{sample_id}.bam"),
        params:
            model=_dorado.get("model", "sup@v5"),
            min_qscore=_dorado.get("min_qscore", 9),
            device=_dorado.get("device", "cuda:0"),
            batchsize_opt=(
                f"--batchsize {_dorado['batchsize']}"
                if _dorado.get("batchsize")
                else ""
            ),
            chunksize_opt=(
                f"--chunksize {_dorado['chunksize']}"
                if _dorado.get("chunksize")
                else ""
            ),
        log:
            "logs/basecall_{experiment_id}_{sample_id}.log",
        threads: config.get("threads", 4)
        resources:
            dorado_gpu=1,
        shell:
            # dorado must be available on $PATH (GPU recommended). No --emit-fastq
            # here so the BAM retains the qs/st tags used by the read-QC module.
            """
            export PYTORCH_CUDA_ALLOC_CONF="${{PYTORCH_CUDA_ALLOC_CONF:-expandable_segments:True}}"
            dorado basecaller {params.model} \
                --device {params.device} \
                --min-qscore {params.min_qscore} \
                --no-trim \
                {params.batchsize_opt} \
                {params.chunksize_opt} \
                {input.directory} >{output} 2>{log}
            """

    rule ubam_to_fastq:
        input:
            os.path.join(OUT, "ubam/{experiment_id}_{sample_id}.bam"),
        output:
            os.path.join(OUT, "fastqs/{experiment_id}_{sample_id}.fastq.gz"),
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
            os.path.join(OUT, "fastqs/{experiment_id}_{sample_id}.fastq.gz"),
        log:
            "logs/fastqs_{experiment_id}_{sample_id}.log",
        conda:
            "../envs/base.yaml"
        shell:
            """
            cat {input.directory}/*.fastq.gz >{output} 2>{log}
            """
