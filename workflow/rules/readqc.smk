if config["basecalling"]:

    rule read_qc_bam:
        input:
            os.path.join(OUT, "ubam/{experiment_id}_{sample_id}.bam"),
        output:
            metrics=os.path.join(
                OUT, "readqc/{experiment_id}_{sample_id}_qc_metrics.csv"
            ),
            hist=os.path.join(OUT, "readqc/{experiment_id}_{sample_id}_qs_hist.csv"),
        params:
            samples=lambda wildcards: wildcards.sample_id,
            qscore_pass=config.get("read_qc", {}).get("qscore_pass", 9),
        log:
            "logs/read_qc_{experiment_id}_{sample_id}.log",
        conda:
            "../envs/pysam.yaml"
        script:
            "../scripts/qc_bam_tags.py"
