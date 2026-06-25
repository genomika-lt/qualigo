if config["basecalling"]:

    rule read_qc_bam:
        input:
            "results/ubam/{experiment_id}_{sample_id}.bam",
        output:
            metrics="results/readqc/{experiment_id}_{sample_id}_qc_metrics.csv",
            hist="results/readqc/{experiment_id}_{sample_id}_qs_hist.csv",
        params:
            samples=lambda wildcards: wildcards.experiment_id,
            qscore_pass=config.get("read_qc", {}).get("qscore_pass", 9),
        log:
            "logs/read_qc_{experiment_id}_{sample_id}.log",
        conda:
            "../envs/uniformity.yaml"
        script:
            "../scripts/qc_bam_tags.py"
